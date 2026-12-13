"""Job pipeline: SCF -> bands -> bands.x -> NSCF -> dos.x -> projwfc.x, plus convergence tests.

One job runs at a time (a queue), so calculations never compete for cores.
Every job lives in runs/<id>/ with its inputs, outputs, job.json (status) and results.json.
"""
from __future__ import annotations

import json
import math
import os
import queue
import re
import shlex
import shutil
import signal
import subprocess
import threading
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from . import cif, config, nmr, optics, phonon, pseudos, qein, qeout, spectra

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / "runs"
# QE's scratch (outdir: wavefunctions, charge density) lives on the Linux filesystem: reading and
# writing it under /mnt/c is several times slower. Inputs/outputs stay in runs/<id>/.
SCRATCH = Path(config.SCRATCH).expanduser() if config.SCRATCH else Path.home() / ".cache" / "qe_studio"
QE_BIN = Path(config.QE_BIN) if config.QE_BIN else Path.home() / "miniforge3" / "envs" / "qe" / "bin"
if not (QE_BIN / "pw.x").exists() and shutil.which("pw.x"):
    QE_BIN = Path(shutil.which("pw.x")).parent


class LimitError(ValueError):
    """Input exceeds the configured limits (public mode)."""


def _cpu_quota() -> int | None:
    """CPUs allowed by the container (cgroup v2 cpu.max), if limited."""
    try:
        q, period = open("/sys/fs/cgroup/cpu.max").read().split()
        if q != "max":
            return max(1, int(int(q) / int(period)))
    except (OSError, ValueError):
        pass
    return None


def physical_cores() -> int:
    if config.NP:            # cluster allocation (SLURM_NTASKS etc.) or QE_STUDIO_NP: may span several nodes
        return config.NP
    n = None
    try:
        out = subprocess.run(["lscpu", "-p=CORE,SOCKET"], capture_output=True, text=True).stdout
        cores = {l for l in out.splitlines() if l and not l.startswith("#")}
        if cores:
            n = len(cores)
    except OSError:
        pass
    if n is None:
        n = max(1, (os.cpu_count() or 2) // 2)
    try:
        n = min(n, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        pass
    q = _cpu_quota()
    if q:
        n = min(n, q)
    if config.MAX_NP:
        n = min(n, config.MAX_NP)
    return max(1, n)


POOL_PROGRAMS = ("pw.x", "ph.x", "hp.x")      # programs that take -nk (k-point pools)


def kpoints_in_input(text: str) -> int | None:
    """Estimate of the number of k-points pw.x will use for this input, or None if unknown. Automatic grids
    are reduced with spglib, as pw.x does with the crystal symmetry. Only used to choose k-point pools; too
    many pools make pw.x stop, and the run is then repeated without them."""
    try:
        parsed = qein.parse_input(text)
        kc = parsed["cards"].get("K_POINTS")
        if not kc:
            return None
        opt = (kc.get("option") or "tpiba").lower()
        lines = [l for l in kc["lines"] if l.strip()]
        # nspin = 2 doubles pw.x's printed count, but it is not added here: pw.x's symmetry reduction can be
        # stronger than spglib's (NiO AFM: spglib 32, pw.x 16 per spin), so this stays a safe estimate.
        if opt == "gamma":
            return 1
        if opt == "automatic":
            import spglib
            v = [int(x) for x in lines[0].split()[:6]]
            atoms = qein.read_structure(text)
            labels = atoms.info.get("labels") or atoms.get_chemical_symbols()
            kinds = sorted(set(labels), key=labels.index)
            cell = (atoms.cell[:], atoms.get_scaled_positions(), [kinds.index(l) for l in labels])
            mapping, _ = spglib.get_ir_reciprocal_mesh(v[:3], cell, is_shift=v[3:6])
            return len(np.unique(mapping))
        n = int(lines[0].split()[0])
        if opt.endswith("_b"):                     # path: points between corners from the weights
            n = sum(int(float(l.split()[3])) for l in lines[1:n]) + 1
        return n
    except Exception:
        return None


def kpoints_from_pw_output(folder: Path) -> int | None:
    """k-points of the most recent pw.x output in a folder (for ph.x / hp.x, which reuse that run)."""
    best = None
    for f in folder.glob("*.out"):
        try:
            with open(f, errors="replace") as fh:
                head = fh.read(200_000)
        except OSError:
            continue
        if "Program PWSCF" not in head:
            continue
        m = re.search(r"number of k points=\s*(\d+)", head)
        if m and (best is None or f.stat().st_mtime > best[0]):
            best = (f.stat().st_mtime, int(m.group(1)))
    return best[1] if best else None


MIN_PROCS_PER_POOL = 4


def choose_pools(np_: int, nks: int | None, min_per_pool: int = MIN_PROCS_PER_POOL) -> int:
    """k-point pools for np_ MPI processes: the largest divisor of np_ that is not above the number of k-points
    and leaves at least min_per_pool processes per pool.
    Pools split the k-points between groups of processes. In an SCF (and ph.x / hp.x) every pool repeats the
    charge-density work on the full dense grid, so with few cores one process per pool was slower (NiO on a 4-core
    laptop: 4 pools 25% slower per SCF iteration, 70% more memory per process); from about 8 cores pools of 4
    processes pay off. Non-self-consistent runs (nscf, bands) have no density work: there 4 pools of one process
    were 9% faster for NiO on 4 cores, with identical results."""
    if config.NPOOL >= 1:
        n = min(config.NPOOL, np_)
        return n if np_ % n == 0 else 1
    if np_ <= 1 or not nks or nks <= 1:
        return 1
    return max(d for d in range(1, np_ + 1)
               if np_ % d == 0 and d <= nks and np_ // d >= min(min_per_pool, np_))


def exe(name: str) -> str:
    p = QE_BIN / name
    return str(p) if p.exists() else (shutil.which(name) or name)


def qe_version() -> str | None:
    try:
        import tempfile
        with tempfile.TemporaryDirectory() as td:  # pw.x with empty input leaves CRASH/input_tmp.in behind
            r = subprocess.run([exe("pw.x")], input="", capture_output=True, text=True, timeout=60,
                               env={**os.environ, "OMP_NUM_THREADS": "1"}, cwd=td)
        m = re.search(r"Program PWSCF v\.?\s*([\w.]+)", r.stdout)
        return m.group(1) if m else None
    except Exception:
        return None


# --------------------------------------------------------------------------- job object
class Job:
    def __init__(self, jid: str):
        self.id = jid
        self.dir = RUNS / jid
        self.scratch = SCRATCH / jid
        self.proc: subprocess.Popen | None = None
        self.cancelled = False

    # persistent state -------------------------------------------------------
    @property
    def state_file(self):
        return self.dir / "job.json"

    def load(self) -> dict:
        for _ in range(5):
            try:
                return json.loads(self.state_file.read_text())
            except (OSError, json.JSONDecodeError):
                time.sleep(0.05)
        return {}

    def save(self, st: dict):
        tmp = self.state_file.with_suffix(".tmp")
        tmp.write_text(json.dumps(st, indent=1))
        tmp.replace(self.state_file)

    def update(self, **kw):
        st = self.load()
        st.update(kw)
        self.save(st)
        return st

    def step(self, name: str, **kw):
        st = self.load()
        for s in st.get("steps", []):
            if s["name"] == name:
                s.update(kw)
        self.save(st)

    def log(self, msg: str):
        with open(self.dir / "pipeline.log", "a") as f:
            f.write(f"[{datetime.now():%H:%M:%S}] {msg}\n")


# --------------------------------------------------------------------------- manager
class Manager:
    def __init__(self, batch: bool = False):
        """batch=True (batch.py): no queue thread and no clean-up of other runs, which may be running in other
        batch jobs that share the runs folder."""
        RUNS.mkdir(exist_ok=True)
        self.q: "queue.Queue[str]" = queue.Queue()
        self.jobs: dict[str, Job] = {}
        self.current: Job | None = None
        self.launcher: str | None = None  # remembered working launch mode
        if batch:
            return
        # jobs interrupted by a restart are marked as such
        for d in RUNS.iterdir():
            j = Job(d.name)
            st = j.load()
            if st.get("status") in ("running", "queued"):
                for s in st.get("steps", []):
                    if s.get("status") == "running":
                        j.step(s["name"], status="failed", error="Interrupted: the server was restarted.")
                j.update(status="failed", error="Interrupted: the server was restarted.")
        threading.Thread(target=self._worker, daemon=True).start()

    def get(self, jid: str) -> Job:
        if jid not in self.jobs:
            self.jobs[jid] = Job(jid)
        return self.jobs[jid]

    def submit(self, job: Job):
        self.jobs[job.id] = job
        self.q.put(job.id)

    def cancel(self, jid: str):
        job = self.get(jid)
        job.cancelled = True
        st = job.load()
        if st.get("status") == "queued":
            job.update(status="cancelled")
        if job.proc and job.proc.poll() is None:
            try:
                os.killpg(job.proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass

    def _worker(self):
        while True:
            jid = self.q.get()
            job = self.get(jid)
            if job.cancelled or job.load().get("status") == "cancelled":
                continue
            self.current = job
            try:
                run_pipeline(self, job)
            except Exception as e:  # report, never kill the worker
                job.log(f"ERROR: {e}")
                job.update(status="cancelled" if job.cancelled else "failed", error=str(e),
                           finished=time.time())
            finally:
                self.current = None

    # process execution ---------------------------------------------------------
    def run(self, job: Job, program: str, inp: Path, out: Path, np_: int, use_mpi: bool = True,
            cwd: Path | None = None, gipaw: bool = False) -> int:
        """Run a QE program, input via -in (pw.x, gipaw.x) or stdin (post-processing).

        gipaw=True runs the self-built pw.x/gipaw.x from ~/gipaw/bin with their own MPI (build_gipaw.sh).
        pw.x, ph.x and hp.x get k-point pools (-nk) when there are enough k-points; if a run with pools fails
        (e.g. out of memory), it is repeated once without them."""
        cwd = cwd or job.dir
        npool = 1
        if program in POOL_PROGRAMS and use_mpi and np_ > 1 and not gipaw and self.launcher != "serial":
            min_pp = MIN_PROCS_PER_POOL
            if program == "pw.x":
                itext = inp.read_text(errors="replace")
                nks = kpoints_in_input(itext)
                calc = str(qein.get(qein.parse_input(itext), "control", "calculation", "scf")).strip("'\"").lower()
                if calc in ("nscf", "bands"):
                    min_pp = 1          # no charge-density work: pools of a single process are fastest
            else:
                nks = kpoints_from_pw_output(cwd)
            npool = choose_pools(np_, nks, min_pp)
        rc = self._run(job, program, inp, out, np_, use_mpi, cwd, gipaw, npool)
        if npool > 1 and not job.cancelled:
            text = out.read_text(errors="replace") if out.exists() else ""
            # a crash (no "JOB DONE"), not a physics stop such as unconverged SCF, which also prints JOB DONE
            if rc != 0 and "JOB DONE" not in text:
                job.log(f"{program} with {npool} k-point pools failed (exit code {rc}); repeating without pools.")
                if out.exists():
                    shutil.copy(out, out.with_name(out.stem + "_pools_failed.txt"))
                rc = self._run(job, program, inp, out, np_, use_mpi, cwd, gipaw, 1)
        return rc

    def _run(self, job: Job, program: str, inp: Path, out: Path, np_: int, use_mpi: bool,
             cwd: Path, gipaw: bool, npool: int) -> int:
        env = {**os.environ, "OMP_NUM_THREADS": "1",
               "PATH": f"{QE_BIN}:{os.environ.get('PATH', '')}"}
        if gipaw:
            env.update(nmr.env())
        # launch modes, tried in order until the program actually starts:
        #   "mpi" -> mpirun -np N ; "mpi_cma" -> same with CMA shared memory disabled ; "serial"
        if use_mpi and np_ > 1 and config.MPI and not gipaw:
            modes = ["custom"]             # QE_STUDIO_MPI, e.g. srun on a cluster
        elif use_mpi and np_ > 1:
            modes = [self.launcher] if self.launcher else ["mpi", "mpi_cma", "serial"]
        else:
            modes = ["serial"]
        rc = 1
        for mode in modes:
            env_m = dict(env)
            launcher: list[str] = []
            if mode == "custom":
                launcher = shlex.split(config.MPI.replace("{np}", str(np_)))
            if mode in ("mpi", "mpi_cma"):
                launcher = [str(nmr.BUILD_ENV / "bin" / "mpirun") if gipaw else exe("mpirun"), "-np", str(np_)]
                if os.geteuid() == 0:
                    launcher.insert(1, "--allow-run-as-root")
            if mode == "mpi_cma":
                env_m["OMPI_MCA_smsc"] = "^cma"
                env_m["OMPI_MCA_btl_vader_single_copy_mechanism"] = "none"
            cmd = launcher + [str(nmr.GIPAW_BIN / program) if gipaw else exe(program)]
            if npool > 1 and launcher:
                cmd += ["-nk", str(npool)]
            stdin = subprocess.DEVNULL
            if program in ("pw.x", "gipaw.x"):
                cmd += ["-in", inp.name]
            else:
                stdin = open(inp)
            job.log(f"$ {'OMP_NUM_THREADS=1 ' + ' '.join(cmd)}{'' if program in ('pw.x', 'gipaw.x') else ' < ' + inp.name} > {out.name}")
            with open(out, "w") as fo, open(out.with_suffix(".err"), "w") as fe:
                job.proc = subprocess.Popen(cmd, cwd=cwd, stdout=fo, stderr=fe, stdin=stdin, env=env_m,
                                            start_new_session=True)
                try:
                    rc = job.proc.wait(timeout=config.MAX_STEP_SECONDS or None)
                except subprocess.TimeoutExpired:
                    try:
                        os.killpg(job.proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    job.proc.wait()
                    raise RuntimeError(f"{program} exceeded the time limit of {config.MAX_STEP_SECONDS} s for one step.")
            if stdin is not subprocess.DEVNULL:
                stdin.close()
            if job.cancelled:
                raise RuntimeError("Cancelled by user")
            text = out.read_text(errors="replace")
            started = re.search(r"Program \S+ v\.", text) is not None
            if started or mode in ("serial", "custom"):
                if use_mpi and np_ > 1 and self.launcher is None and started:
                    self.launcher = mode
                    job.log(f"Launch mode '{mode}' works; using it for later runs.")
                return rc
            err = out.with_suffix(".err").read_text(errors="replace")[-600:]
            job.log(f"MPI launch failed ({err.strip().splitlines()[-1] if err.strip() else 'no output'}); trying next mode.")
        return rc


MANAGER: Manager | None = None


def manager() -> Manager:
    global MANAGER
    if MANAGER is None:
        MANAGER = Manager()
    return MANAGER


# --------------------------------------------------------------------------- creation
def create_job(scf_text: str, scf_name: str, pseudo_files: dict[str, bytes], options: dict) -> Job:
    mgr = manager()  # start the manager before writing a 'queued' job (it resets stale ones on start)
    fixed, notes = qein.normalize_text(scf_text)
    parsed = qein.parse_input(fixed)
    check_limits(fixed, parsed, options)
    for sp in qein.species_list(parsed):
        pseudos.safe_name(sp["pseudo"])  # raises ValueError for names with paths
    if mgr.q.qsize() >= config.MAX_QUEUE:
        raise LimitError(f"The queue is full ({config.MAX_QUEUE} jobs waiting). Try again later.")
    cleanup_old_runs()
    prefix = str(qein.get(parsed, "control", "prefix", "pwscf"))
    safe = re.sub(r"[^\w.-]", "_", prefix)[:40]
    base = f"{datetime.now():%Y%m%d-%H%M%S}_{safe}"
    if config.PUBLIC:  # unguessable ids: others cannot open your run by guessing its time stamp
        import secrets
        base += "_" + secrets.token_hex(6)
    jid, n = base, 1
    while (RUNS / jid).exists():
        n += 1
        jid = f"{base}-{n}"
    job = Job(jid)
    job.dir.mkdir(parents=True)
    (job.dir / ("original_" + os.path.basename(scf_name or "scf.in"))).write_text(scf_text)
    pdir = job.dir / "pseudos"
    pdir.mkdir()
    for name, data in pseudo_files.items():
        (pdir / pseudos.safe_name(name)).write_bytes(data)
    steps = [{"name": "prepare", "label": "Prepare inputs & pseudopotentials"}]
    if options.get("hp") and re.search(r"^\s*HUBBARD", fixed, re.I | re.M):
        steps += [{"name": "hp_scf", "label": "Hubbard U: SCF with the input U (pw.x)"},
                  {"name": "hp", "label": "Hubbard U from linear response (hp.x)"}]
    rmode = relax_mode(fixed, options)
    if rmode:
        steps += [{"name": "relax", "label": f"Structure relaxation (pw.x {rmode})"}]
    steps += [{"name": "scf", "label": "SCF (pw.x)" + (" on the relaxed structure" if rmode else "")}]
    if options.get("bands", True):
        steps += [{"name": "bands", "label": "Band structure (pw.x bands)"},
                  {"name": "bandsx", "label": "bands.x post-processing"}]
    if options.get("dos", True):
        steps += [{"name": "nscf", "label": "NSCF on dense k-grid (pw.x)"},
                  {"name": "dos", "label": "Density of states (dos.x)"},
                  {"name": "pdos", "label": "Projected DOS (projwfc.x)"}]
    if options.get("phonons"):
        steps += [{"name": "ph_scf", "label": "Phonons: tight SCF (pw.x)"},
                  {"name": "ph", "label": "Phonons: DFPT on q-grid (ph.x)"},
                  {"name": "q2r", "label": "Force constants (q2r.x)"},
                  {"name": "matdyn", "label": "Dispersion + phonon DOS (matdyn.x)"}]
        if options.get("qha"):
            steps += [{"name": "qha", "label": "Thermal expansion: phonons at 4 more volumes (quasi-harmonic)"}]
    if options.get("spectra"):
        steps += [{"name": "sp_scf", "label": "IR/Raman: tight SCF (pw.x)"},
                  {"name": "sp_ph", "label": "IR/Raman: Γ phonons, dielectric, Raman (ph.x)"},
                  {"name": "dynmat", "label": "IR/Raman intensities (dynmat.x)"},
                  {"name": "fd_raman", "label": "Raman by finite differences (GGA / ultrasoft / PAW)"}]
    if options.get("uvvis"):
        steps += [{"name": "uv_nscf", "label": "UV-Vis: SCF + NSCF with empty bands (pw.x)"},
                  {"name": "optics", "label": "UV-Vis: dielectric function and absorption"}]
    if options.get("nmr"):
        if not nmr.available() and not config.PUBLIC:
            steps += [{"name": "gipaw_build", "label": "NMR: one-time GIPAW build (30-60 min, first NMR run only)"}]
        steps += [{"name": "nmr_scf", "label": "NMR: SCF (pw.x, GIPAW build)"},
                  {"name": "nmr", "label": "NMR shielding tensors (gipaw.x)"}]
    if options.get("conv"):
        steps += [{"name": "conv_ecut", "label": "Cutoff convergence test"},
                  {"name": "conv_k", "label": "k-point convergence test"}]
    steps.append({"name": "analysis", "label": "Analysis"})
    for s in steps:
        s["status"] = "pending"
    job.save({"id": jid, "prefix": prefix, "input_name": scf_name, "status": "queued",
              "created": time.time(), "options": options, "steps": steps, "notes": notes, "relax_mode": rmode})
    (job.dir / "scf.in").write_text(fixed)
    job.log(f"Job created from {scf_name}. " + " ".join(notes))
    mgr.submit(job)
    return job


def check_limits(text: str, parsed: dict, options: dict):
    """Raise LimitError if the job is bigger than this server allows (see config.py)."""
    sysnl = parsed["namelists"].get("system", {})
    nat = int(sysnl.get("nat", 0) or 0)
    if nat > config.MAX_ATOMS:
        raise LimitError(f"nat = {nat}: this server allows at most {config.MAX_ATOMS} atoms.")
    ecut = sysnl.get("ecutwfc")
    if isinstance(ecut, (int, float)) and ecut > config.MAX_ECUTWFC:
        raise LimitError(f"ecutwfc = {ecut} Ry: this server allows at most {config.MAX_ECUTWFC} Ry.")
    grids = []
    k = qein.kpoints_info(parsed)
    if k.get("grid"):
        grids.append(k["grid"])
    if options.get("nscf_grid"):
        grids.append([int(x) for x in options["nscf_grid"]])
    for g in grids:
        if g and int(np.prod(g)) > config.MAX_KPOINTS:
            raise LimitError(f"k-grid {'x'.join(map(str, g))} is larger than this server allows ({config.MAX_KPOINTS} points).")
    if options.get("phonons") and options.get("ph_qgrid"):
        qg = [int(x) for x in options["ph_qgrid"]]
        if config.PUBLIC and int(np.prod(qg)) > 64:
            raise LimitError("Phonon q-grid too large for this server (at most 4x4x4).")
    if config.PUBLIC:
        for key in ("ecut_list", "k_list"):
            vals = [v for v in re.split(r"[,\s]+", str(options.get(key) or "")) if v]
            if len(vals) > 8:
                raise LimitError("At most 8 values per convergence test.")
            if key == "ecut_list" and any(float(v) > config.MAX_ECUTWFC for v in vals):
                raise LimitError(f"Convergence cutoffs must be at most {config.MAX_ECUTWFC} Ry.")
            if key == "k_list" and any(int(float(v)) ** 3 > config.MAX_KPOINTS for v in vals):
                raise LimitError("A convergence k-point value is too large for this server.")


def cleanup_old_runs():
    if not config.KEEP_DAYS or not RUNS.exists():
        return
    cutoff = time.time() - config.KEEP_DAYS * 86400
    for d in RUNS.iterdir():
        st = Job(d.name).load()
        if st.get("status") in ("running", "queued"):
            continue
        if (st.get("created") or d.stat().st_mtime) < cutoff:
            shutil.rmtree(d, ignore_errors=True)
            shutil.rmtree(SCRATCH / d.name, ignore_errors=True)


# --------------------------------------------------------------------------- relaxation
RELAX_MODES = ("relax", "vc-relax")


def relax_mode(text: str, opts: dict) -> str | None:
    """'relax' / 'vc-relax' when the user asked for it or the input itself is a relaxation, else None."""
    mode = str(opts.get("relax") or "").lower()
    if mode in RELAX_MODES:
        return mode
    calc = str(qein.get(qein.parse_input(text), "control", "calculation", "scf")).lower()
    return calc if calc in RELAX_MODES else None


def relax_input(text: str, mode: str, outdir: str) -> str:
    """pw.x relax/vc-relax input with thresholds tight enough for phonons (forces 1e-4 Ry/bohr, 0.5 kbar)."""
    parsed = qein.parse_input(text)
    t = qein.set_param(text, "control", "calculation", mode)
    t = qein.set_param(t, "control", "outdir", outdir)
    t = qein.set_param(t, "control", "tprnfor", True)
    t = qein.set_param(t, "control", "tstress", True)
    t = qein.set_param(t, "control", "forc_conv_thr", min(float(qein.get(parsed, "control", "forc_conv_thr", 1e-4)), 1e-4))
    t = qein.set_param(t, "control", "etot_conv_thr", min(float(qein.get(parsed, "control", "etot_conv_thr", 1e-5)), 1e-5))
    t = qein.set_param(t, "control", "nstep", max(int(qein.get(parsed, "control", "nstep", 100) or 100), 100))
    t = qein.set_param(t, "electrons", "conv_thr", min(float(qein.get(parsed, "electrons", "conv_thr", 1e-10)), 1e-10))
    if qein._namelist_span(t, "ions") is None:
        t = qein.set_param(t, "ions", "ion_dynamics", "bfgs")
    if mode == "vc-relax":
        t = qein.set_param(t, "cell", "press_conv_thr", min(float(qein.get(parsed, "cell", "press_conv_thr", 0.5)), 0.5))
    return t


def _spacegroup(cell, positions, types, symprec: float) -> str | None:
    import spglib
    frac = np.linalg.solve(np.asarray(cell).T, np.asarray(positions).T).T
    ds = spglib.get_symmetry_dataset((np.asarray(cell), frac, types), symprec=symprec)
    return f"{ds.international} ({ds.number})" if ds is not None else None


def _symmetrize_relaxed(before, cell, positions, refine: bool = True) -> dict:
    """Space group before / after relaxation, and the relaxed structure symmetrized to within 1e-3 A.

    Atoms are told apart by their species label (Ni1 / Ni2 of an antiferromagnet stay different)."""
    from ase import Atoms
    from ase.spacegroup.symmetrize import refine_symmetry
    labels = before.info.get("labels") or before.get_chemical_symbols()
    kinds = sorted(set(labels), key=labels.index)
    types = [kinds.index(lb) + 1 for lb in labels]
    out = {"spacegroup_input": None, "spacegroup_relaxed": None, "spacegroup_final": None,
           "symmetrized": False, "cell": None, "positions": None}
    try:
        out["spacegroup_input"] = _spacegroup(before.cell.array, before.positions, types, 1e-3)
        out["spacegroup_relaxed"] = _spacegroup(cell, positions, types, 1e-5)
        if not refine:
            out["spacegroup_final"] = out["spacegroup_relaxed"]
            return out
        a = Atoms(numbers=types, positions=positions, cell=cell, pbc=True)
        refine_symmetry(a, symprec=1e-3)
        out["spacegroup_final"] = _spacegroup(a.cell.array, a.positions, types, 1e-5)
        out["symmetrized"] = out["spacegroup_final"] != out["spacegroup_relaxed"] or \
            float(np.abs(a.positions - positions).max()) > 1e-8
        out["max_shift_A"] = float(np.abs(a.positions - positions).max())
        out["cell"], out["positions"] = a.cell.array, a.positions
    except Exception as e:  # symmetry analysis is a refinement only: never stop the pipeline for it
        out["symmetry_error"] = str(e)
    return out


def relaxed_input(text: str, out: Path, mode: str) -> tuple[str, dict]:
    """The scf input with the final structure of a relax/vc-relax run (last structure if it did not converge).

    Positions are written in crystal coordinates; for vc-relax the cell becomes ibrav = 0 with CELL_PARAMETERS in
    angstrom, so the result does not depend on how the original input defined alat. if_pos flags are kept."""
    from ase.io import read as ase_read
    out_text = out.read_text(errors="replace")
    final = ase_read(str(out), format="espresso-out", index=-1)
    before = qein.read_structure(text)
    parsed = qein.parse_input(text)
    t = qein.set_param(text, "control", "calculation", "scf")
    for nl, keys in (("control", ("forc_conv_thr", "etot_conv_thr", "nstep")), ("ions", ()), ("cell", ())):
        for k in keys:
            t = qein.remove_param(t, nl, k)
    cell = final.cell.array if mode == "vc-relax" else before.cell.array
    positions = final.positions
    # Re-detect the symmetry: numerical noise from BFGS can break it slightly (more k-points, wrong k-path labels).
    # Symmetrize to within 1e-3 A; a real symmetry change larger than that is kept and reported.
    card0 = parsed["cards"]["ATOMIC_POSITIONS"]["lines"]
    has_flags = any(len(ln.split()) >= 7 for ln in card0)
    sym = _symmetrize_relaxed(before, cell, positions, refine=not has_flags)
    if sym.get("cell") is not None:
        cell_r, positions = sym.pop("cell"), sym.pop("positions")
        if mode == "vc-relax":
            cell = cell_r
        else:                               # fixed-cell relax: keep the input cell exactly, same fractional positions
            positions = np.linalg.solve(cell_r.T, positions.T).T @ before.cell.array
    else:
        sym.pop("cell", None), sym.pop("positions", None)
    if mode == "vc-relax":
        t = qein.set_param(t, "system", "ibrav", 0)
        for k in ["A", "B", "C", "cosAB", "cosAC", "cosBC"] + [f"celldm({i})" for i in range(1, 7)]:
            t = qein.remove_param(t, "system", k)
        t = qein.replace_card(t, "CELL_PARAMETERS", "CELL_PARAMETERS angstrom\n" +
                              "\n".join("  " + " ".join(f"{x:15.10f}" for x in v) for v in cell) + "\n")
    frac = np.linalg.solve(np.asarray(cell).T, np.asarray(positions).T).T % 1.0
    frac[np.isclose(frac, 1.0, atol=1e-9)] = 0.0
    card = parsed["cards"]["ATOMIC_POSITIONS"]["lines"]
    lines = []
    for i, (lab, f) in enumerate(zip(before.info["labels"], frac)):
        flags = card[i].split()[4:7] if i < len(card) else []
        lines.append(f"  {lab:4s} " + " ".join(f"{x:14.10f}" for x in f) + ("  " + " ".join(flags) if len(flags) == 3 else ""))
    t = qein.replace_card(t, "ATOMIC_POSITIONS", "ATOMIC_POSITIONS crystal\n" + "\n".join(lines) + "\n")
    # the &IONS / &CELL namelists are not allowed for calculation = 'scf' in some QE versions: drop them
    for nl in ("ions", "cell"):
        sp = qein._namelist_span(t, nl)
        if sp:
            endline = t.find("\n", sp[2])
            t = t[:sp[0]] + t[(len(t) if endline < 0 else endline + 1):]
    p = re.findall(r"P=\s*(" + r"[-\d.]+" + r")", out_text)
    f = re.findall(r"Total force =\s*([-\d.]+)", out_text)
    summary = {"mode": mode, "converged": "End final coordinates" in out_text or "bfgs converged" in out_text,
               "bfgs_steps": len(re.findall(r"^!", out_text, re.M)),
               "volume_before_A3": float(before.get_volume()), "volume_after_A3": float(abs(np.linalg.det(cell))),
               "abc_before": [float(x) for x in before.cell.lengths()], "abc_after": [float(x) for x in np.linalg.norm(cell, axis=1)],
               "pressure_kbar_first": float(p[0]) if p else None, "pressure_kbar": float(p[-1]) if p else None,
               "force_first": float(f[0]) if f else None, "force": float(f[-1]) if f else None,
               "energy_change_ry": None, **sym}
    e = re.findall(r"^!\s+total energy\s+=\s+([-\d.]+)", out_text, re.M)
    if len(e) >= 2:
        summary["energy_change_ry"] = float(e[-1]) - float(e[0])
    return t, summary


# --------------------------------------------------------------------------- pipeline
def _no_gamma_tricks(job: Job, text: str, step: str) -> str:
    """ph.x, gipaw.x and NSCF restarts cannot read a pw.x run made with 'K_POINTS gamma' (real wavefunctions).
    The same single k-point as a 1x1x1 grid gives identical physics without the Gamma tricks."""
    if re.search(r"^\s*K_POINTS\s*[\(\{]?\s*gamma", text, re.I | re.M):
        job.log(f"{step}: K_POINTS gamma replaced by 'automatic 1 1 1 0 0 0' "
                "(ph.x / gipaw.x / NSCF cannot use Gamma-point tricks; same k-point, about 2x slower).")
        return qein.replace_card(text, "K_POINTS", "K_POINTS automatic\n  1 1 1 0 0 0\n")
    return text


def hubbard_card(text: str) -> tuple[str, list[str]] | None:
    """(option, lines) of the HUBBARD card, or None."""
    m = re.search(r"^\s*HUBBARD\s*[\(\{]?\s*([\w-]*)\s*[\)\}]?\s*\n((?:\s*[UVJ]\w*\s+\S+.*\n?)+)", text, re.I | re.M)
    if not m:
        return None
    return m.group(1) or "ortho-atomic", [l.strip() for l in m.group(2).strip().splitlines() if l.strip()]


def hp_u_values(text: str) -> dict[str, float]:
    """{'Ni1-3d': 5.6156, ...} from hp.x's Hubbard_parameters.dat. QE 7.x writes a table
    'site n. type label spin new_type new_label manifold Hubbard U (eV)'; older or other versions may write a
    HUBBARD card instead, which is read as a fallback."""
    vals: dict[str, float] = {}
    m = re.search(r"Hubbard U parameters:.*?\n(.*?)(?:\n\s*\n|\Z)", text, re.S)
    if m:
        for line in m.group(1).splitlines():
            p = line.split()
            if len(p) >= 8 and p[0].isdigit():
                try:
                    vals.setdefault(f"{p[2]}-{p[6]}", float(p[7].replace("d", "e").replace("D", "e")))
                except ValueError:
                    pass
    if not vals:
        card = hubbard_card(text)
        for l in card[1] if card else []:
            p = l.split()
            if p[0].upper() == "U" and len(p) >= 3:
                vals[p[1]] = float(p[2].replace("d", "e").replace("D", "e"))
    return vals


def hp_qgrid(text: str) -> list[int]:
    """q-grid for hp.x: about 6 Angstrom-sized supercell per direction, at least 1."""
    atoms = qein.read_structure(text)
    return [max(1, min(4, int(math.ceil(6.0 / L)))) for L in atoms.cell.lengths()]


def run_hp(mgr: "Manager", job: Job, scf_in: Path, prefix: str, opts: dict, np_: int, results: dict):
    """Compute Hubbard U with hp.x (DFPT linear response, Timrov et al.) on top of a DFT+U ground state with the
    input's U, and write the resulting HUBBARD card into scf.in so every later step uses it."""
    d = job.dir / "hubbard"
    d.mkdir(exist_ok=True)
    text = scf_in.read_text()
    hc = hubbard_card(text)
    if not hc:
        job.step("hp_scf", status="skipped", error="No HUBBARD card in the input.")
        job.step("hp", status="skipped", error="No HUBBARD card in the input.")
        return
    proj, lines = hc
    if qein.get(qein.parse_input(text), "system", "noncolin", False):
        for s_ in ("hp_scf", "hp"):
            job.step(s_, status="skipped", error="hp.x does not support non-collinear / spin-orbit runs.")
        return
    old = {l.split()[1]: l.split()[2] for l in lines if l.split()[0].upper() == "U" and len(l.split()) >= 3}
    scratch = job.scratch / "hubbard"
    scratch.mkdir(parents=True, exist_ok=True)
    outdir = str(scratch) + "/"

    u_input = {k: float(v.replace("d", "e").replace("D", "e")) for k, v in old.items()}
    ncycles = max(1, min(5, int(opts.get("hp_cycles") or 1)))
    tol = float(opts.get("hp_tol") or 0.1)            # eV: self-consistent U converged when no U moves more

    def write_scf(u: dict[str, float]):
        # Start from the input's U, not U ~ 0: plain GGA often makes Mott/charge-transfer insulators such as NiO
        # (nearly) metallic, and hp.x then converges very badly (NiO from U ~ 0 did not converge in 4 hours).
        uc = "\n".join(f"U {k} {v:.4f}" if v > 1e-6 else f"U {k} 1.0d-8" for k, v in u.items()) + "\n"
        t = qein.replace_card(text, "HUBBARD", f"HUBBARD ({proj})\n" + uc)
        t = qein.set_param(t, "control", "outdir", outdir)
        t = qein.set_param(t, "control", "pseudo_dir", "../pseudos/")
        t = qein.set_param(t, "control", "calculation", "scf")
        t = qein.set_param(t, "electrons", "conv_thr", 1e-10)
        (d / "scf.in").write_text(t)

    def hp_scf():
        write_scf(u_input)
        rc = mgr.run(job, "pw.x", d / "scf.in", d / "scf.out", np_, cwd=d)
        _check(job, "hp_scf", d / "scf.out", rc)
    _timed(job, "hp_scf", hp_scf)

    def hp():
        q = [int(x) for x in (opts.get("hp_qgrid") or hp_qgrid(text))]
        (d / "hp.in").write_text(f"&INPUTHP\n  prefix = '{prefix}'\n  outdir = '{outdir}'\n"
                                 f"  nq1 = {q[0]}, nq2 = {q[1]}, nq3 = {q[2]}\n  conv_thr_chi = 1.0d-5\n"
                                 f"  alpha_mix(1) = 0.1\n  niter_max = 200\n  iverbosity = 2\n/\n")
        job.log(f"hp.x q-grid {q[0]}x{q[1]}x{q[2]}" + (f"; up to {ncycles} cycles until U changes by less than "
                                                        f"{tol:g} eV" if ncycles > 1 else ""))
        u_cur, history, converged = dict(u_input), [], False
        for cycle in range(1, ncycles + 1):
            if cycle > 1:
                # keep the previous cycle's files, then a new DFT+U ground state with the U just computed
                for f in list(d.glob("*.out")) + list(d.glob("*Hubbard_parameters.dat")):
                    if "_cycle" not in f.stem:
                        f.rename(f.with_name(f"{f.stem}_cycle{cycle - 1}{f.suffix}"))
                shutil.rmtree(scratch, ignore_errors=True)
                scratch.mkdir(parents=True, exist_ok=True)
                write_scf(u_cur)
                job.log(f"Hubbard U cycle {cycle}: SCF with " + ", ".join(f"{k} {v:.2f}" for k, v in u_cur.items()) + " eV")
                rc = mgr.run(job, "pw.x", d / "scf.in", d / "scf.out", np_, cwd=d)
                _check(job, "hp", d / "scf.out", rc)
            computed = hp_once()
            change = max(abs(computed.get(k, v) - v) for k, v in u_cur.items())
            history.append({"cycle": cycle, "U_in": dict(u_cur), "U_out": computed, "max_change_eV": change})
            u_cur = {k: computed.get(k, v) for k, v in u_cur.items()}
            if ncycles > 1:
                job.log(f"Hubbard U cycle {cycle}: " + ", ".join(f"{k} {v:.3f}" for k, v in computed.items())
                        + f" eV (largest change {change:.3f} eV)")
            if change < tol:
                converged = True
                break
        card = f"HUBBARD ({proj})\n" + "\n".join(f"U {k} {v:.4f}" for k, v in u_cur.items()) + "\n"
        scf_in.write_text(qein.replace_card(scf_in.read_text(), "HUBBARD", card))
        summary = [{"manifold": k, "U_input_eV": u_input[k], "U_hp_eV": u_cur[k]} for k in u_input]
        (d / "hubbard.json").write_text(json.dumps({"qgrid": q, "values": summary, "cycles": history,
                                                    "max_cycles": ncycles, "tol_eV": tol,
                                                    "converged": converged if ncycles > 1 else None}, indent=1))
        results["hubbard_hp"] = summary
        job.log("Hubbard U from hp.x: " + ", ".join(f"{s['manifold']} {s['U_hp_eV']:.2f} eV (was {s['U_input_eV']:g})"
                                                   for s in summary) + "; scf.in updated."
                + ("" if ncycles == 1 else f" Self-consistent after {len(history)} cycles." if converged
                   else f" Not converged to {tol:g} eV after {ncycles} cycles; the last values are used."))
        shutil.rmtree(scratch, ignore_errors=True)

    def hp_once() -> dict[str, float]:
        """One hp.x run on the current DFT+U ground state in d/ (scf.out); returns the computed U per manifold."""
        rc = mgr.run(job, "hp.x", d / "hp.in", d / "hp.out", np_, cwd=d)
        hpo = (d / "hp.out").read_text(errors="replace")
        parsed = qein.parse_input((d / "scf.in").read_text())
        if ("Fermi energy shift is zero" in hpo
                and str(qein.get(parsed, "system", "occupations", "")).strip("'\"").lower() == "smearing"
                and int(qein.get(parsed, "system", "nspin", 1) or 1) == 2):
            # A magnetic insulator run with smearing: hp.x needs fixed occupations. Two-step procedure of
            # QE's HP/example02: take the total magnetisation of the smearing SCF, rerun with fixed occupations.
            (d / "hp.out").rename(d / "hp_smearing.out")
            mag = qeout.parse_pw((d / "scf.out").read_text(errors="replace")).get("total_mag") or 0.0
            job.log(f"hp.x: the system has a gap, so it is rerun with fixed occupations (nspin = 2, "
                    f"tot_magnetization = {round(mag)}), as QE's HP example 02 does for magnetic insulators.")
            t = (d / "scf.in").read_text()
            for k in ("smearing", "degauss"):
                t = qein.remove_param(t, "system", k)
            t = qein.set_param(t, "system", "occupations", "fixed")
            t = qein.set_param(t, "system", "tot_magnetization", int(round(mag)))
            (d / "scf_fixed.in").write_text(t)
            rc = mgr.run(job, "pw.x", d / "scf_fixed.in", d / "scf_fixed.out", np_, cwd=d)
            _check(job, "hp", d / "scf_fixed.out", rc)
            rc = mgr.run(job, "hp.x", d / "hp.in", d / "hp.out", np_, cwd=d)
        _check(job, "hp", d / "hp.out", rc)
        par = d / f"{prefix}.Hubbard_parameters.dat"
        if not par.exists():
            cand = [f for f in list(d.glob("*Hubbard_parameters.dat")) + list(scratch.glob("*Hubbard_parameters.dat"))
                    if "_cycle" not in f.name]
            par = cand[0] if cand else par
        ptxt = par.read_text(errors="replace") if par.exists() else ""
        computed = hp_u_values(ptxt)
        if not computed:
            raise RuntimeError("hp.x wrote no Hubbard U values in Hubbard_parameters.dat (see hubbard/hp.out).")
        return computed
    _timed(job, "hp", hp)


def replace_pseudo_names(text: str, repl: dict[str, str]) -> str:
    """Swap pseudopotential file names in ATOMIC_SPECIES (label mass file)."""
    parsed = qein.parse_input(text)
    card = parsed["cards"].get("ATOMIC_SPECIES")
    if not card:
        return text
    lines = []
    for ln in card["lines"]:
        p = ln.split()
        if len(p) >= 3 and p[2] in repl:
            p[2] = repl[p[2]]
        lines.append("  " + " ".join(p))
    return qein.replace_card(text, "ATOMIC_SPECIES", "ATOMIC_SPECIES\n" + "\n".join(lines) + "\n")


def _wyckoff_input(text: str, outdir: Path) -> str:
    """Throw-away pw.x input that only expands crystal_sg Wyckoff letters: tiny cutoff, one SCF iteration."""
    t = qein.set_param(text, "control", "calculation", "scf")
    t = qein.set_param(t, "control", "outdir", str(outdir) + "/")
    t = qein.set_param(t, "control", "disk_io", "none")
    t = qein.set_param(t, "system", "ecutwfc", 10.0)
    t = qein.set_param(t, "system", "ecutrho", 40.0)
    t = qein.remove_param(t, "system", "nbnd")
    t = qein.set_param(t, "electrons", "electron_maxstep", 1)
    return qein.replace_card(t, "K_POINTS", "K_POINTS gamma\n")


def expand_wyckoff(mgr: "Manager", job: Job, text: str):
    """Let pw.x expand crystal_sg Wyckoff letters (it has the tables): a throw-away run at a tiny cutoff, stopped
    after one SCF iteration, whose output lists every atom. Returns ase.Atoms with info labels / space_group."""
    wd = job.scratch / "wyckoff"
    wd.mkdir(parents=True, exist_ok=True)
    (job.dir / "wyckoff.in").write_text(_wyckoff_input(text, wd))
    mgr.run(job, "pw.x", job.dir / "wyckoff.in", job.dir / "wyckoff.out", 1, use_mpi=False)
    out = (job.dir / "wyckoff.out").read_text(errors="replace")
    if "site n." not in out:
        raise RuntimeError("pw.x could not expand the Wyckoff positions (see wyckoff.out).")
    atoms = _atoms_from_wyckoff_out(out, text)
    shutil.rmtree(wd, ignore_errors=True)
    return atoms


def wyckoff_preview(text: str, uploaded: dict[str, bytes]) -> tuple[str, str] | None:
    """For the input preview: expand Wyckoff letters with a short serial pw.x run (a few seconds) in a temporary
    folder. Returns (input with an explicit ibrav = 0 cell, note), or None if a pseudopotential is not available
    locally yet (nothing is downloaded for a preview) or pw.x fails."""
    import tempfile
    names = [s["pseudo"] for s in qein.species_list(qein.parse_input(text))]
    SCRATCH.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=SCRATCH, prefix="preview_") as tmp:
        tmp = Path(tmp)
        for n in set(names):
            if n in uploaded:
                (tmp / pseudos.safe_name(n)).write_bytes(uploaded[n])
            else:
                f = pseudos.find(n)
                if not f:
                    return None
                shutil.copy(f, tmp / n)
        t = qein.set_param(_wyckoff_input(text, tmp / "out"), "control", "pseudo_dir", str(tmp) + "/")
        (tmp / "wyckoff.in").write_text(t)
        try:
            r = subprocess.run([exe("pw.x"), "-in", "wyckoff.in"], cwd=tmp, capture_output=True, text=True,
                               timeout=120, env={**os.environ, "OMP_NUM_THREADS": "1"}, stdin=subprocess.DEVNULL)
        except (OSError, subprocess.TimeoutExpired):
            return None
        if "site n." not in r.stdout:
            return None
        atoms = _atoms_from_wyckoff_out(r.stdout, text)
    t2, note = qein.explicit_structure(text, atoms)
    return t2, "Wyckoff positions expanded by pw.x for this preview: " + note.split(": ", 1)[1].replace(
        " in the conventional cell", "").split(", written as")[0] + "."


def _atoms_from_wyckoff_out(out: str, text: str):
    from ase import Atoms
    from . import fdraman
    fr = fdraman.qe_frame(out)
    labels = fr["labels"]
    # element of each species from its pseudopotential file name ("Ni.pbe-..." -> Ni), else from the label
    el_of = {}
    for sp in qein.species_list(qein.parse_input(text)):
        m = re.match(r"([A-Za-z]{1,2})", sp["pseudo"])
        e = m.group(1).capitalize() if m else ""
        el_of[sp["label"]] = e if e in _ELEMENTS else e[:1]
    sym = []
    for lb in labels:
        s = el_of.get(lb) or re.sub(r"[^A-Za-z]", "", lb)[:2].capitalize()
        sym.append(s if s in _ELEMENTS else s[:1])
    atoms = Atoms(sym, positions=fr["tau"] * fdraman.BOHR_A, cell=fr["cell"] * fdraman.BOHR_A, pbc=True)
    atoms.info["labels"] = labels
    atoms.info["space_group"] = qein.get(qein.parse_input(text), "system", "space_group")
    return atoms


_ELEMENTS = {"H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
             "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",
             "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La",
             "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re",
             "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu"}


def is_molecule(text: str) -> bool:
    """Isolated molecule or cluster in a box: an empty gap of at least 6 Angstrom along all three axes."""
    try:
        return len(qein.vacuum_axes(qein.read_structure(text))) == 3
    except Exception:
        return False


def _diag_failed(out: Path) -> bool:
    """pw.x stopped because Davidson left bands unconverged (common for non-collinear / spin-orbit bands)."""
    try:
        return "too many bands are not converged" in out.read_text(errors="replace")
    except OSError:
        return False


def _check(job: Job, step: str, out: Path, rc: int, required=True) -> bool:
    text = out.read_text(errors="replace") if out.exists() else ""
    ok = "JOB DONE" in text
    errs = qeout.errors_of(text)
    if "convergence NOT achieved" in text:
        ok = False
        errs.append("SCF convergence NOT achieved (try smaller mixing_beta, more electron_maxstep, or smearing).")
    if ok:
        return True
    tail = "\n".join(text.splitlines()[-15:])
    msg = "; ".join(errs) if errs else f"exit code {rc}, no 'JOB DONE'. Last lines:\n{tail}"
    hint = _hint(text + (out.with_suffix(".err").read_text(errors="replace") if out.with_suffix(".err").exists() else ""))
    job.step(step, status="failed", error=msg + (f"\nHint: {hint}" if hint else ""))
    job.log(f"{step} FAILED: {msg}")
    if required:
        raise RuntimeError(f"{step} failed: {msg}" + (f" — {hint}" if hint else ""))
    return False


def _hint(text: str) -> str:
    rules = [
        ("Gamma-point tricks", "the SCF used K_POINTS gamma, which ph.x/gipaw.x cannot read; use "
                               "'K_POINTS automatic 1 1 1 0 0 0' (QE Studio now does this itself)."),
        ("signal 9", "the program was killed, almost always for running out of memory (WSL RAM): use fewer MPI "
                     "processes, a lower cutoff or, for a molecule/slab, less vacuum. Raman needs the most memory."),
        ("nb less than the number of proc", "too many MPI processes for this few bands: use fewer processes "
                                            "(QE Studio retries projwfc.x with 1)."),
        ("read_rhog", "tmp/ was written by a different QE version or a failed run: rerun the whole job."),
        ("reading bands namelist", "bands.x input is malformed (missing newline after '/')."),
        ("not found", "a file is missing (pseudopotential or save folder)."),
        ("buffer overflow", "this is the broken apt QE 6.7 – make sure the conda QE is used."),
        ("not enough slots", "lower the number of MPI processes."),
        ("cholesky", "diagonalization problem: try diagonalization='cg' or a different mixing_beta."),
        ("S matrix not positive definite", "in pw.x: atoms may be too close (check positions / cell); in gipaw.x: "
                                           "try diagonalization = 'cg' (QE Studio retries with it automatically)."),
        ("too many bands are not converged", "try diagonalization='cg' or a larger ecutwfc."),
    ]
    for key, h in rules:
        if key.lower() in text.lower():
            return h
    return ""


def _timed(job: Job, name: str, fn):
    t0 = time.time()
    job.step(name, status="running", started=t0)
    job.update(current_step=name)
    job.log(f"--- {name} ---")
    try:
        res = fn()
    except Exception as e:
        # mark this step, not only the job, as failed (otherwise it stays "running" on the run page)
        cur = next((s for s in job.load().get("steps", []) if s["name"] == name), {})
        if cur.get("status") not in ("failed", "skipped"):
            job.step(name, status="failed", error=str(e),
                     seconds=round(time.time() - t0, 2))
        raise
    cur = next((s for s in job.load().get("steps", []) if s["name"] == name), {})
    if cur.get("status") in ("failed", "skipped"):
        job.step(name, seconds=round(time.time() - t0, 2))
    else:
        job.step(name, status="done", seconds=round(time.time() - t0, 2))
    return res


def run_pipeline(mgr: Manager, job: Job):
    st = job.update(status="running", started=time.time())
    opts = st["options"]
    np_ = max(1, int(opts.get("np") or physical_cores()))
    if config.PUBLIC:
        np_ = min(np_, physical_cores())
    d = job.dir
    scf_in = d / "scf.in"
    text = scf_in.read_text()
    parsed = qein.parse_input(text)
    prefix = str(qein.get(parsed, "control", "prefix", "pwscf"))
    results: dict = {"prefix": prefix, "np": np_}
    outdir = str(job.scratch) + "/"
    # resume (batch.py --resume): continue a run that was stopped, e.g. by a cluster's wall-time limit. A finished
    # relaxation and finished Gamma phonons are kept, an unfinished relaxation continues from its last structure,
    # finite-difference Raman skips the modes already in fdraman.json; everything else runs again.
    resume = bool(st.get("resume"))
    if resume:
        job.log(f"--- resumed on {os.uname().nodename if hasattr(os, 'uname') else 'this computer'} "
                f"with {np_} MPI processes ---")

    # ---- prepare
    def prepare():
        t = text
        t = qein.set_param(t, "control", "outdir", outdir)
        t = qein.set_param(t, "control", "pseudo_dir", "./pseudos/")
        t = qein.remove_param(t, "control", "wfcdir")  # would write outside the run folder
        if config.MAX_STEP_SECONDS:
            t = qein.set_param(t, "control", "max_seconds", float(max(60, config.MAX_STEP_SECONDS - 30)))
        calc = str(qein.get(parsed, "control", "calculation", "scf")).lower()
        if calc != "scf":       # relax/vc-relax run in their own step; scf.in then gets the relaxed structure
            t = qein.set_param(t, "control", "calculation", "scf")
        wyckoff = qein.has_wyckoff(t)
        if not wyckoff:
            t, sg_note = qein.explicit_structure(t)   # crystal_sg -> explicit ibrav = 0 cell used by every step
            if sg_note:
                job.log(sg_note)
                results["structure_note"] = sg_note
        scf_in.write_text(t)
        names = [s["pseudo"] for s in qein.species_list(parsed)]
        extra = []
        orig_pd = qein.get(parsed, "control", "pseudo_dir")
        if orig_pd and os.path.isabs(str(orig_pd)):
            extra.append(Path(str(orig_pd)))
        info = pseudos.ensure(names, d / "pseudos", extra=extra,
                              allow_download=opts.get("download_pseudos", True), log=job.log)
        results["pseudos"] = info
        repl = {n: v["replaced_by"] for n, v in info.items() if v.get("replaced_by")}
        if repl:
            t = replace_pseudo_names(scf_in.read_text(), repl)
            scf_in.write_text(t)
            names = [repl.get(n, n) for n in names]
            results["pseudo_note"] = ("Pseudopotential not in the QE library, replaced by the nearest existing "
                                      "PSlibrary file of the same element and functional: "
                                      + ", ".join(f"{a} → {b}" for a, b in repl.items()) + ".")
            job.update(pseudo_note=results["pseudo_note"])
        if not resume:
            shutil.rmtree(job.scratch, ignore_errors=True)  # never reuse a save dir from another run/version
        job.scratch.mkdir(parents=True, exist_ok=True)
        job.log(f"Scratch (outdir) folder: {outdir}")
        job.log(f"Pseudopotentials ready: {', '.join(names)}")
        if wyckoff:
            atoms = expand_wyckoff(mgr, job, t)
            t2, sg_note = qein.explicit_structure(t, atoms)
            sg_note = "Wyckoff positions expanded by pw.x: " + sg_note.split(": ", 1)[1].replace(" in the conventional cell", "")
            job.log(sg_note)
            results["structure_note"] = sg_note
            scf_in.write_text(t2)
    _timed(job, "prepare", prepare)

    # ---- Hubbard U from linear response (hp.x): replaces the HUBBARD card's values before anything else runs
    if any(s["name"] == "hp" for s in st["steps"]):
        try:
            run_hp(mgr, job, scf_in, prefix, opts, np_, results)
        except Exception as e:
            if job.cancelled:
                raise
            job.log(f"Hubbard U from hp.x failed: {e} The input's U values are used.")
            for s_ in ("hp_scf", "hp"):
                cur = next((x for x in job.load()["steps"] if x["name"] == s_), {})
                if cur.get("status") in ("pending", "running"):
                    job.step(s_, status="failed", error=f"{e} The input's U values are used instead.")

    # ---- relaxation: every later step (SCF, bands, DOS, phonons, IR/Raman, UV-Vis, NMR) uses the relaxed structure
    rmode = st.get("relax_mode")
    relax_done = resume and (d / "relax.json").exists()
    if rmode and relax_done:
        job.step("relax", status="done", error="Kept from the earlier run (resumed).")
        job.log("relax: finished in the earlier run; scf.in already has the relaxed structure.")
    elif rmode and resume and (d / "relax.out").exists() and \
            re.search(r"^!", (d / "relax.out").read_text(errors="replace"), re.M):
        n = 1
        while (d / f"relax_part{n}.out").exists():
            n += 1
        try:
            new_text, _ = relaxed_input(scf_in.read_text(), d / "relax.out", rmode)
            scf_in.write_text(new_text)
            how = "continuing from its last structure"
        except Exception as e:          # output cut off in the middle of a structure block
            how = f"its last structure could not be read ({e}), so the relaxation starts again"
        shutil.move(str(d / "relax.out"), str(d / f"relax_part{n}.out"))
        job.log(f"relax: the earlier run stopped before converging; {how} (earlier output kept as "
                f"relax_part{n}.out).")
    if rmode and not relax_done and any(s["name"] == "relax" for s in st["steps"]):
        def relax():
            rd = job.scratch / "relax"
            rd.mkdir(parents=True, exist_ok=True)
            (d / "relax.in").write_text(relax_input(scf_in.read_text(), rmode, str(rd) + "/"))
            rc = mgr.run(job, "pw.x", d / "relax.in", d / "relax.out", np_)
            out_text = (d / "relax.out").read_text(errors="replace") if (d / "relax.out").exists() else ""
            if not re.search(r"^!", out_text, re.M):
                _check(job, "relax", d / "relax.out", rc)          # nothing usable: report the error and stop
            new_text, summary = relaxed_input(scf_in.read_text(), d / "relax.out", rmode)
            scf_in.write_text(new_text)
            (d / "relax.json").write_text(json.dumps(summary, indent=1))
            shutil.rmtree(rd, ignore_errors=True)
            job.log(f"Relaxed structure ({rmode}, {summary['bfgs_steps']} SCF cycles, "
                    f"{'converged' if summary['converged'] else 'NOT converged - using the last structure'}): "
                    f"V {summary['volume_before_A3']:.3f} -> {summary['volume_after_A3']:.3f} A^3; scf.in updated.")
            if not summary["converged"]:
                job.step("relax", error="The relaxation did not converge (see relax.out); the last structure is used.")
        _timed(job, "relax", relax)

    # ---- SCF
    def scf():
        rc = mgr.run(job, "pw.x", scf_in, d / "scf.out", np_)
        _check(job, "scf", d / "scf.out", rc)
        if not (job.scratch / f"{prefix}.save" / "data-file-schema.xml").exists():
            raise RuntimeError(f"SCF finished but {outdir}{prefix}.save is missing.")
        return qeout.parse_pw((d / "scf.out").read_text())
    scf_res = _timed(job, "scf", scf)
    results["scf"] = _slim(scf_res)
    nelec = scf_res.get("nelec") or 0
    scf_text_final = scf_in.read_text()
    p_final = qein.parse_input(scf_text_final)
    occ = str(qein.get(p_final, "system", "occupations", "fixed")).lower()
    noncolin = bool(qein.get(p_final, "system", "noncolin", False))
    nocc = nelec if noncolin else nelec / 2
    nbnd_scf = scf_res.get("nbnd") or int(math.ceil(nocc))
    nbnd_extra = max(nbnd_scf, int(math.ceil(nocc)) + max(4, int(math.ceil(0.3 * nocc))))
    # For relax/vc-relax the later steps use the relaxed structure (QE reads it from the save dir).
    base_calc_text = scf_text_final

    molecule = is_molecule(base_calc_text)
    if molecule:
        msg = ("Molecule in a box (vacuum on all sides): a band structure has no meaning (all bands are flat), "
               "so it is skipped. The DOS shows the molecular levels; vibrations come from IR & Raman.")
        for s_ in ("bands", "bandsx"):
            if any(s["name"] == s_ for s in st["steps"]):
                job.step(s_, status="skipped", error=msg)
        if any(s["name"] == "bands" for s in st["steps"]):
            job.log(msg)

    # ---- bands
    if not molecule and any(s["name"] == "bands" for s in st["steps"]):
        def bands():
            atoms = qein.read_structure(base_calc_text)
            path = (opts.get("kpath") or "").strip() or None
            kp = qein.make_kpath(atoms, path=path, density=float(opts.get("kdensity") or 40))
            t = qein.set_param(base_calc_text, "control", "calculation", "bands")
            t = qein.set_param(t, "control", "verbosity", "high")
            t = qein.set_param(t, "system", "nbnd", int(opts.get("nbnd_bands") or nbnd_extra))
            t = qein.replace_card(t, "K_POINTS", kp["card"])
            (d / "bands.in").write_text(t)
            (d / "kpath.json").write_text(json.dumps(kp, indent=1))
            rc = mgr.run(job, "pw.x", d / "bands.in", d / "bands.out", np_)
            if _diag_failed(d / "bands.out"):
                job.log("bands: Davidson left bands unconverged; retrying with diagonalization = 'cg'")
                (d / "bands.in").write_text(qein.set_param(t, "electrons", "diagonalization", "cg"))
                rc = mgr.run(job, "pw.x", d / "bands.in", d / "bands.out", np_)
            _check(job, "bands", d / "bands.out", rc)
            return kp
        kp = _timed(job, "bands", bands)

        def bandsx():
            (d / "bands_pp.in").write_text(
                f"&BANDS\n  prefix = '{prefix}'\n  outdir = '{outdir}'\n  filband = '{prefix}_bands.dat'\n"
                f"  lsym = .false.\n/\n")
            rc = mgr.run(job, "bands.x", d / "bands_pp.in", d / "bands_pp.out", 1, use_mpi=False)
            _check(job, "bandsx", d / "bands_pp.out", rc, required=False)
        try:
            _timed(job, "bandsx", bandsx)
        except Exception as e:
            job.step("bandsx", status="failed", error=str(e))

    # ---- NSCF + DOS + PDOS
    if any(s["name"] == "nscf" for s in st["steps"]):
        def nscf():
            t = qein.set_param(base_calc_text, "control", "calculation", "nscf")
            t = qein.set_param(t, "control", "verbosity", "high")
            t = qein.set_param(t, "system", "nbnd", int(opts.get("nbnd_bands") or nbnd_extra))
            if molecule:
                # A molecule has discrete levels: a k-grid only repeats them (and multiplies time and memory by the
                # number of k-points), and tetrahedra need a grid. Gamma only; dos.x / projwfc.x broaden the levels.
                grid = "Γ only"
                t = qein.replace_card(t, "K_POINTS", "K_POINTS gamma\n")
                job.log("Molecule in a box: NSCF at Γ only (empty levels added for the LUMO); the DOS is the "
                        "molecular levels broadened by a Gaussian.")
            else:
                grid = opts.get("nscf_grid")
                if not grid:
                    atoms = qein.read_structure(base_calc_text)
                    kinfo = qein.kpoints_info(p_final)
                    grid = ([min(2 * g, 24) for g in kinfo["grid"]] if kinfo.get("grid")
                            else qein.kgrid_for_density(atoms, 12))
                grid = [int(x) for x in grid]
                if occ != "smearing":
                    t = qein.set_param(t, "system", "occupations", "tetrahedra_opt")
                t = qein.replace_card(t, "K_POINTS", "K_POINTS automatic\n  {} {} {} 0 0 0\n".format(*grid))
            (d / "nscf.in").write_text(t)
            rc = mgr.run(job, "pw.x", d / "nscf.in", d / "nscf.out", np_)
            if _diag_failed(d / "nscf.out"):
                job.log("nscf: Davidson left bands unconverged; retrying with diagonalization = 'cg'")
                (d / "nscf.in").write_text(qein.set_param(t, "electrons", "diagonalization", "cg"))
                rc = mgr.run(job, "pw.x", d / "nscf.in", d / "nscf.out", np_)
            _check(job, "nscf", d / "nscf.out", rc)
            results["nscf_grid"] = grid
        ok_nscf = True
        try:
            _timed(job, "nscf", nscf)
        except Exception as e:
            ok_nscf = False
            job.step("nscf", status="failed", error=str(e))
            for s in ("dos", "pdos"):
                job.step(s, status="skipped")
        if ok_nscf:
            # Gaussian broadening (Ry) of the discrete molecular levels, ~0.1 eV; crystals use the NSCF's own method.
            broad = "  degauss = 0.0074\n" if molecule and occ != "smearing" else ""

            def dos():
                (d / "dos.in").write_text(
                    f"&DOS\n  prefix = '{prefix}'\n  outdir = '{outdir}'\n  fildos = '{prefix}.dos'\n  DeltaE = 0.01\n"
                    f"{broad}/\n")
                rc = mgr.run(job, "dos.x", d / "dos.in", d / "dos.out", np_)
                _check(job, "dos", d / "dos.out", rc, required=False)
            def pdos():
                (d / "projwfc.in").write_text(
                    f"&PROJWFC\n  prefix = '{prefix}'\n  outdir = '{outdir}'\n  filpdos = '{prefix}'\n  DeltaE = 0.01\n"
                    f"{broad}/\n")
                rc = mgr.run(job, "projwfc.x", d / "projwfc.in", d / "projwfc.out", np_)
                txt = (d / "projwfc.out").read_text(errors="replace") if (d / "projwfc.out").exists() else ""
                if np_ > 1 and "JOB DONE" not in txt:
                    # e.g. 'blk2cyc_zredist: nb less than the number of proc' (few bands, many MPI processes)
                    job.log("projwfc.x failed with several MPI processes; retrying with 1 (it is quick).")
                    rc = mgr.run(job, "projwfc.x", d / "projwfc.in", d / "projwfc.out", 1)
                _check(job, "pdos", d / "projwfc.out", rc, required=False)
            for name, fn in (("dos", dos), ("pdos", pdos)):
                try:
                    _timed(job, name, fn)
                except Exception as e:
                    job.step(name, status="failed", error=str(e))

    # ---- phonons
    if opts.get("phonons") and molecule:
        msg = ("Molecule in a box: a phonon dispersion is meaningless (the q-grid only couples copies of the molecule "
               "through vacuum). Tick IR & Raman for the vibrational frequencies at Γ instead.")
        for s_ in ("ph_scf", "ph", "q2r", "matdyn"):
            job.step(s_, status="skipped", error=msg)
        job.log(msg)
    elif opts.get("phonons") and opts.get("qha"):
        try:
            run_phonons(mgr, job, base_calc_text, prefix, opts, np_)
            _timed(job, "qha", lambda: run_qha(mgr, job, base_calc_text, prefix, opts, np_))
        except Exception as e:
            if job.cancelled:
                raise
            job.log(f"Phonons / quasi-harmonic stopped: {e}")
            for s_ in ("ph_scf", "ph", "q2r", "matdyn", "qha"):
                cur = next((x for x in job.load()["steps"] if x["name"] == s_), {})
                if cur.get("status") in ("pending", "running"):
                    job.step(s_, status="skipped" if cur.get("status") == "pending" else "failed",
                             **({} if cur.get("status") == "pending" else {"error": str(e)}))
    elif opts.get("phonons"):
        try:
            run_phonons(mgr, job, base_calc_text, prefix, opts, np_)
        except Exception as e:
            job.log(f"Phonons stopped: {e}")
            for s_ in ("ph_scf", "ph", "q2r", "matdyn"):
                cur = next((x for x in job.load()["steps"] if x["name"] == s_), {})
                if cur.get("status") in ("pending", "running"):
                    job.step(s_, status="skipped" if cur.get("status") == "pending" else "failed",
                             **({} if cur.get("status") == "pending" else {"error": str(e)}))

    # ---- IR / Raman
    if opts.get("spectra"):
        try:
            run_spectra(mgr, job, base_calc_text, prefix, scf_res, np_)
        except Exception as e:
            job.log(f"IR/Raman stopped: {e}")
            for s_ in ("sp_scf", "sp_ph", "dynmat"):
                cur = next((x for x in job.load()["steps"] if x["name"] == s_), {})
                if cur.get("status") in ("pending", "running"):
                    job.step(s_, status="skipped" if cur.get("status") == "pending" else "failed",
                             **({} if cur.get("status") == "pending" else {"error": str(e)}))

    # ---- UV-Vis
    if opts.get("uvvis"):
        try:
            run_uvvis(mgr, job, base_calc_text, prefix, opts, np_)
        except Exception as e:
            job.log(f"UV-Vis stopped: {e}")
            for s_ in ("uv_nscf", "optics"):
                cur = next((x for x in job.load()["steps"] if x["name"] == s_), {})
                if cur.get("status") in ("pending", "running"):
                    job.step(s_, status="skipped" if cur.get("status") == "pending" else "failed",
                             **({} if cur.get("status") == "pending" else {"error": str(e)}))

    # ---- NMR
    if opts.get("nmr"):
        try:
            run_nmr(mgr, job, base_calc_text, prefix, np_)
        except Exception as e:
            if job.cancelled:
                raise
            job.log(f"NMR stopped: {e}")
            for s_ in ("gipaw_build", "nmr_scf", "nmr"):
                cur = next((x for x in job.load()["steps"] if x["name"] == s_), {})
                if cur.get("status") in ("pending", "running"):
                    job.step(s_, status="skipped" if cur.get("status") == "pending" else "failed",
                             **({} if cur.get("status") == "pending" else {"error": str(e)}))

    # ---- convergence tests
    if opts.get("conv"):
        _timed(job, "conv_ecut", lambda: convergence(mgr, job, base_calc_text, "ecut", opts, np_))
        _timed(job, "conv_k", lambda: convergence(mgr, job, base_calc_text, "k", opts, np_))

    # ---- analysis
    _timed(job, "analysis", lambda: analyse_job(job))
    final = job.load()
    failed = [s["name"] for s in final["steps"] if s.get("status") == "failed"]
    job.update(status="done" if not failed else "done_with_errors", finished=time.time(), current_step=None,
               failed_steps=failed)
    if not opts.get("keep_scratch"):
        shutil.rmtree(job.scratch, ignore_errors=True)
    job.log("Pipeline finished" + (f" with failed steps: {failed}" if failed else "."))


def _slim(d: dict) -> dict:
    return {k: v for k, v in d.items() if k not in ("bands",)}


# --------------------------------------------------------------------------- phonons
def default_qgrid(atoms) -> list[int]:
    """About 4 q-points along the shortest reciprocal-space direction, fewer for big cells."""
    return qein.kgrid_for_density(atoms, 4 if len(atoms) <= 8 else 2)


def run_phonons(mgr: Manager, job: Job, text: str, prefix: str, opts: dict, np_: int):
    """Tight SCF -> ph.x (DFPT on a q-grid) -> q2r.x -> matdyn.x (path + DOS), in runs/<id>/phonon/.

    Uses its own scratch folder: ph.x needs the save directory of a plain SCF, and the bands/NSCF
    steps overwrite the wavefunctions in the main one.
    """
    pd = job.dir / "phonon"
    pd.mkdir(exist_ok=True)
    ph_scratch = job.scratch / "phonon"
    ph_scratch.mkdir(parents=True, exist_ok=True)
    outdir = str(ph_scratch) + "/"
    atoms = qein.read_structure(text)
    q = [int(x) for x in (opts.get("ph_qgrid") or default_qgrid(atoms))]
    job.log(f"Phonon q-grid: {q[0]}x{q[1]}x{q[2]}")

    def ph_scf():
        t = qein.set_param(text, "control", "calculation", "scf")
        t = qein.set_param(t, "control", "outdir", outdir)
        t = qein.set_param(t, "control", "pseudo_dir", "../pseudos/")
        t = qein.set_param(t, "control", "tprnfor", True)
        cthr = qein.get(qein.parse_input(text), "electrons", "conv_thr", 1e-6)
        try:
            cthr = float(cthr)
        except (TypeError, ValueError):
            cthr = 1e-6
        t = qein.set_param(t, "electrons", "conv_thr", min(cthr, 1e-12 * max(1, len(atoms))))
        t = _no_gamma_tricks(job, t, "ph_scf")
        (pd / "scf.in").write_text(t)
        rc = mgr.run(job, "pw.x", pd / "scf.in", pd / "scf.out", np_, cwd=pd)
        _check(job, "ph_scf", pd / "scf.out", rc)
    _timed(job, "ph_scf", ph_scf)

    def ph():
        (pd / "ph.in").write_text(phonon.ph_input(prefix, outdir, q))
        rc = mgr.run(job, "ph.x", pd / "ph.in", pd / "ph.out", np_, cwd=pd)
        _check(job, "ph", pd / "ph.out", rc)
    _timed(job, "ph", ph)

    def q2r():
        (pd / "q2r.in").write_text(phonon.q2r_input(prefix))
        rc = mgr.run(job, "q2r.x", pd / "q2r.in", pd / "q2r.out", 1, use_mpi=False, cwd=pd)
        _check(job, "q2r", pd / "q2r.out", rc)
    _timed(job, "q2r", q2r)

    def matdyn():
        kp = qein.make_kpath(atoms, path=(opts.get("kpath") or "").strip() or None, density=25)
        (pd / "qpath.json").write_text(json.dumps(kp, indent=1))
        (pd / "matdyn.in").write_text(phonon.matdyn_path_input(prefix, kp["card"]))
        rc = mgr.run(job, "matdyn.x", pd / "matdyn.in", pd / "matdyn.out", 1, use_mpi=False, cwd=pd)
        _check(job, "matdyn", pd / "matdyn.out", rc)
        grid = qein.kgrid_for_density(atoms, 24 if len(atoms) <= 8 else 16)
        # broadening scaled to the frequency range: a fixed 3 cm^-1 is fine for Si (520 cm^-1) but leaves the
        # DOS of stiff materials (diamond, 1350 cm^-1) spiky on the same mesh
        try:
            wmax = float(np.max(phonon.parse_freq(pd / f"{prefix}.freq")["freq"]))
        except Exception:
            wmax = 0.0
        degauss = round(max(3.0, wmax / 150), 1)
        (pd / "matdyn_dos.in").write_text(phonon.matdyn_dos_input(prefix, grid, degauss_cm=degauss))
        rc = mgr.run(job, "matdyn.x", pd / "matdyn_dos.in", pd / "matdyn_dos.out", 1, use_mpi=False, cwd=pd)
        _check(job, "matdyn", pd / "matdyn_dos.out", rc)
        mesh = qein.kgrid_for_density(atoms, 16 if len(atoms) <= 8 else 8)
        (pd / "matdyn_mesh.in").write_text(phonon.matdyn_mesh_input(prefix, mesh))
        rc = mgr.run(job, "matdyn.x", pd / "matdyn_mesh.in", pd / "matdyn_mesh.out", 1, use_mpi=False, cwd=pd)
        _check(job, "matdyn", pd / "matdyn_mesh.out", rc, required=False)
    _timed(job, "matdyn", matdyn)


def run_qha(mgr: Manager, job: Job, text: str, prefix: str, opts: dict, np_: int):
    """Phonons at the other volumes of qha.STRAINS (the main phonon run is the unstrained one).
    Per volume: relax the positions at fixed cell, tight SCF, ph.x, q2r.x, matdyn.x on a uniform mesh."""
    from . import qha
    qd = job.dir / "qha"
    qd.mkdir(exist_ok=True)
    atoms = qein.read_structure(text)
    q = [int(x) for x in (opts.get("ph_qgrid") or default_qgrid(atoms))]
    mesh = qein.kgrid_for_density(atoms, 16 if len(atoms) <= 8 else 8)
    vols = []
    for i, s in enumerate(qha.STRAINS):
        if abs(s) < 1e-12:
            vols.append({"strain": s, "dir": "phonon", "scf": "phonon/scf.out", "mesh": f"phonon/{prefix}.mesh.freq"})
            continue
        vd = qd / f"v{i}"
        vd.mkdir(exist_ok=True)
        sc = job.scratch / "qha" / f"v{i}"
        sc.mkdir(parents=True, exist_ok=True)
        out_dir = str(sc) + "/"
        t = qha.scaled_input(text, s)
        t = qein.set_param(t, "control", "pseudo_dir", "../../pseudos/")
        t = _no_gamma_tricks(job, t, f"qha v{i}")
        job.log(f"Quasi-harmonic volume {i + 1}/{len(qha.STRAINS)}: linear strain {s:+.0%} "
                f"(V × {(1 + s) ** 3:.3f}), relax positions, SCF, ph.x {q[0]}x{q[1]}x{q[2]}")
        # positions at this volume (internal coordinates can change with the cell)
        (vd / "relax.in").write_text(relax_input(t, "relax", out_dir))
        rc = mgr.run(job, "pw.x", vd / "relax.in", vd / "relax.out", np_, cwd=vd)
        if re.search(r"^!", (vd / "relax.out").read_text(errors="replace"), re.M):
            t, _ = relaxed_input(t, vd / "relax.out", "relax")
            t = qein.set_param(t, "control", "pseudo_dir", "../../pseudos/")
        t = qein.set_param(t, "control", "calculation", "scf")
        t = qein.set_param(t, "control", "outdir", out_dir)
        t = qein.set_param(t, "control", "tprnfor", True)
        t = qein.set_param(t, "electrons", "conv_thr", 1e-12 * max(1, len(atoms)))
        (vd / "scf.in").write_text(t)
        rc = mgr.run(job, "pw.x", vd / "scf.in", vd / "scf.out", np_, cwd=vd)
        _check(job, "qha", vd / "scf.out", rc)
        (vd / "ph.in").write_text(phonon.ph_input(prefix, out_dir, q))
        rc = mgr.run(job, "ph.x", vd / "ph.in", vd / "ph.out", np_, cwd=vd)
        _check(job, "qha", vd / "ph.out", rc)
        (vd / "q2r.in").write_text(phonon.q2r_input(prefix))
        rc = mgr.run(job, "q2r.x", vd / "q2r.in", vd / "q2r.out", 1, use_mpi=False, cwd=vd)
        _check(job, "qha", vd / "q2r.out", rc)
        (vd / "matdyn_mesh.in").write_text(phonon.matdyn_mesh_input(prefix, mesh))
        rc = mgr.run(job, "matdyn.x", vd / "matdyn_mesh.in", vd / "matdyn_mesh.out", 1, use_mpi=False, cwd=vd)
        _check(job, "qha", vd / "matdyn_mesh.out", rc)
        shutil.rmtree(sc, ignore_errors=True)
        vols.append({"strain": s, "dir": f"qha/v{i}", "scf": f"qha/v{i}/scf.out", "mesh": f"qha/v{i}/{prefix}.mesh.freq"})
        (qd / "volumes.json").write_text(json.dumps(vols, indent=1))
    (qd / "volumes.json").write_text(json.dumps(vols, indent=1))


def analyse_qha(d: Path) -> dict | None:
    from . import qha
    vf = d / "qha" / "volumes.json"
    if not vf.exists():
        return None
    vols = json.loads(vf.read_text())
    if len(vols) < len(qha.STRAINS):
        return {"partial": f"{len(vols)} of {len(qha.STRAINS)} volumes"}
    V, E0, Fv, Cv, T, natoms = [], [], [], [], None, None
    for v in sorted(vols, key=lambda x: x["strain"]):
        so = qeout.parse_pw((d / v["scf"]).read_text(errors="replace"))
        natoms = so["nat"]
        V.append(so["volume_bohr3"] * qha_bohr3_A3)
        E0.append(so["energy_ry"] * qha.RY_EV)
        th = phonon.thermodynamics_modes(phonon.parse_freq(d / v["mesh"])["freq"], natoms)
        T = th["T"]
        Fv.append([f * 1000 / phonon.EV_JMOL * natoms for f in th["F"]])   # kJ/mol of atoms -> eV per cell
        Cv.append(th["Cv"])
    return qha.analyse(V, E0, Fv, Cv, T, natoms)


qha_bohr3_A3 = 0.529177210903 ** 3


def analyse_phonons(d: Path, prefix: str, symbols: list[str]) -> dict | None:
    pd = d / "phonon"
    fq = pd / f"{prefix}.freq"
    if not fq.exists():
        return None
    natoms = len(symbols)
    res: dict = {}
    f = phonon.parse_freq(fq)
    kp = json.loads((pd / "qpath.json").read_text()) if (pd / "qpath.json").exists() else None
    x = qeout.kpath_distance(f["q"], kp["jumps"] if kp else [])
    ticks = []
    if kp:
        for lbl, i in zip(kp["labels"], kp["indices"]):
            if i < len(x):
                name = qein.pretty_label(lbl)
                if ticks and abs(ticks[-1]["x"] - x[i]) < 1e-9:
                    ticks[-1]["label"] += "|" + name
                else:
                    ticks.append({"x": float(x[i]), "label": name})
    res["x"] = x.tolist()
    res["freq"] = f["freq"].T.tolist()            # [branch][q], cm^-1
    res["ticks"] = ticks
    fmin, fmax = float(f["freq"].min()), float(f["freq"].max())
    res["min_cm1"], res["max_cm1"] = fmin, fmax
    # Gamma frequencies after the acoustic sum rule (from the path), and before it (from fildyn1)
    g_idx = next((i for i, q in enumerate(f["q"]) if np.allclose(q, 0, atol=1e-6)), None)
    if g_idx is not None:
        res["gamma_cm1"] = f["freq"][g_idx].tolist()
    dyn1 = pd / f"{prefix}.dyn1"
    if dyn1.exists():
        raw = phonon.parse_dyn_gamma(dyn1)
        res["gamma_raw_cm1"] = raw
        res["asr_violation_cm1"] = float(max(abs(v) for v in sorted(raw, key=abs)[:3])) if len(raw) >= 3 else None
    dos_f = pd / f"{prefix}.phdos"
    mesh_f = pd / f"{prefix}.mesh.freq"
    if mesh_f.exists():
        th = phonon.thermodynamics_modes(phonon.parse_freq(mesh_f)["freq"], natoms)
        res["thermo"] = th
        res["zpe_mev_atom"] = th["zpe_ev_atom"] * 1000
        res["cv_300"] = phonon.value_at(th, "Cv", 300)
        res["s_300"] = phonon.value_at(th, "S", 300)
    if dos_f.exists():
        dd = phonon.parse_phdos(dos_f)
        res["dos"] = {"freq": dd["freq"].tolist(), "total": dd["dos"].tolist(), "elements": {}}
        for i, sym in enumerate(symbols[: len(dd["pdos_atoms"])]):
            cur = res["dos"]["elements"].setdefault(sym, np.zeros_like(dd["dos"]))
            res["dos"]["elements"][sym] = cur + dd["pdos_atoms"][i]
        res["dos"]["elements"] = {k: v.tolist() for k, v in res["dos"]["elements"].items()}
        if "thermo" not in res:  # older runs without the q-mesh: fall back to the DOS
            th = phonon.thermodynamics(dd["freq"], dd["dos"], natoms)
            res["thermo"] = th
            res["zpe_mev_atom"] = th["zpe_ev_atom"] * 1000
            res["cv_300"] = phonon.value_at(th, "Cv", 300)
            res["s_300"] = phonon.value_at(th, "S", 300)
    m = re.search(r"nq1\s*=\s*(\d+),\s*nq2\s*=\s*(\d+),\s*nq3\s*=\s*(\d+)", (pd / "ph.in").read_text()) if (pd / "ph.in").exists() else None
    res["qgrid"] = [int(m.group(i)) for i in (1, 2, 3)] if m else None
    res["stable"] = fmin > phonon.IMAG_THRESHOLD_CM1
    return res


# --------------------------------------------------------------------------- IR / Raman
def run_spectra(mgr: Manager, job: Job, text: str, prefix: str, scf_res: dict, np_: int):
    """Gamma-point ph.x with epsil (and lraman when allowed), then dynmat.x for TO and LO modes."""
    sd = job.dir / "spectra"
    sd.mkdir(exist_ok=True)
    parsed = qein.parse_input(text)
    occ = str(qein.get(parsed, "system", "occupations", "fixed")).lower()
    if occ != "fixed":
        msg = "IR/Raman need an insulator with occupations = 'fixed' (the dielectric response of a metal is not defined)."
        for s_ in ("sp_scf", "sp_ph", "dynmat"):
            job.step(s_, status="skipped", error=msg)
        (sd / "skipped.txt").write_text(msg)
        return
    types = sorted({cif.pseudo_kind(p) for p in (job.dir / "pseudos").iterdir() if p.is_file()})
    raman, why = spectra.raman_allowed(scf_res.get("xc"), types, occ)
    (sd / "raman_allowed.json").write_text(json.dumps({"raman": raman, "reason": why}))
    if not raman:
        job.log(f"Raman skipped: {why} IR is still calculated.")
    scratch = job.scratch / "spectra"
    scratch.mkdir(parents=True, exist_ok=True)
    outdir = str(scratch) + "/"

    def finished(f: Path) -> bool:
        return f.exists() and "JOB DONE" in f.read_text(errors="replace")

    # resume: Gamma phonons that finished are kept; ph.x that was stopped restarts with recover = .true. when
    # its scratch files (outdir/_ph0) survived; otherwise both steps run again
    resume = bool(job.load().get("resume"))
    ph_done = resume and finished(sd / "ph.out") and (sd / f"{prefix}.dynG").exists()
    ph_recover = (resume and not ph_done and finished(sd / "scf.out") and (sd / "ph.out").exists()
                  and (scratch / "_ph0").is_dir() and (scratch / f"{prefix}.save").is_dir())
    if ph_done or ph_recover:
        job.step("sp_scf", status="done", error="Kept from the earlier run (resumed).")
    if ph_done:
        job.step("sp_ph", status="done", error="Kept from the earlier run (resumed).")
        job.log("IR/Raman: Γ phonons finished in the earlier run; kept.")
    elif ph_recover:
        n = 1
        while (sd / f"ph_part{n}.out").exists():
            n += 1
        shutil.copy(sd / "ph.out", sd / f"ph_part{n}.out")
        job.log(f"IR/Raman: ph.x was stopped in the earlier run; restarting it with recover = .true. "
                f"(earlier output kept as spectra/ph_part{n}.out).")

    def sp_scf():
        t = qein.set_param(text, "control", "calculation", "scf")
        t = qein.set_param(t, "control", "outdir", outdir)
        t = qein.set_param(t, "control", "pseudo_dir", "../pseudos/")
        t = qein.set_param(t, "electrons", "conv_thr", 1e-12)
        t = _no_gamma_tricks(job, t, "sp_scf")
        iso = str(qein.get(qein.parse_input(t), "system", "assume_isolated", "none")).lower()
        if iso not in ("none", "2d"):
            # ph.x has no linear-response version of the Martyna-Tuckerman / Makov-Payne / ESM corrections; the
            # ground state must be the plain periodic one that ph.x also uses, or forces and response disagree.
            t = qein.remove_param(t, "system", "assume_isolated")
            job.log(f"sp_scf: assume_isolated = '{iso}' removed (ph.x has no response version of it). With "
                    f"vacuum around the molecule the effect on frequencies is small.")
        (sd / "scf.in").write_text(t)
        rc = mgr.run(job, "pw.x", sd / "scf.in", sd / "scf.out", np_, cwd=sd)
        _check(job, "sp_scf", sd / "scf.out", rc)
    if not (ph_done or ph_recover):
        _timed(job, "sp_scf", sp_scf)

    def sp_ph():
        t = spectra.ph_gamma_input(prefix, outdir, raman)
        if ph_recover:
            t = t.replace("  epsil = .true.\n", "  epsil = .true.\n  recover = .true.\n")
        (sd / "ph.in").write_text(t)
        rc = mgr.run(job, "ph.x", sd / "ph.in", sd / "ph.out", np_, cwd=sd)
        if ph_recover and not finished(sd / "ph.out") and not job.cancelled:
            # files cut off by the kill (e.g. the mixing history) can make the restart fail: start ph.x afresh
            err = "; ".join(qeout.errors_of((sd / "ph.out").read_text(errors="replace"))) \
                if (sd / "ph.out").exists() else ""
            job.log(f"ph.x restart failed ({err or f'exit code {rc}'}); running ph.x from the beginning.")
            shutil.copy(sd / "ph.out", sd / "ph_recover_failed.out")
            shutil.rmtree(scratch / "_ph0", ignore_errors=True)
            (sd / "ph.in").write_text(spectra.ph_gamma_input(prefix, outdir, raman))
            rc = mgr.run(job, "ph.x", sd / "ph.in", sd / "ph.out", np_, cwd=sd)
        _check(job, "sp_ph", sd / "ph.out", rc)
    if not ph_done:
        _timed(job, "sp_ph", sp_ph)

    molecule = is_molecule(text)

    def dyn():
        (sd / "dynmat.in").write_text(spectra.dynmat_input(prefix, molecule=molecule))
        rc = mgr.run(job, "dynmat.x", sd / "dynmat.in", sd / "dynmat.out", 1, use_mpi=False, cwd=sd)
        _check(job, "dynmat", sd / "dynmat.out", rc)
        if molecule:   # an isolated molecule has no LO-TO splitting (no macroscopic field)
            job.log("Molecule in a box: acoustic sum rule 'zero-dim' (translations and rotations), no LO modes.")
            return
        (sd / "dynmat_lo.in").write_text(spectra.dynmat_input(prefix, [1.0, 0.0, 0.0]))
        rc = mgr.run(job, "dynmat.x", sd / "dynmat_lo.in", sd / "dynmat_lo.out", 1, use_mpi=False, cwd=sd)
        _check(job, "dynmat", sd / "dynmat_lo.out", rc, required=False)
    _timed(job, "dynmat", dyn)

    opts = job.load().get("options", {})
    if raman or not opts.get("fd_raman", True):
        job.step("fd_raman", status="skipped",
                 error="Raman tensors came from ph.x (DFPT)." if raman else "Switched off.")
        return
    try:
        _timed(job, "fd_raman", lambda: run_fd_raman(mgr, job, sd, scratch, prefix, np_))
    except Exception as e:
        if job.cancelled:
            raise
        job.step("fd_raman", status="failed", error=str(e))
        job.log(f"Finite-difference Raman stopped: {e}")


def run_fd_raman(mgr: Manager, job: Job, sd: Path, scratch: Path, prefix: str, np_: int):
    """Raman activities from eps_inf at +-h along every optical Gamma mode (see fdraman.py).
    Two pw.x SCF + ph.x (epsil only) runs per mode; results go to spectra/fdraman.json."""
    import numpy as _np
    from . import fdraman as fd
    fdd = sd / "fd"
    fdd.mkdir(exist_ok=True)
    out_dir = str(scratch / "fd") + "/"
    scf_in = (sd / "scf.in").read_text()
    frame = fd.qe_frame((sd / "scf.out").read_text(errors="replace"))
    masses = fd.parse_dyn_header(sd / f"{prefix}.dynG")["masses"]
    modes = [m for m in fd.parse_modes(sd / f"{prefix}.modes") if m["freq_cm1"] > 10]
    vol = abs(_np.linalg.det(frame["cell"])) * fd.BOHR_A ** 3
    res_file = fdd.parent / "fdraman.json"
    done = json.loads(res_file.read_text()) if res_file.exists() else {}
    job.log(f"Finite-difference Raman: {len(modes)} optical modes, 2 displacements each "
            f"(largest atom shift {fd.MAX_DISP_A} A), pw.x + ph.x epsil per displacement.")
    for i, m in enumerate(modes):
        key = str(m["mode"])
        if key in done:
            continue
        h, unit = fd.step_for(m["disp"], masses)
        eps = {}
        for sgn in (1, -1):
            tag = f"m{m['mode']}{'p' if sgn > 0 else 'm'}"
            t = fd.displaced_input(scf_in, frame, sgn * h * unit / fd.BOHR_A)
            t = qein.set_param(t, "control", "outdir", out_dir)
            t = qein.set_param(t, "control", "pseudo_dir", "../../pseudos/")
            (fdd / f"{tag}.scf.in").write_text(t)
            rc = mgr.run(job, "pw.x", fdd / f"{tag}.scf.in", fdd / f"{tag}.scf.out", np_, cwd=fdd)
            if rc != 0 or "JOB DONE" not in (fdd / f"{tag}.scf.out").read_text(errors="replace"):
                raise RuntimeError(f"pw.x failed for displacement {tag} (spectra/fd/{tag}.scf.out)")
            (fdd / f"{tag}.ph.in").write_text(fd.ph_eps_input(prefix, out_dir))
            rc = mgr.run(job, "ph.x", fdd / f"{tag}.ph.in", fdd / f"{tag}.ph.out", np_, cwd=fdd)
            e = fd.parse_eps((fdd / f"{tag}.ph.out").read_text(errors="replace"))
            if e is None:
                raise RuntimeError(f"ph.x gave no dielectric tensor for {tag} (spectra/fd/{tag}.ph.out)")
            eps[sgn] = e
        r = fd.activity(eps[1], eps[-1], h, vol)
        r.update(freq_cm1=m["freq_cm1"], step_amu_A=h)
        done[key] = r
        res_file.write_text(json.dumps(done, indent=1))
        job.log(f"  mode {m['mode']} ({m['freq_cm1']:.1f} cm-1): activity {r['raman']:.3f} A^4/amu, "
                f"depol {r['depol']:.2f}  [{i + 1}/{len(modes)}]")
    shutil.rmtree(scratch / "fd", ignore_errors=True)


# --------------------------------------------------------------------------- UV-Vis
def run_uvvis(mgr: Manager, job: Job, text: str, prefix: str, opts: dict, np_: int):
    """SCF + NSCF with many empty bands (symmetry-reduced k-grid), then the dielectric function from the
    HDF5 wavefunctions (qestudio/optics.py)."""
    ud = job.dir / "uvvis"
    ud.mkdir(exist_ok=True)
    types = sorted({cif.pseudo_kind(p) for p in (job.dir / "pseudos").iterdir() if p.is_file()})
    if any(t not in ("NC", "SL") for t in types):
        msg = ("UV-Vis needs norm-conserving pseudopotentials (ultrasoft/PAW need augmentation terms in the optical "
               "matrix elements). Convert the CIF with 'LDA norm-conserving' or use NC pseudopotentials.")
        for s_ in ("uv_nscf", "optics"):
            job.step(s_, status="skipped", error=msg)
        (ud / "skipped.txt").write_text(msg)
        return
    scratch = job.scratch / "uvvis"
    scratch.mkdir(parents=True, exist_ok=True)
    outdir = str(scratch) + "/"
    atoms = qein.read_structure(text)
    parsed = qein.parse_input(text)
    noncolin = bool(qein.get(parsed, "system", "noncolin", False))
    scf_out = qeout.parse_pw((job.dir / "scf.out").read_text(errors="replace"))
    nelec = scf_out.get("nelec") or 0
    nocc = int(math.ceil(nelec if noncolin else nelec / 2))
    nbnd = int(opts.get("uv_nbnd") or (2 * nocc + 8))
    grid = [int(x) for x in (opts.get("uv_grid") or qein.kgrid_for_density(atoms, 16 if len(atoms) <= 4 else 10))]

    def uv_nscf():
        t = qein.set_param(text, "control", "calculation", "scf")
        t = qein.set_param(t, "control", "outdir", outdir)
        t = qein.set_param(t, "control", "pseudo_dir", "../pseudos/")
        t = _no_gamma_tricks(job, t, "uv_nscf")
        (ud / "scf.in").write_text(t)
        rc = mgr.run(job, "pw.x", ud / "scf.in", ud / "scf.out", np_, cwd=ud)
        _check(job, "uv_nscf", ud / "scf.out", rc)
        t = qein.set_param(t, "control", "calculation", "nscf")
        t = qein.set_param(t, "system", "nbnd", nbnd)
        t = qein.replace_card(t, "K_POINTS", "K_POINTS automatic\n  {} {} {} 0 0 0\n".format(*grid))
        (ud / "nscf.in").write_text(t)
        rc = mgr.run(job, "pw.x", ud / "nscf.in", ud / "nscf.out", np_, cwd=ud)
        _check(job, "uv_nscf", ud / "nscf.out", rc)
        job.log(f"UV-Vis NSCF: {grid[0]}x{grid[1]}x{grid[2]} k-grid, {nbnd} bands")
    _timed(job, "uv_nscf", uv_nscf)

    def opt():
        save = scratch / f"{prefix}.save"
        if not list(save.glob("wfc*.hdf5")):
            raise RuntimeError("No HDF5 wavefunctions found (QE must be built with HDF5, as the conda-forge build is).")
        meta = optics.compute(save, ud, emax_ev=float(opts.get("uv_emax") or 20), sigma_ev=float(opts.get("uv_sigma") or 0.1),
                              shift_ev=float(opts.get("uv_scissor") or 0))
        meta.update(grid=grid, pseudo_types=types)
        (ud / "optics.json").write_text(json.dumps(meta, indent=1))
        if meta.get("metal"):
            job.log(f"UV-Vis (metal): Drude plasma energy {meta['drude_plasma_ev']:.2f} eV, f-sum ratio {meta['fsum_ratio']:.2f}")
        else:
            job.log(f"UV-Vis: eps1(0) = {meta['eps_static']:.2f}, f-sum ratio {meta['fsum_ratio']:.2f}")
    _timed(job, "optics", opt)


def analyse_uvvis(d: Path) -> dict | None:
    ud = d / "uvvis"
    if (ud / "skipped.txt").exists():
        return {"skipped": (ud / "skipped.txt").read_text()}
    if not (ud / "optics.dat").exists():
        return None
    data = np.loadtxt(ud / "optics.dat")
    meta = json.loads((ud / "optics.json").read_text())
    E, e1, e2, n, k, alpha, R = data.T
    step = max(1, len(E) // 1500)                          # keep the payload small
    res = {"meta": meta, "E": E[::step].tolist(), "eps1": e1[::step].tolist(), "eps2": e2[::step].tolist(),
           "n": n[::step].tolist(), "k": k[::step].tolist(), "alpha": alpha[::step].tolist(), "R": R[::step].tolist()}
    i589 = int(np.argmin(abs(E - optics.HC_EV_NM / 589.0)))
    res["n_589"] = float(n[i589])
    res["k_589"] = float(k[i589])
    res["R_589"] = float(R[i589])
    if meta.get("metal"):
        # a metal absorbs at every energy: no onset; the screened plasma edge is where eps1 crosses zero upwards
        up = np.nonzero((e1[:-1] < 0) & (e1[1:] >= 0) & (E[:-1] > 1.0))[0]
        if len(up):
            res["plasma_edge_ev"] = float(E[up[-1] + 1])
        inter = E > 0.3          # the interband peak, not the Drude divergence at w -> 0
        res["peak_eps2_ev"] = float(E[inter][int(np.argmax(e2[inter] - optics.drude(E[inter], meta["drude_plasma_ev"],
                                                                                         meta["drude_gamma_ev"])[1]))])
        return res
    on = np.nonzero(alpha >= 1e4)[0]
    if len(on):
        res["onset_ev"] = float(E[on[0]])
        res["onset_nm"] = float(optics.HC_EV_NM / E[on[0]])
    res["peak_eps2_ev"] = float(E[int(np.argmax(e2))])
    return res


# --------------------------------------------------------------------------- NMR
def build_gipaw(job: Job, out: Path):
    """Run build_gipaw.sh (compilers, QE source, pw.x + gipaw.x into ~/gipaw/bin). Cancel stops it."""
    script = Path(__file__).resolve().parent.parent / "build_gipaw.sh"
    job.log(f"GIPAW is not installed yet: building it once ($ bash {script} > {out.name})")
    with open(out, "w") as fo:
        code = script.read_text().replace("\r\n", "\n")       # a Windows checkout may have CRLF endings
        job.proc = subprocess.Popen(["bash", "-c", code, str(script)], stdout=fo, stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL, start_new_session=True)
        rc = job.proc.wait()
    if job.cancelled:
        raise RuntimeError("Cancelled by user")
    if rc != 0 or not nmr.available():
        tail = out.read_text(errors="replace").strip().splitlines()[-3:]
        job.step("gipaw_build", status="failed", error="GIPAW build failed: " + " | ".join(tail))
        job.log("GIPAW build failed: " + " | ".join(tail))


def _gipaw_pseudos(job: Job, text: str, nd: Path) -> str:
    """Put GIPAW-ready pseudopotentials in nd/pseudos and return the NMR input that uses them. A file without
    GIPAW data (e.g. a norm-conserving one kept for ph.x Raman) is replaced, for the NMR steps only, by the
    PSlibrary PAW file of the same element and functional; ecutwfc / ecutrho are raised to its suggested values.
    Raises RuntimeError with the reason when no replacement can be found."""
    src, dst = job.dir / "pseudos", nd / "pseudos"
    dst.mkdir(exist_ok=True)
    ready = lambda f: nmr.gipaw_ready(f)[0]
    names = list(dict.fromkeys(s["pseudo"] for s in qein.species_list(qein.parse_input(text))))
    missing = [n for n in names if not (src / n).is_file()]
    if missing:
        raise RuntimeError("NMR: pseudopotential file(s) missing: " + ", ".join(missing))

    def pick(func):
        """{name: replacement Path or None (kept)} for functional func (None = each file's own), or the list
        of files that could not be replaced."""
        out, failed = {}, []
        for n in names:
            p = src / n
            if ready(p) and (func is None or pseudos.functional_of(p) == func):
                out[n] = None
                continue
            ap = pseudos.paw_alternative(p, accept=ready, func=func)
            if ap:
                out[n] = ap
            else:
                failed.append(f"{n} ({nmr.gipaw_ready(p)[1]})")
        return out, failed

    chosen, failed = pick(None)
    switched = None
    if failed:
        funcs = {pseudos.functional_of(src / n) for n in names}
        if funcs != {"pbe"}:
            chosen, failed2 = pick("pbe")
            if not failed2:
                switched = "/".join(sorted(f or "?" for f in funcs))
    if failed and not switched:
        raise RuntimeError("These pseudopotentials have no usable GIPAW data, and no GIPAW-ready PSlibrary PAW "
                           "file of the same element was found locally or in the QE library: " + "; ".join(failed) +
                           ". Upload PAW files with GIPAW data (CIF converter: 'PBE PAW, for NMR').")
    repl, notes = {}, []
    for n, ap in chosen.items():
        if ap is None:
            shutil.copy2(src / n, dst / n)
        else:
            shutil.copy2(ap, dst / ap.name)
            repl[n] = ap.name
            notes.append(f"{n} → {ap.name}")
    if not repl:
        return text
    text = replace_pseudo_names(text, repl)
    if switched and qein.get(qein.parse_input(text), "system", "input_dft") is not None:
        text = qein.remove_param(text, "system", "input_dft")
    parsed = qein.parse_input(text)
    wf0 = float(qein.get(parsed, "system", "ecutwfc"))
    rho0 = float(qein.get(parsed, "system", "ecutrho", 4 * wf0))
    sug = [pseudos.suggested_cutoffs(dst / a) for a in set(repl.values())]
    wf = max([wf0] + [w for w, _ in sug if w])
    rho = max([rho0, 4 * wf] + [r for _, r in sug if r])
    text = qein.set_param(text, "system", "ecutwfc", wf)
    text = qein.set_param(text, "system", "ecutrho", rho)
    if qein.get(parsed, "system", "nbnd") is not None:
        text = qein.remove_param(text, "system", "nbnd")    # the PAW file may have more valence electrons
    job.log("NMR: GIPAW needs PAW reconstruction data, so the NMR steps (only) use "
            + "; ".join(notes) + ". " +
            (f"Cutoffs raised to the PSlibrary suggested minimum: ecutwfc {wf0:g} → {wf:g}, ecutrho {rho0:g} → "
             f"{rho:g} Ry. " if (wf, rho) != (wf0, rho0) else
             f"The input's cutoffs ({wf0:g} / {rho0:g} Ry) already meet its suggested minimum. ") +
            "All other steps keep the input's pseudopotentials.")
    if switched:
        job.log(f"NMR: no GIPAW-ready PAW files exist for the input's functional ({switched.upper()}), so the "
                "NMR SCF and shieldings use PBE on the structure from the earlier steps. Compare the shieldings "
                "with PBE references.")
    return text


def run_nmr(mgr: Manager, job: Job, text: str, prefix: str, np_: int):
    """SCF and gipaw.x (job = 'nmr') with the self-built QE-GIPAW, in runs/<id>/nmr/."""
    nd = job.dir / "nmr"
    nd.mkdir(exist_ok=True)

    has_build_step = any(s.get("name") == "gipaw_build" for s in job.load().get("steps", []))

    def skip(msg):
        done = {s["name"] for s in job.load().get("steps", []) if s.get("status") in ("done", "failed")}
        for s_ in ("gipaw_build", "nmr_scf", "nmr"):
            if s_ not in done:
                job.step(s_, status="skipped", error=msg)
        (nd / "skipped.txt").write_text(msg)

    # cheap checks first, so a 30-60 minute build is never started for a run that cannot use it
    occ = str(qein.get(qein.parse_input(text), "system", "occupations", "fixed")).lower()
    if occ != "fixed":
        return skip("NMR shielding (GIPAW job 'nmr') needs an insulator with occupations = 'fixed'.")
    try:
        text = _gipaw_pseudos(job, text, nd)
    except RuntimeError as e:
        return skip(str(e))
    if not nmr.available():
        if config.PUBLIC or not has_build_step:
            return skip("GIPAW is not installed on this computer. Run build_gipaw.sh once in Ubuntu "
                        "(README, installation step 5; about 30-60 minutes, no admin rights needed), then rerun.")
        _timed(job, "gipaw_build", lambda: build_gipaw(job, nd / "gipaw_build.out"))
        if not nmr.available():
            return skip("The automatic GIPAW build did not finish; see nmr/gipaw_build.out and ~/gipaw/*.log.")
    elif has_build_step:
        job.step("gipaw_build", status="done", seconds=0)   # built meanwhile (e.g. by an earlier job)
    scratch = job.scratch / "nmr"
    scratch.mkdir(parents=True, exist_ok=True)
    outdir = str(scratch) + "/"

    def nmr_scf():
        t = qein.set_param(text, "control", "calculation", "scf")
        t = qein.set_param(t, "control", "outdir", outdir)
        t = qein.set_param(t, "control", "pseudo_dir", "./pseudos/")
        t = qein.set_param(t, "electrons", "conv_thr", 1e-10)
        t = _no_gamma_tricks(job, t, "nmr_scf")
        (nd / "scf.in").write_text(t)
        rc = mgr.run(job, "pw.x", nd / "scf.in", nd / "scf.out", np_, cwd=nd, gipaw=True)
        _check(job, "nmr_scf", nd / "scf.out", rc)
    _timed(job, "nmr_scf", nmr_scf)

    def gip():
        (nd / "gipaw.in").write_text(nmr.gipaw_input(prefix, outdir))
        rc = mgr.run(job, "gipaw.x", nd / "gipaw.in", nd / "gipaw.out", np_, cwd=nd, gipaw=True)
        out = (nd / "gipaw.out").read_text(errors="replace") if (nd / "gipaw.out").exists() else ""
        if "JOB DONE" not in out and "S matrix not positive definite" in out:
            # Davidson's subspace rotation at k+q breaks down for some PAW sets with semicore states
            # (NaF with Na.pbe-spn-kjpaw); conjugate gradients works, several times slower
            job.log("gipaw.x: 'S matrix not positive definite' with Davidson; retrying with diagonalization = 'cg'")
            (nd / "gipaw_david.out").write_text(out)
            (nd / "gipaw.in").write_text(nmr.gipaw_input(prefix, outdir, diagonalization="cg"))
            rc = mgr.run(job, "gipaw.x", nd / "gipaw.in", nd / "gipaw.out", np_, cwd=nd, gipaw=True)
        _check(job, "nmr", nd / "gipaw.out", rc)
    _timed(job, "nmr", gip)


# --------------------------------------------------------------------------- convergence
def convergence(mgr: Manager, job: Job, text: str, kind: str, opts: dict, np_: int):
    parsed = qein.parse_input(text)
    ecut0 = float(qein.get(parsed, "system", "ecutwfc"))
    rho0 = qein.get(parsed, "system", "ecutrho")
    ratio = float(rho0) / ecut0 if rho0 else 4.0
    kinfo = qein.kpoints_info(parsed)
    atoms = qein.read_structure(text)
    grids: dict = {}
    if kind == "ecut":
        vals = [float(v) for v in re.split(r"[,\s]+", str(opts.get("ecut_list") or "")) if v] or \
            [round(ecut0 * f) for f in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0)]
    else:
        if not kinfo.get("grid"):
            job.step("conv_k", status="skipped", error="K_POINTS is not 'automatic'")
            return
        user = [int(v) for v in re.split(r"[,\s]+", str(opts.get("k_list") or "")) if v]
        if user:      # "k (largest)" values: grids of that density along the longest reciprocal vector
            for v in user:
                grids[v] = qein.kgrid_for_density(atoms, v)
        else:         # scale the input's own grid, so the 1x point is exactly the grid being used
            g0 = [int(x) for x in kinfo["grid"]]
            for f in (0.25, 0.5, 0.75, 1.0, 1.25, 1.5):
                g = [1 if x == 1 else max(1, int(round(x * f))) for x in g0]   # 1 stays 1 (slab / vacuum direction)
                if max(g) not in grids:               # skip duplicates from rounding small grids
                    grids[max(g)] = g
        vals = sorted(grids)
    root = job.dir / f"conv_{kind}"
    root.mkdir(exist_ok=True)
    rows = []
    for v in vals:
        if job.cancelled:
            raise RuntimeError("Cancelled by user")
        sub = root / (f"ecut_{v:g}" if kind == "ecut" else f"k_{v}")
        sub.mkdir(exist_ok=True)
        t = qein.set_param(text, "control", "calculation", "scf")
        sub_scratch = job.scratch / f"conv_{kind}" / sub.name
        sub_scratch.mkdir(parents=True, exist_ok=True)  # pw.x only creates the last directory level
        t = qein.set_param(t, "control", "outdir", str(sub_scratch) + "/")
        t = qein.set_param(t, "control", "pseudo_dir", "../../pseudos/")
        t = qein.set_param(t, "control", "tstress", True)
        t = qein.set_param(t, "control", "tprnfor", True)
        t = qein.set_param(t, "control", "disk_io", "nowf")
        if kind == "ecut":
            t = qein.set_param(t, "system", "ecutwfc", float(v))
            t = qein.set_param(t, "system", "ecutrho", float(v) * ratio)
            label = f"ecutwfc = {v:g} Ry"
        else:
            grid = grids[v]
            sh = kinfo.get("shift", [0, 0, 0])
            t = qein.replace_card(t, "K_POINTS", "K_POINTS automatic\n  {} {} {} {} {} {}\n".format(*grid, *sh))
            label = "k = {}x{}x{}".format(*grid)
        (sub / "scf.in").write_text(t)
        job.log(f"convergence {kind}: {label}")
        rc = mgr.run(job, "pw.x", sub / "scf.in", sub / "scf.out", np_, cwd=sub)
        out = (sub / "scf.out").read_text(errors="replace")
        r = qeout.parse_pw(out)
        shutil.rmtree(sub_scratch, ignore_errors=True)
        rows.append({"value": v, "label": label, "energy_ry": r.get("energy_ry"), "pressure_kbar": r.get("pressure_kbar"),
                     "total_force": r.get("total_force"), "wall_s": r.get("wall_s"), "nks": r.get("nks"),
                     "ok": r.get("job_done") and not r.get("not_converged"),
                     "grid": grid if kind == "k" else None})
    (root / "results.json").write_text(json.dumps(rows, indent=1))
    bad = [r["label"] for r in rows if not r["ok"]]
    if bad:
        first = next((s for s in sorted(root.glob("*/scf.out")) if "JOB DONE" not in s.read_text(errors="replace")), None)
        err = "; ".join(qeout.errors_of(first.read_text(errors="replace"))) if first else ""
        job.step(f"conv_{kind}", status="failed",
                 error=f"{len(bad)}/{len(rows)} runs failed ({', '.join(bad)}). {err}".strip())


def convergence_summary(rows: list[dict], nat: int, thr_mev: float = 1.0) -> dict:
    good = [r for r in rows if r.get("energy_ry") is not None]
    if len(good) < 2:
        return {"rows": rows}
    ref = good[-1]["energy_ry"]
    for r in good:
        r["delta_mev_atom"] = (r["energy_ry"] - ref) * qeout.RY_EV * 1000 / max(nat, 1)
        if r.get("pressure_kbar") is not None and good[-1].get("pressure_kbar") is not None:
            r["delta_p_kbar"] = r["pressure_kbar"] - good[-1]["pressure_kbar"]
    rec = None
    for i, r in enumerate(good[:-1]):
        if all(abs(x["delta_mev_atom"]) < thr_mev for x in good[i:]):
            rec = r
            break
    return {"rows": rows, "threshold_mev_atom": thr_mev, "recommended": rec["value"] if rec else None,
            "recommended_label": rec["label"] if rec else None}


# --------------------------------------------------------------------------- analysis
def _site_moments(scf: dict, structure: dict | None) -> list[dict] | None:
    """Per-atom moments with the species label from the input (Ni1, Ni2, ...)."""
    sm = scf.get("site_moments")
    if not sm:
        return None
    labels = (structure or {}).get("labels") or []
    return [{**s, "label": labels[s["atom"] - 1] if s["atom"] - 1 < len(labels) else str(s["atom"])} for s in sm]


def _magnetic_order(scf: dict) -> str | None:
    tot, ab = scf.get("total_mag"), scf.get("abs_mag")
    if tot is None or ab is None:
        return None
    if ab < 0.1:
        return "non-magnetic"
    sm = [s["magn"] for s in scf.get("site_moments") or [] if abs(s["magn"]) > 0.1]
    if abs(tot) < 0.05 and any(m > 0 for m in sm) and any(m < 0 for m in sm):
        return "antiferromagnetic"
    if any(m > 0 for m in sm) and any(m < 0 for m in sm):
        return "ferrimagnetic"
    return "ferromagnetic"


def _hubbard_of(parsed: dict) -> list[str] | None:
    """['U Ni1-3d 6.2', ...] from the HUBBARD card (QE >= 7.1), or Hubbard_U(i) of the old syntax."""
    card = parsed["cards"].get("HUBBARD")
    if card:
        return [" ".join(ln.split()[:3]) + " eV" for ln in card["lines"] if ln.split()]
    s = parsed["namelists"].get("system", {})
    old = {k: v for k, v in s.items() if k.lower().startswith("hubbard_u(") and float(v or 0) > 0}
    if old:
        names = [sp["label"] if "label" in sp else sp.get("name", "?") for sp in qein.species_list(parsed)]
        out = []
        for k, v in old.items():
            i = int(re.search(r"\((\d+)\)", k).group(1))
            out.append(f"U {names[i - 1] if i <= len(names) else i} {float(v):g} eV")
        return out
    return None


def analyse_job(job: Job) -> dict:
    d = job.dir
    res: dict = {"id": job.id}
    st = job.load()
    scf_text = (d / "scf.in").read_text()
    parsed = qein.parse_input(scf_text)
    occ = str(qein.get(parsed, "system", "occupations", "fixed")).lower()
    noncolin = bool(qein.get(parsed, "system", "noncolin", False))
    try:
        atoms = qein.read_structure(scf_text)
        res["structure"] = {"formula": atoms.get_chemical_formula(mode="hill"), "natoms": len(atoms),
                            "symbols": atoms.get_chemical_symbols(), "positions": atoms.get_positions().tolist(),
                            "labels": list(atoms.info.get("labels") or []),
                            "cell": atoms.cell.array.tolist(), "abc": list(atoms.cell.cellpar()),
                            "volume_A3": atoms.get_volume()}
    except Exception as e:
        res["structure_error"] = str(e)
    scf = qeout.parse_pw((d / "scf.out").read_text(errors="replace")) if (d / "scf.out").exists() else {}
    res["scf"] = _slim(scf)
    nat = scf.get("nat") or res.get("structure", {}).get("natoms") or 1
    fixed = occ != "smearing"
    summary = {
        "qe_version": scf.get("version"), "calculation": scf.get("calculation"),
        "energy_ry": scf.get("energy_ry"),
        "energy_ev": scf["energy_ry"] * qeout.RY_EV if scf.get("energy_ry") is not None else None,
        "energy_ev_atom": scf["energy_ry"] * qeout.RY_EV / nat if scf.get("energy_ry") is not None else None,
        "fermi_ev": scf.get("fermi_ev"), "homo_ev": scf.get("homo_ev"), "lumo_ev": scf.get("lumo_ev"),
        "scf_iterations": scf.get("scf_iterations"), "wall_s": scf.get("wall_s"),
        "total_force": scf.get("total_force"), "pressure_kbar": scf.get("pressure_kbar"),
        "total_mag": scf.get("total_mag"), "abs_mag": scf.get("abs_mag"), "nelec": scf.get("nelec"),
        "site_moments": _site_moments(scf, res.get("structure")),
        "magnetic_order": _magnetic_order(scf),
        "nks": scf.get("nks"), "ecutwfc": scf.get("ecutwfc"), "ecutrho": scf.get("ecutrho"),
        "xc": scf.get("xc"), "mpi_procs": scf.get("mpi_procs"), "occupations": occ,
        "hubbard": _hubbard_of(parsed),
    }
    # gap from the SCF grid
    sb = qeout.bands_from_pw(scf)
    ref_scf = scf.get("fermi_ev")
    if sb:
        summary["gap_scf_grid"] = _jsonable(qeout.band_edges(sb["eig"], sb["kpts"], scf.get("nelec"), ref_scf, fixed, noncolin))

    # band structure
    if (d / "bands.out").exists():
        bo = qeout.parse_pw((d / "bands.out").read_text(errors="replace"))
        bd = qeout.bands_from_pw(bo)
        if bd:
            kp = json.loads((d / "kpath.json").read_text()) if (d / "kpath.json").exists() else None
            jumps = kp["jumps"] if kp else []
            x = qeout.kpath_distance(bd["kpts"], jumps)
            edges = qeout.band_edges(bd["eig"], bd["kpts"], scf.get("nelec"), ref_scf, fixed, noncolin)
            ticks = []
            if kp:
                for lbl, i in zip(kp["labels"], kp["indices"]):
                    if i < len(x):
                        name = qein.pretty_label(lbl)
                        if ticks and abs(ticks[-1]["x"] - x[i]) < 1e-9:
                            ticks[-1]["label"] += "|" + name
                        else:
                            ticks.append({"x": float(x[i]), "label": name})
            else:
                ticks = [{"x": float(x[i]), "label": ""} for i in qeout.detect_kinks(bd["kpts"])]
            # describe where VBM/CBM are
            if edges.get("metal") is False:
                for which in ("vbm", "cbm"):
                    i = edges[f"{which}_index"]
                    edges[f"{which}_x"] = float(x[i])
                    edges[f"{which}_where"] = _where(x[i], ticks)
            res["bands"] = {"x": x.tolist(), "kpts": bd["kpts"].tolist(),
                            "eig": [e.T.tolist() for e in bd["eig"]],  # per spin: [band][k]
                            "ticks": ticks, "edges": _jsonable(edges), "nbnd": bd["eig"][0].shape[1]}
            summary["gap_bands"] = _jsonable(edges)
    # nscf (dense grid) gap
    if (d / "nscf.out").exists():
        no = qeout.parse_pw((d / "nscf.out").read_text(errors="replace"))
        nb = qeout.bands_from_pw(no)
        if nb:
            summary["gap_nscf"] = _jsonable(qeout.band_edges(nb["eig"], nb["kpts"], scf.get("nelec"),
                                                             no.get("fermi_ev", ref_scf), fixed, noncolin))
            summary["fermi_nscf_ev"] = no.get("fermi_ev")
            summary["homo_nscf_ev"] = no.get("homo_ev")
            summary["lumo_nscf_ev"] = no.get("lumo_ev")
    # best overall gap: smallest over all k-sets
    # only sources that could decide metal/insulator (e.g. the SCF grid has no conduction band when nbnd = nocc)
    gaps = [summary.get(k) for k in ("gap_bands", "gap_nscf", "gap_scf_grid")
            if summary.get(k) and summary[k].get("metal") is not None]
    if gaps:
        if any(g.get("metal") for g in gaps):
            summary["is_metal"] = True
            summary["gap_ev"] = 0.0
        else:
            vbm = max(g["vbm_ev"] for g in gaps if g.get("vbm_ev") is not None)
            cbm = min(g["cbm_ev"] for g in gaps if g.get("cbm_ev") is not None)
            summary["is_metal"] = False
            summary["gap_ev"] = cbm - vbm
            summary["vbm_ev"], summary["cbm_ev"] = vbm, cbm
            if summary.get("gap_bands"):
                summary["gap_type"] = summary["gap_bands"].get("gap_type")
                summary["direct_gap_ev"] = summary["gap_bands"].get("direct_gap_ev")
    # energy reference for plots: VBM for insulators, E_F for metals
    if summary.get("is_metal"):
        ref = summary.get("fermi_nscf_ev") or ref_scf or (summary.get("gap_bands") or {}).get("reference_ev")
    else:
        ref = summary.get("vbm_ev") if summary.get("vbm_ev") is not None else (scf.get("homo_ev") or ref_scf)
    summary["energy_reference_ev"] = ref
    # a molecule has levels, not bands: HOMO/LUMO instead of VBM/CBM
    summary["molecule"] = is_molecule(scf_text)
    summary["energy_reference_label"] = ("E_F" if summary.get("is_metal")
                                         else "HOMO" if summary["molecule"] else "VBM")

    # DOS
    prefix = st.get("prefix", "pwscf")
    if (d / f"{prefix}.dos").exists():
        try:
            res["dos"] = qeout.parse_dos_file(d / f"{prefix}.dos")
        except Exception as e:
            res["dos_error"] = str(e)
    if list(d.glob(f"{prefix}.pdos_atm#*")):
        try:
            res["pdos"] = qeout.parse_pdos(d, prefix)
        except Exception as e:
            res["pdos_error"] = str(e)
    if (d / "projwfc.out").exists():
        res["projwfc"] = qeout.parse_projwfc_out((d / "projwfc.out").read_text(errors="replace"))
    # bands.x gnu file
    gnu = d / f"{prefix}_bands.dat.gnu"
    if gnu.exists():
        try:
            data = np.loadtxt(gnu)
            res["bandsx_gnu"] = {"file": gnu.name, "rows": int(data.shape[0])}
        except Exception:
            pass
    # convergence
    for kind in ("ecut", "k"):
        f = d / f"conv_{kind}" / "results.json"
        if f.exists():
            res[f"conv_{kind}"] = convergence_summary(json.loads(f.read_text()), nat,
                                                      float(st["options"].get("conv_thr_mev") or 1.0))
    # phonons
    try:
        ph = analyse_phonons(d, prefix, res.get("structure", {}).get("symbols", []))
        if ph:
            res["phonons"] = ph
            ph["natoms"] = nat
    except Exception as e:
        res["phonons_error"] = str(e)
    try:
        q = analyse_qha(d)
        if q:
            res["qha"] = q
    except Exception as e:
        res["qha_error"] = str(e)
    # NMR
    nd = d / "nmr"
    if (nd / "skipped.txt").exists():
        res["nmr"] = {"skipped": (nd / "skipped.txt").read_text()}
    elif (nd / "gipaw.out").exists():
        try:
            res["nmr"] = nmr.parse_gipaw((nd / "gipaw.out").read_text(errors="replace"))
        except Exception as e:
            res["nmr_error"] = str(e)
    # UV-Vis
    try:
        uv = analyse_uvvis(d)
        if uv is not None:
            res["uvvis"] = uv
    except Exception as e:
        res["uvvis_error"] = str(e)
    # IR / Raman
    try:
        sp = spectra.analyse(d, prefix)
        if sp is not None:
            ra = d / "spectra" / "raman_allowed.json"
            if ra.exists():
                sp.update(json.loads(ra.read_text()))
            res["spectra"] = sp
        elif (d / "spectra" / "skipped.txt").exists():
            res["spectra"] = {"skipped": (d / "spectra" / "skipped.txt").read_text()}
    except Exception as e:
        res["spectra_error"] = str(e)
    # checks
    checks = []
    for out in (sorted(d.glob("*.out")) + sorted(d.glob("conv_*/*/scf.out")) + sorted(d.glob("phonon/*.out"))
                + sorted(d.glob("spectra/*.out")) + sorted(d.glob("uvvis/*.out")) + sorted(d.glob("nmr/*.out"))
                + sorted(d.glob("hubbard/*.out")) + sorted(d.glob("qha/v*/*.out"))):
        if out.name == "wyckoff.out":      # deliberately stopped after one iteration (structure expansion only)
            continue
        txt = out.read_text(errors="replace")
        rel = str(out.relative_to(d))
        if "JOB DONE" not in txt:
            checks.append({"level": "error", "msg": f"{rel} does not end with JOB DONE."})
        if "convergence NOT achieved" in txt:
            checks.append({"level": "error", "msg": f"{rel}: convergence NOT achieved."})
    if summary.get("total_force") and summary["total_force"] > 1e-3 and scf.get("calculation") == "scf":
        checks.append({"level": "warn", "msg": f"Total force {summary['total_force']:.4f} Ry/bohr: the structure is not relaxed."})
    if summary.get("pressure_kbar") is not None and abs(summary["pressure_kbar"]) > 10:
        checks.append({"level": "info", "msg": f"Pressure {summary['pressure_kbar']:.1f} kbar: the lattice constant is not at equilibrium for this functional/cutoff."})
    if st.get("pseudo_note"):
        checks.append({"level": "warn", "msg": st["pseudo_note"]})
    q = res.get("qha")
    if q and q.get("partial"):
        checks.append({"level": "warn", "msg": f"Quasi-harmonic run incomplete ({q['partial']}): no thermal expansion."})
    elif q:
        checks.append({"level": "info", "msg": (
            f"Quasi-harmonic: linear thermal expansion at 300 K {q['alpha_lin_300'] * 1e6:.2f} ×10⁻⁶ /K, "
            f"V(300 K) {q['V_300_A3']:.3f} Å³ vs static {q['V0_static_A3']:.3f} Å³ per cell, "
            f"B(300 K) {q['B_300_GPa']:.1f} GPa (static {q['B0_static_GPa']:.1f}). Isotropic scaling of the cell.")})
    if (d / "hubbard" / "hubbard.json").exists():
        hj = json.loads((d / "hubbard" / "hubbard.json").read_text())
        res["hubbard_hp"] = hj
        checks.append({"level": "info", "msg": "Hubbard U computed with hp.x (linear response, q-grid "
                       + "×".join(map(str, hj["qgrid"])) + "): " + ", ".join(
                           f"{v['manifold']} {v['U_hp_eV']:.2f} eV (input {v['U_input_eV']:g})" for v in hj["values"]
                           if v.get("U_hp_eV") is not None) + ". All results use these values."
                       + ("" if hj.get("converged") is None else
                          f" Self-consistent U: converged to {hj['tol_eV']:g} eV in {len(hj['cycles'])} cycles."
                          if hj["converged"] else
                          f" Self-consistent U not converged to {hj['tol_eV']:g} eV after {hj['max_cycles']} cycles.")})
    if (d / "relax.json").exists():
        rx = json.loads((d / "relax.json").read_text())
        res["relax"] = rx
        ab, aa = rx.get("abc_before") or [], rx.get("abc_after") or []
        dv = (rx["volume_after_A3"] / rx["volume_before_A3"] - 1) * 100 if rx.get("volume_before_A3") else 0
        lens = ", ".join(f"{b:.4f} → {a:.4f}" for b, a in zip(ab, aa)) if rx["mode"] == "vc-relax" else ""
        fp = (f"force {rx['force_first']:.4f} → {rx['force']:.5f} Ry/bohr" if rx.get("force") is not None
              and rx.get("force_first") is not None else "")
        pp = (f", pressure {rx['pressure_kbar_first']:.1f} → {rx['pressure_kbar']:.1f} kbar"
              if rx["mode"] == "vc-relax" and rx.get("pressure_kbar") is not None else "")
        msg = (f"Structure relaxed first ({rx['mode']}, {rx['bfgs_steps']} SCF cycles): "
               + (f"a, b, c (Å) {lens}; volume {dv:+.1f}%; " if lens else "") + fp + pp
               + ". All results below are for the relaxed structure (scf.in).")
        checks.append({"level": "info" if rx.get("converged") else "warn",
                       "msg": msg if rx.get("converged") else msg + " The relaxation did NOT converge: the last structure was used."})
        sg_in, sg_rx, sg_f = rx.get("spacegroup_input"), rx.get("spacegroup_relaxed"), rx.get("spacegroup_final")
        if sg_in and sg_f:
            if sg_f != sg_in:
                checks.append({"level": "warn", "msg": (
                    f"Space group changed during the relaxation: {sg_in} → {sg_f}"
                    + (f" (BFGS gave {sg_rx})" if sg_rx and sg_rx != sg_f else "")
                    + ". The atoms moved more than 0.001 Å away from the input symmetry: a real distortion, or a "
                      "structure that started away from a minimum. Check the relaxed structure before trusting it.")})
            elif rx.get("symmetrized") and sg_rx != sg_f:
                checks.append({"level": "info", "msg": (
                    f"Symmetry restored after the relaxation: BFGS noise had lowered it to {sg_rx}; the structure was "
                    f"symmetrized back to {sg_f} (atoms moved by at most {rx.get('max_shift_A', 0):.1e} Å).")})
            else:
                checks.append({"level": "info", "msg": f"Space group kept during the relaxation: {sg_f}."})
    if res.get("projwfc", {}).get("spilling") and res["projwfc"]["spilling"] > 0.05:
        checks.append({"level": "info", "msg": f"PDOS spilling parameter {res['projwfc']['spilling']:.3f}: projections are approximate."})
    # metals: a Fermi level that moves on the denser NSCF grid means the SCF k-grid is not converged
    ef_scf, ef_nscf = summary.get("fermi_ev"), summary.get("fermi_nscf_ev")
    if summary.get("is_metal") and ef_scf is not None and ef_nscf is not None and abs(ef_nscf - ef_scf) > 0.05:
        checks.append({"level": "warn", "msg": (
            f"Fermi energy changes from {ef_scf:.3f} eV (SCF grid) to {ef_nscf:.3f} eV on the denser NSCF grid "
            f"({(ef_nscf - ef_scf) * 1000:+.0f} meV): the SCF k-point grid is not converged for this metal. "
            "Plots use the NSCF value. Use a denser k-grid and/or a larger degauss, and run the k-point convergence test.")})
    for kind, name in (("ecut", "cutoff"), ("k", "k-point")):
        conv = res.get(f"conv_{kind}")
        if conv and len([r for r in conv.get("rows", []) if r.get("energy_ry") is not None]) >= 2 and conv.get("recommended") is None:
            checks.append({"level": "warn", "msg": (
                f"The {name} convergence test did not converge to {conv.get('threshold_mev_atom', 1)} meV/atom within the "
                "tested values. Test larger values before trusting total energies.")})
    ph = res.get("phonons")
    if ph:
        if not ph["stable"]:
            checks.append({"level": "warn", "msg": (
                f"Imaginary phonon frequencies (down to {ph['min_cm1']:.0f} cm⁻¹): the structure is dynamically unstable, "
                "not relaxed, or the q-grid / cutoff / conv_thr are not converged. Thermodynamics ignore these modes.")})
        if ph.get("asr_violation_cm1") and ph["asr_violation_cm1"] > 30:
            checks.append({"level": "info", "msg": (
                f"Acoustic modes at Γ were {ph['asr_violation_cm1']:.0f} cm⁻¹ before the acoustic sum rule was applied: "
                "consider a higher ecutwfc or a denser k-grid for more accurate phonons.")})
        if summary.get("total_force") and summary["total_force"] > 1e-3:
            checks.append({"level": "warn", "msg": "Forces are not zero: phonons should be calculated for a relaxed structure."})
    sp = res.get("spectra") or {}
    if sp.get("born_sum") is not None and abs(sp["born_sum"]) > 0.1:
        checks.append({"level": "info", "msg": (
            f"Born effective charges sum to {sp['born_sum']:.3f} instead of 0 (acoustic sum rule); the IR intensities apply "
            "the sum rule, but a higher ecutwfc or denser k-grid would make the raw charges more accurate.")})
    if sp.get("raman_method"):
        checks.append({"level": "info", "msg": f"Raman activities from {sp['raman_method']}: ph.x has no Raman tensors "
                                               "for this functional/pseudopotentials, so ε∞ was differentiated along each mode."})
    elif sp.get("reason"):
        extra = f" Finite-difference Raman covered {sp['raman_partial']} only." if sp.get("raman_partial") else ""
        checks.append({"level": "info", "msg": f"Raman not calculated: {sp['reason']} IR was calculated.{extra}"})
    if sp.get("skipped"):
        checks.append({"level": "info", "msg": sp["skipped"]})
    nm = res.get("nmr") or {}
    if nm.get("skipped"):
        checks.append({"level": "info", "msg": nm["skipped"]})
    uv = res.get("uvvis") or {}
    if uv.get("skipped"):
        checks.append({"level": "info", "msg": uv["skipped"]})
    elif uv.get("meta") and uv["meta"].get("fsum_ratio") is not None and uv["meta"]["fsum_ratio"] < 0.8:
        checks.append({"level": "warn", "msg": (
            f"UV-Vis f-sum rule only {uv['meta']['fsum_ratio']*100:.0f}% fulfilled: too few empty bands for energies up to "
            f"{uv['meta']['emax_ev']:.0f} eV. The low-energy part is still fine.")})
    res["checks"] = checks
    res["summary"] = _jsonable(summary)
    tmp = d / "results.json.tmp"
    tmp.write_text(json.dumps(_jsonable(res)))
    tmp.replace(d / "results.json")  # atomic: the UI may be polling
    _write_summary_csv(d, summary)
    return res


def _where(x: float, ticks: list[dict]) -> str:
    for a, b in zip(ticks, ticks[1:]):
        if a["x"] - 1e-9 <= x <= b["x"] + 1e-9:
            if abs(x - a["x"]) < 1e-6:
                return f"at {a['label']}"
            if abs(x - b["x"]) < 1e-6:
                return f"at {b['label']}"
            frac = (x - a["x"]) / (b["x"] - a["x"]) if b["x"] > a["x"] else 0
            return f"{frac*100:.0f}% of the way {a['label']}→{b['label']}"
    return ""


def _jsonable(o):
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def _write_summary_csv(d: Path, summary: dict):
    import csv
    flat = {}
    for k, v in summary.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                if not isinstance(vv, (list, dict)):
                    flat[f"{k}.{kk}"] = vv
        else:
            flat[k] = v
    with open(d / "summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "value"])
        for k, v in flat.items():
            w.writerow([k, v])


# --------------------------------------------------------------------------- listing
def list_jobs() -> list[dict]:
    out = []
    if not RUNS.exists():
        return out
    for d in sorted(RUNS.iterdir(), reverse=True):
        st = Job(d.name).load()
        if not st:
            continue
        item = {k: st.get(k) for k in ("id", "prefix", "input_name", "status", "created", "finished", "current_step")}
        r = d / "results.json"
        if r.exists():
            try:
                full = json.loads(r.read_text())
                s = full.get("summary", {})
                item.update(energy_ry=s.get("energy_ry"), gap_ev=s.get("gap_ev"), is_metal=s.get("is_metal"))
                if (full.get("nmr") or {}).get("mean_sigma"):
                    item["nmr_sigma"] = full["nmr"]["mean_sigma"]
            except json.JSONDecodeError:
                pass
        out.append(item)
    return out
