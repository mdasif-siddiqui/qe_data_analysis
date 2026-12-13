#!/usr/bin/env python
"""Run a QE Studio pipeline without the web server: on a cluster node, in a batch job.

  python batch.py run INPUT.in [options]      start a new run in runs/<id>/
  python batch.py resume RUN_ID               continue a run that was stopped (e.g. by the wall-time limit)
  python batch.py status RUN_ID               show the steps of a run

The run folder has the same layout as one made by the web app: copy runs/<id>/ to the runs folder of QE Studio
on your own computer and open it in the Runs tab (results, plots, downloads).

Settings (environment variables, see qestudio/config.py):
  QE_BIN             folder with pw.x, ph.x, ... (default: the conda env, else PATH, e.g. after 'module load')
  QE_STUDIO_NP       number of MPI processes (default: SLURM_NTASKS, PBS_NP or LSB_DJOB_NUMPROC, else all cores)
  QE_STUDIO_MPI      launcher, e.g. "srun" or "mpirun -np {np}" (default: mpirun -np N, found automatically)
  QE_STUDIO_SCRATCH  folder for QE's large scratch files (default ~/.cache/qe_studio); use the cluster's
                     scratch file system, and the same path for 'resume' (ph.x restarts from it)
  QE_STUDIO_NPOOL    k-point pools (default automatic; a molecule at Gamma has one k-point, so none)
"""
from __future__ import annotations

import argparse
import json
import os
import signal
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from qestudio import jobs, qein  # noqa: E402


def _options(a) -> dict:
    o = json.loads(a.options) if a.options else {}
    if a.relax:
        o["relax"] = a.relax
    if a.ir_raman:
        o["spectra"] = True
    if a.no_fd_raman:
        o["fd_raman"] = False
    if a.no_bands:
        o["bands"] = False
    if a.no_dos:
        o["dos"] = False
    for k in ("phonons", "nmr", "uvvis"):
        if getattr(a, k):
            o[k] = True
    if a.keep_scratch:
        o["keep_scratch"] = True
    return o


def _print_steps(job: jobs.Job):
    st = job.load()
    print(f"{job.id}: {st.get('status')}")
    for s in st.get("steps", []):
        t = f"{s['seconds']:.0f} s" if s.get("seconds") is not None else ""
        note = f"  ({s['error'][:150]})" if s.get("error") else ""
        print(f"  {s['status']:8s} {s['label']:60s} {t}{note}")


def _run(job: jobs.Job, mgr: jobs.Manager) -> int:
    def stop(signum, _frame):
        # SLURM sends SIGTERM (or the signal from --signal) before the wall-time kill: stop QE cleanly
        if job.proc and job.proc.poll() is None:
            try:
                os.killpg(job.proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
        st = job.load()
        for s in st.get("steps", []):
            if s.get("status") == "running":
                job.step(s["name"], status="failed", error="Stopped by the batch system.")
        msg = (f"Stopped by signal {signum} (wall-time limit?). Continue with: python batch.py resume {job.id}")
        job.log(msg)
        job.update(status="failed", error=msg, finished=time.time())
        print(msg, flush=True)
        sys.exit(3)
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGUSR1, signal.SIGHUP):
        signal.signal(sig, stop)

    try:
        jobs.run_pipeline(mgr, job)
    except Exception as e:  # same report as the web app's worker
        job.log(f"ERROR: {e}")
        job.update(status="failed", error=str(e), finished=time.time())
    _print_steps(job)
    return 0 if job.load().get("status") == "done" else 1


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="start a new run")
    r.add_argument("input", help="pw.x input file")
    r.add_argument("--name", help="name shown in QE Studio (default: the file name)")
    r.add_argument("--relax", choices=["relax", "vc-relax"], help="relax the structure first")
    r.add_argument("--ir-raman", action="store_true", help="IR and Raman spectra (Gamma phonons)")
    r.add_argument("--no-fd-raman", action="store_true",
                   help="no finite-difference Raman (GGA/PAW/ultrasoft): IR only, much faster")
    r.add_argument("--no-bands", action="store_true", help="no band structure")
    r.add_argument("--no-dos", action="store_true", help="no NSCF / DOS / PDOS")
    r.add_argument("--phonons", action="store_true", help="phonon dispersion and DOS (q-grid)")
    r.add_argument("--nmr", action="store_true", help="NMR shielding (GIPAW)")
    r.add_argument("--uvvis", action="store_true", help="UV-Vis absorption")
    r.add_argument("--keep-scratch", action="store_true", help="keep QE's scratch files at the end")
    r.add_argument("--options", help="further options as JSON, as the web app sends them")
    r.add_argument("--pseudo", action="append", default=[], help="pseudopotential file to use (repeatable)")
    r.add_argument("--id-file", help="write the run id to this file (for a job script that resubmits itself)")
    for name in ("resume", "status"):
        s = sub.add_parser(name)
        s.add_argument("run_id")
    a = p.parse_args()

    mgr = jobs.Manager(batch=True)
    jobs.MANAGER = mgr
    if a.cmd == "run":
        text = Path(a.input).read_text(errors="replace")
        check = qein.inspect(text)
        if check.get("errors"):
            print("Input has errors: " + " ".join(check["errors"]), file=sys.stderr)
            return 2
        for w in check.get("warnings", []):
            print("warning:", w, file=sys.stderr)
        pp = {Path(f).name: Path(f).read_bytes() for f in a.pseudo}
        job = jobs.create_job(text, a.name or Path(a.input).name, pp, _options(a))
        print(f"Run {job.id} in {job.dir}", flush=True)
        if a.id_file:
            Path(a.id_file).write_text(job.id + "\n")
        return _run(job, mgr)

    job = jobs.Job(a.run_id)
    if not job.state_file.exists():
        print(f"No run {a.run_id} in {jobs.RUNS}", file=sys.stderr)
        return 2
    if a.cmd == "status":
        _print_steps(job)
        return 0
    st = job.load()
    if st.get("status") == "done":
        print(f"{a.run_id} is already finished.")
        return 0
    for s in st.get("steps", []):
        if s.get("status") != "done":
            s["status"] = "pending"
            for k in ("error", "seconds", "started"):
                s.pop(k, None)
    st.update(status="queued", resume=True)
    st.pop("error", None)
    job.save(st)
    print(f"Resuming {job.id}", flush=True)
    return _run(job, mgr)


if __name__ == "__main__":
    sys.exit(main())
