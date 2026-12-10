"""Raman activities by finite differences of the dielectric tensor.

ph.x computes Raman tensors only for LDA with norm-conserving pseudopotentials, but its dielectric tensor
(epsil) works with any functional and with ultrasoft/PAW pseudopotentials. Displacing the atoms along each
Gamma mode by +-h (normal coordinate Q, amu^1/2 Angstrom) and differentiating the polarisability
alpha = V/(4 pi) (eps_inf - 1) gives the Raman tensor dalpha/dQ, hence the activity
S = 45 a^2 + 7 gamma^2 (Angstrom^4/amu) and the depolarisation ratio, the same quantities dynmat.x prints.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

BOHR_A = 0.529177210903
AMU_RY = 911.44424310865645          # ph.x mass unit: 1 amu in Ry atomic units (m_e/2)
F = r"-?\d+\.\d*(?:[EeDd][-+]?\d+)?"
MAX_DISP_A = 0.01                    # largest atomic displacement of a step


def parse_modes(path: Path) -> list[dict]:
    """Displacement patterns written by dynmat.x (filout): frequency and a (nat, 3) real pattern per mode."""
    text = Path(path).read_text(errors="replace")
    modes = []
    for m in re.finditer(r"freq \(\s*(\d+)\)\s*=\s*" + F + r"\s*\[THz\]\s*=\s*(" + F + r")\s*\[cm-1\]\s*\n((?:\s*\(.*\)\s*\n?)+)", text):
        rows = []
        for line in m.group(3).strip().splitlines():
            v = [float(x) for x in re.findall(F, line)]
            if len(v) >= 6:
                rows.append([v[0], v[2], v[4]])
        modes.append({"mode": int(m.group(1)), "freq_cm1": float(m.group(2)), "disp": np.array(rows)})
    return modes


def parse_dyn_header(path: Path) -> dict:
    """Masses (amu) per atom from a ph.x dynamical-matrix file."""
    lines = Path(path).read_text(errors="replace").splitlines()
    ntyp, nat = (int(x) for x in lines[2].split()[:2])
    i = 3
    if lines[i].strip().startswith("Basis"):
        i += 4
    tmass = {}
    for _ in range(ntyp):
        m = re.match(r"\s*(\d+)\s+'([^']*)'\s+(" + F + ")", lines[i])
        tmass[int(m.group(1))] = float(m.group(3).replace("D", "E")) / AMU_RY
        i += 1
    types = [int(lines[i + k].split()[1]) for k in range(nat)]
    return {"masses": np.array([tmass[t] for t in types]), "nat": nat}


def qe_frame(scf_out: str) -> dict:
    """Cell and positions exactly as pw.x used them (alat units), from its output."""
    alat = float(re.search(r"lattice parameter \(alat\)\s*=\s*(" + F + ")", scf_out).group(1))
    ax = re.search(r"crystal axes:.*?\n((?:\s*a\(\d\).*\n){3})", scf_out)
    cell = np.array([[float(x) for x in re.findall(F, l)[-3:]] for l in ax.group(1).strip().splitlines()])
    nat = int(re.search(r"number of atoms/cell\s*=\s*(\d+)", scf_out).group(1))
    blk = scf_out.split("site n.", 1)[1]            # first table: alat units (a second one may follow in crystal units)
    labels, tau = [], []
    for m in re.finditer(r"^\s*\d+\s+(\S+)\s+tau\(\s*\d+\)\s*=\s*\(\s*(" + F + r")\s+(" + F + r")\s+(" + F + r")\s*\)", blk, re.M):
        labels.append(m.group(1))
        tau.append([float(m.group(i)) for i in (2, 3, 4)])
        if len(tau) == nat:
            break
    return {"alat": alat, "cell": cell * alat, "labels": labels, "tau": np.array(tau) * alat}   # bohr


def displaced_input(scf_in: str, frame: dict, disp_bohr: np.ndarray) -> str:
    """scf input with explicit cell (bohr) and displaced positions (bohr), ibrav = 0."""
    from . import qein
    t = scf_in
    # The cell printed by pw.x has only 6-7 decimals: for a displacement that keeps the full symmetry this slightly
    # non-hexagonal cell makes ph.x stop ("D_S ... not orthogonal"). Use the exact input cell and positions when
    # they are in the same Cartesian frame as pw.x's (always for ibrav = 0, usually otherwise).
    try:
        at = qein.read_structure(scf_in)
        cell_in = np.asarray(at.cell.array) / BOHR_A
        tau_in = np.asarray(at.positions) / BOHR_A
        if (np.abs(cell_in - frame["cell"]).max() < 1e-4 * frame["alat"]
                and len(tau_in) == len(frame["tau"])):
            frac = (tau_in - frame["tau"]) @ np.linalg.inv(cell_in)       # same atoms up to lattice vectors
            if np.abs(frac - np.round(frac)).max() < 1e-4:
                frame = {**frame, "cell": cell_in, "tau": tau_in}
    except Exception:
        pass
    for k in qein.CELL_KEYS:
        t = qein.remove_param(t, "system", k)
    t = qein.set_param(t, "system", "ibrav", 0)
    t = qein.replace_card(t, "CELL_PARAMETERS", "CELL_PARAMETERS bohr\n" + "\n".join(
        "  " + " ".join(f"{x:16.10f}" for x in v) for v in frame["cell"]) + "\n")
    pos = frame["tau"] + disp_bohr
    t = qein.replace_card(t, "ATOMIC_POSITIONS", "ATOMIC_POSITIONS bohr\n" + "\n".join(
        f"  {lb:6s} " + " ".join(f"{x:16.10f}" for x in p) for lb, p in zip(frame["labels"], pos)) + "\n")
    return t


def ph_eps_input(prefix: str, outdir: str) -> str:
    return (f"dielectric tensor\n&INPUTPH\n  prefix = '{prefix}'\n  outdir = '{outdir}'\n  fildyn = '{prefix}.dynE'\n"
            f"  tr2_ph = 1.0d-16\n  trans = .false.\n  epsil = .true.\n/\n0.0 0.0 0.0\n")


def parse_eps(ph_out: str) -> np.ndarray | None:
    m = list(re.finditer(r"Dielectric constant in cartesian axis\s*\n\s*\n((?:\s*\(.*\)\s*\n){3})", ph_out))
    if not m:
        return None
    return np.array([[float(x) for x in re.findall(F, l)] for l in m[-1].group(1).strip().splitlines()])


def step_for(disp: np.ndarray, masses: np.ndarray) -> tuple[float, np.ndarray]:
    """Normal-coordinate step h (amu^1/2 A) and the unit displacement per h (A per amu^1/2 A).
    For a pattern d (u proportional to d), u = Q d / sqrt(sum_I M_I |d_I|^2)."""
    norm = float(np.sqrt(np.sum(masses[:, None] * disp ** 2)))
    unit = disp / norm
    h = MAX_DISP_A / float(np.max(np.abs(unit)))
    return h, unit


def activity(eps_p: np.ndarray, eps_m: np.ndarray, h: float, volume_A3: float) -> dict:
    """Raman activity (A^4/amu) and depolarisation ratio from eps at Q = +h and -h."""
    dalpha = volume_A3 / (4 * np.pi) * (eps_p - eps_m) / (2 * h)     # A^3 / (amu^1/2 A) = A^2 / amu^1/2
    dalpha = (dalpha + dalpha.T) / 2
    a = np.trace(dalpha) / 3
    g2 = 0.5 * ((dalpha[0, 0] - dalpha[1, 1]) ** 2 + (dalpha[1, 1] - dalpha[2, 2]) ** 2 + (dalpha[2, 2] - dalpha[0, 0]) ** 2
                + 6 * (dalpha[0, 1] ** 2 + dalpha[1, 2] ** 2 + dalpha[0, 2] ** 2))
    s = 45 * a ** 2 + 7 * g2
    depol = 3 * g2 / (45 * a ** 2 + 4 * g2) if s > 1e-12 else 0.0
    return {"raman": float(s), "depol": float(depol), "tensor": dalpha.tolist()}
