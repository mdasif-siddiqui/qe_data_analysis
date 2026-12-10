"""Quasi-harmonic approximation: thermal expansion from phonons at several volumes.

F(V, T) = E0(V) + F_vib(V, T), with F_vib from the phonon frequencies on a q-mesh at each volume. At every
temperature F(V) is fitted with a third-order Birch-Murnaghan equation of state; its minimum gives V(T), the
volumetric thermal expansion alpha_V = dlnV/dT (linear alpha = alpha_V / 3 for isotropic scaling), the
isothermal bulk modulus B(T) = V d2F/dV2, and Cp = Cv + alpha_V^2 B V T.
The cell is scaled isotropically (the shape is kept): exact for cubic crystals, an approximation otherwise.
"""
from __future__ import annotations

import numpy as np

RY_EV = 13.605693122994
EV_A3_GPA = 160.21766208
STRAINS = [-0.02, -0.01, 0.0, 0.01, 0.02]          # linear strains: volumes about -6 % ... +6 %


def scaled_input(text: str, s: float) -> str:
    """The input with the cell scaled by (1 + s) and atoms at the same crystal coordinates (ibrav = 0)."""
    from . import qein
    atoms = qein.read_structure(text)
    parsed = qein.parse_input(text)
    labels = [ln.split()[0] for ln in parsed["cards"]["ATOMIC_POSITIONS"]["lines"] if ln.split()]
    t = text
    for k in qein.CELL_KEYS:
        t = qein.remove_param(t, "system", k)
    t = qein.set_param(t, "system", "ibrav", 0)
    cell = atoms.cell.array * (1 + s)
    t = qein.replace_card(t, "CELL_PARAMETERS", "CELL_PARAMETERS angstrom\n" + "\n".join(
        "  " + " ".join(f"{x:15.10f}" for x in v) for v in cell) + "\n")
    frac = atoms.get_scaled_positions(wrap=False)
    t = qein.replace_card(t, "ATOMIC_POSITIONS", "ATOMIC_POSITIONS crystal\n" + "\n".join(
        f"  {lb:6s} " + " ".join(f"{x:14.10f}" for x in f) for lb, f in zip(labels, frac)) + "\n")
    return t


def birch_murnaghan(V, E0, V0, B0, Bp):
    eta = (V0 / V) ** (2.0 / 3.0)
    return E0 + 9.0 * V0 * B0 / 16.0 * ((eta - 1) ** 3 * Bp + (eta - 1) ** 2 * (6 - 4 * eta))


def fit_eos(V: np.ndarray, F: np.ndarray) -> tuple[float, float, float, float]:
    """(V0, F0, B0 in eV/A^3, B') from a 3rd-order Birch-Murnaghan fit, seeded by a parabola."""
    from scipy.optimize import curve_fit
    c = np.polyfit(V, F, 2)
    v0 = -c[1] / (2 * c[0]) if c[0] > 0 else V[np.argmin(F)]
    b0 = max(2 * c[0] * v0, 1e-4)
    p, _ = curve_fit(birch_murnaghan, V, F, p0=[F.min(), v0, b0, 4.0], maxfev=20000)
    return float(p[1]), float(p[0]), float(p[2]), float(p[3])


def analyse(volumes_A3: list[float], e0_ev: list[float], fvib_ev: list[list[float]], cv_jmolK: list[list[float]],
            temps: list[float], natoms: int) -> dict:
    """volumes per cell, E0 per cell (eV), F_vib per cell (eV) [volume][T], Cv per mole of atoms [volume][T]."""
    V = np.asarray(volumes_A3, float)
    E0 = np.asarray(e0_ev, float)
    Fv = np.asarray(fvib_ev, float)
    T = np.asarray(temps, float)
    Vt, Bt, Bpt, Ft = [], [], [], []
    for j in range(len(T)):
        try:
            v0, f0, b0, bp = fit_eos(V, E0 + Fv[:, j])
        except Exception:
            v0 = f0 = b0 = bp = float("nan")
        Vt.append(v0); Bt.append(b0 * EV_A3_GPA); Bpt.append(bp); Ft.append(f0)
    Vt = np.asarray(Vt)
    alphaV = np.gradient(np.log(Vt), T)                       # 1/K
    # Cv at V(T) by linear interpolation between the computed volumes
    Cv = np.asarray(cv_jmolK, float)
    cv_t = np.array([np.interp(Vt[j], V, Cv[:, j]) if np.isfinite(Vt[j]) else np.nan for j in range(len(T))])
    # Cp - Cv = alpha^2 B V T, per mole of atoms: B in Pa, V in m^3 per mole of atoms
    v_m3_mol = Vt * 1e-30 * 6.02214076e23 / natoms
    cp_t = cv_t + alphaV ** 2 * np.asarray(Bt) * 1e9 * v_m3_mol * T
    i300 = int(np.argmin(abs(T - 300)))
    a_lin = (Vt / Vt[0]) ** (1 / 3)
    return {"T": T.tolist(), "V_A3": Vt.tolist(), "alpha_V_per_K": alphaV.tolist(),
            "alpha_lin_per_K": (alphaV / 3).tolist(), "B_GPa": Bt, "Bp": Bpt, "F_min_eV": Ft,
            "Cv": cv_t.tolist(), "Cp": cp_t.tolist(), "lin_scale": a_lin.tolist(),
            "V0_static_A3": float(fit_eos(V, E0)[0]), "B0_static_GPa": float(fit_eos(V, E0)[2] * EV_A3_GPA),
            "alpha_lin_300": float(alphaV[i300] / 3), "V_300_A3": float(Vt[i300]), "B_300_GPa": float(Bt[i300]),
            "volumes_A3": V.tolist(), "E0_eV": E0.tolist(), "natoms": natoms}
