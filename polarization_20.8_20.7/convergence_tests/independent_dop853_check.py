"""Independent check of the radial integration: scipy solve_ivp (DOP853) versus the Numerov S matrix.

The radial equation u'' + Q_lj u = 0 (Eq. 2.18-2.19 of the article) is integrated with an adaptive
8th-order Runge-Kutta scheme (rtol = 1e-12) instead of the Numerov recurrence, and the logarithmic
derivative is taken directly at R_M = 19 fm (no finite-difference stencil). The potentials are
re-coded here from the formulas of Section 2 (not imported from the Fortran source).
Shared with the Numerov calculation: the physical model, the Coulomb functions (mpmath, 30 digits)
and, for the 'series' start, the Frobenius coefficients of Eq. (3.8). A second start ('leading')
uses only u = r^(l+1) at r0 = 1e-4 fm, to show the insensitivity to the starting series.

Usage:  python3 independent_dop853_check.py   (from convergence_tests/, ~1 min)
"""
import csv
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp

mp.mp.dps = 30
HERE = Path(__file__).resolve().parent
POL = HERE.parent
HBARC, E2, MP, AMU, MPI = 197.327, 1.439964, 938.272, 931.494, 139.57
LAM2 = (HBARC / MPI) ** 2
PAR = {14: dict(Z=7, E=20.8, V=48.0, W=4.37, Vso=6.02), 16: dict(Z=8, E=20.7, V=47.2, W=4.94, Vso=1.10)}
G = dict(r0=1.19, a0=0.70, ri=1.25, ai=0.64, rso=1.05, aso=0.55, rc=1.19)
RM, RTOL = 19.0, 1e-12


def setup(A):
    p = PAR[A]
    ecm = p["E"] * A / (A + 1); mA = A * AMU; mu = MP * mA / (MP + mA)
    k = np.sqrt(2 * mu * ecm) / HBARC
    return p, ecm, 2 * mu / HBARC ** 2, k, p["Z"] * E2 * mu / (HBARC ** 2 * k)


def make_Q(A, l, lam):
    p, ecm, al, k, eta = setup(A); c = A ** (1 / 3)
    Rn, Ri, Rs, Rc = G["r0"] * c, G["ri"] * c, G["rso"] * c, G["rc"] * c

    def Q(r):
        fN = 1 / (1 + np.exp((r - Rn) / G["a0"]))
        fi = 1 / (1 + np.exp((r - Ri) / G["ai"]))
        fs = 1 / (1 + np.exp((r - Rs) / G["aso"]))
        VC = p["Z"] * E2 / (2 * Rc) * (3 - (r / Rc) ** 2) if r <= Rc else p["Z"] * E2 / r
        UI = -4 * p["W"] * fi * (1 - fi)
        Uso = -LAM2 * p["Vso"] * fs * (1 - fs) / (G["aso"] * r)
        return al * (ecm + p["V"] * fN - VC - 1j * UI - lam * Uso) - l * (l + 1) / r ** 2

    # Frobenius data at the origin
    fs0 = 1 / (1 + np.exp(-Rs / G["aso"]))
    q1 = -al * lam * LAM2 * p["Vso"] * (-fs0 * (1 - fs0) / G["aso"])
    f2 = fs0 * (1 - fs0) * (1 - 2 * fs0) / G["aso"] ** 2
    Uc0 = -p["V"] / (1 + np.exp(-Rn / G["a0"])) + 3 * p["Z"] * E2 / (2 * Rc)
    fi0 = 1 / (1 + np.exp(-Ri / G["ai"]))
    Uc0 = Uc0 + 1j * (-4 * p["W"] * fi0 * (1 - fi0))
    q0 = al * (ecm - Uc0) - al * lam * LAM2 * p["Vso"] * f2
    return Q, q1, q0


def solve_S(A, l, lam, start):
    p, ecm, al, k, eta = setup(A)
    Q, q1, q0 = make_Q(A, l, lam)
    if start == "series":
        r0 = 1e-3; b = -q1 / (2 * (l + 1)); c = -(q1 * b + q0) / (2 * (2 * l + 3))
        u0 = r0 ** (l + 1) * (1 + b * r0 + c * r0 ** 2)
        du0 = (l + 1) * r0 ** l + b * (l + 2) * r0 ** (l + 1) + c * (l + 3) * r0 ** (l + 2)
    else:
        r0 = 1e-4; u0 = r0 ** (l + 1); du0 = (l + 1) * r0 ** l
    rhs = lambda r, y: [y[1], -Q(r) * y[0]]
    sol = solve_ivp(rhs, (r0, RM), [complex(u0), complex(du0)], method="DOP853", rtol=RTOL, atol=1e-300)
    L = sol.y[1, -1] / sol.y[0, -1]
    rho = mp.mpf(k * RM)
    F = lambda x: mp.coulombf(l, eta, x); Gc = lambda x: mp.coulombg(l, eta, x)
    Fv, Gv, dF, dG = F(rho), Gc(rho), mp.diff(F, rho), mp.diff(Gc, rho)
    Hm, Hp = Gv - 1j * Fv, Gv + 1j * Fv
    dHm, dHp = k * (dG - 1j * dF), k * (dG + 1j * dF)
    S = complex((dHm - L * Hm) / (dHp - L * Hp))
    return S, float(abs(dF * Gv - Fv * dG - 1)), sol.t.size


def load(path):
    d = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            d[(int(r["A"]), int(r["l"]), r["channel"].strip())] = complex(float(r["ReS"]), float(r["ImS"]))
    return d


rows = []
for kind, fname in (("spin-orbit", "S_matrix_spinorbit.csv"), ("central", "S_matrix_central.csv")):
    ref = load(POL / fname)
    for start in ("series", "leading"):
        for A in (14, 16):
            dmax, wmax, steps, worst = 0.0, 0.0, 0, None
            for l in range(16):
                for ch in ("plus", "minus"):
                    if ch == "minus" and l == 0:
                        continue
                    lam = 0.0 if kind == "central" else (l if ch == "plus" else -(l + 1))
                    S, w, n = solve_S(A, l, lam, start)
                    d = abs(S - ref[(A, l, ch)])
                    if d > dmax: dmax, worst = d, (l, ch)
                    wmax = max(wmax, w); steps = max(steps, n)
            print(f"{kind:10s} start={start:7s} A={A}: max|S_DOP853 - S_Numerov| = {dmax:.2e} at {worst}; "
                  f"max |W-1| of the Coulomb functions = {wmax:.1e}; max steps = {steps}")
            rows.append(dict(kind=kind, start=start, A=A, max_abs_dS=dmax, worst_l=worst[0], worst_channel=worst[1],
                             max_wronskian_dev=wmax, max_steps=steps))
with open(HERE / "dop853_comparison.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("written dop853_comparison.csv")
