"""Independent integration of the radial equation with scipy DOP853 (pipeline A energies).

For every channel (l, j) the equation u'' + Q_lj(r) u = 0 is integrated from r0 to R_M with
scipy.integrate.solve_ivp(method="DOP853", rtol=1e-12). The potential Q_lj, the Frobenius start
values and the Coulomb matching (mpmath) are those of the Fortran/Python pipeline, so only the
integrator is independent of the Numerov recurrence. Compared with a Numerov S-matrix CSV.

Usage: py verify_dop853.py NUMEROV_S_CSV {spinorbit|central} OUTPUT_CSV [R_M] [r0]
"""
import csv
import sys
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp

mp.mp.dps = 30
HBARC, E2, MP, AMU, MPI = 197.327, 1.439964, 938.272, 931.494, 139.57
LAM2 = (HBARC / MPI) ** 2
SYS = {  # Table II of Baron et al. and polarization energies (pipeline A)
    14: dict(Z=7, E=20.8, V0=48.0, W=4.37, Vso=6.02),
    16: dict(Z=8, E=20.7, V0=47.2, W=4.94, Vso=1.10),
}
GEO = dict(r0=1.19, a0=0.70, ri=1.25, ai=0.64, rc=1.19, rso=1.05, aso=0.55)


def f(r, R, a):
    return 1.0 / (1.0 + np.exp((r - R) / a))


def setup(A, kind):
    p = SYS[A]
    Ecm = p["E"] * A / (A + 1)
    mA = A * AMU
    mu = MP * mA / (MP + mA)
    alpha = 2 * mu / HBARC ** 2
    k = np.sqrt(2 * mu * Ecm) / HBARC
    eta = p["Z"] * E2 * mu / (HBARC ** 2 * k)
    c = A ** (1 / 3)
    d = dict(A=A, Z=p["Z"], Ecm=Ecm, alpha=alpha, k=k, eta=eta, V0=p["V0"], W=p["W"],
             Vso=p["Vso"] if kind == "spinorbit" else 0.0,
             RN=GEO["r0"] * c, RI=GEO["ri"] * c, RC=GEO["rc"] * c, RS=GEO["rso"] * c)
    return d


def Qbase(r, d):
    Vn = -d["V0"] * f(r, d["RN"], GEO["a0"])
    Vc = d["Z"] * E2 / (2 * d["RC"]) * (3 - (r / d["RC"]) ** 2) if r <= d["RC"] else d["Z"] * E2 / r
    fi = f(r, d["RI"], GEO["ai"])
    return d["alpha"] * complex(d["Ecm"] - Vn - Vc, 4.0 * d["W"] * fi * (1 - fi))


def solve_channel(d, l, ev, RM, r0):
    C = LAM2 * d["Vso"] * ev
    al = d["alpha"]
    fs0 = f(0.0, d["RS"], GEO["aso"])
    df0 = -fs0 * (1 - fs0) / GEO["aso"]
    d2f0 = fs0 * (1 - fs0) * (1 - 2 * fs0) / GEO["aso"] ** 2
    q1 = -al * C * df0
    q0 = Qbase(0.0, d) - al * C * d2f0
    b = -q1 / (2 * (l + 1))
    c = -(q1 * b + q0) / (2 * (2 * l + 3))

    def Q(r):
        fs = f(r, d["RS"], GEO["aso"])
        dfs = -fs * (1 - fs) / GEO["aso"]
        return Qbase(r, d) - al * C * dfs / r - l * (l + 1) / r ** 2

    def rhs(r, y):
        return [y[1], -Q(r) * y[0]]

    ser = 1 + b * r0 + c * r0 ** 2
    L0 = (l + 1) / r0 + (b + 2 * c * r0) / ser
    sol = solve_ivp(rhs, (r0, RM), [1.0 + 0j, L0 + 0j], method="DOP853", rtol=1e-12, atol=1e-300)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[1, -1] / sol.y[0, -1], sol.nfev


def smatrix(d, l, L, RM):
    k, eta = d["k"], d["eta"]
    rho = mp.mpf(k * RM)
    F = lambda x: mp.coulombf(l, eta, x)
    G = lambda x: mp.coulombg(l, eta, x)
    Fv, Gv, dF, dG = F(rho), G(rho), mp.diff(F, rho), mp.diff(G, rho)
    Hm, Hp = Gv - 1j * Fv, Gv + 1j * Fv
    dHm, dHp = k * (dG - 1j * dF), k * (dG + 1j * dF)
    return complex((dHm - L * Hm) / (dHp - L * Hp))


def main(ref_csv, kind, out_csv, RM=19.0, r0=0.003125):
    ref = {}
    with open(ref_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            ref[(int(row["A"]), int(row["l"]), row["channel"].strip())] = complex(float(row["ReS"]), float(row["ImS"]))
    rows, worst, nfev_tot = [], {14: 0.0, 16: 0.0}, 0
    for A in (14, 16):
        d = setup(A, kind)
        for l in range(16):
            for ch, ev in (("plus", l), ("minus", -(l + 1))):
                if l == 0 and ch == "minus":
                    continue
                if kind == "central" and ch == "minus":
                    S = rows[-1][4]  # identical radial equation
                else:
                    L, nf = solve_channel(d, l, ev if kind == "spinorbit" else 0, RM, r0)
                    nfev_tot += nf
                    S = smatrix(d, l, L, RM)
                dS = abs(S - ref[(A, l, ch)])
                worst[A] = max(worst[A], dS)
                rows.append([A, l, ch, 0, S, dS])
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["A", "l", "channel", "j_unused", "S_dop853", "abs_diff_vs_numerov"])
        for r in rows:
            w.writerow([r[0], r[1], r[2], r[3], r[4], f"{r[5]:.6e}"])
    print(f"kind={kind} R_M={RM} r0={r0} DOP853 rhs evaluations={nfev_tot}")
    for A in (14, 16):
        print(f"A={A}: max |S_DOP853 - S_Numerov| = {worst[A]:.3e} over {sum(1 for r in rows if r[0]==A)} channels")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3],
         float(sys.argv[4]) if len(sys.argv) > 4 else 19.0,
         float(sys.argv[5]) if len(sys.argv) > 5 else 0.003125)
