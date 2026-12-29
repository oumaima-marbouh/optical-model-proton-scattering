"""Summarize the radial-step and matching-radius tests (reads results/*/S_matrix_*.csv).

Run after run_convergence_tests.sh:   python3 analyze_convergence.py
Writes convergence_summary.csv and prints the tables used in Section 4 of the article.
"""
import csv
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import compare_polarization_energy as cpe          # polarization formulas and data (unchanged)

RES = HERE / "results"


def load(name, kind):
    f = RES / name / ("S_matrix_spinorbit.csv" if kind == "SO" else "S_matrix_central.csv")
    S, sig = {}, {14: 0.0, 16: 0.0}
    with open(f, newline="") as fh:
        for r in csv.DictReader(fh):
            A, l, ch = int(r["A"]), int(r["l"]), r["channel"].strip()
            S[(A, l, ch)] = complex(float(r["ReS"]), float(r["ImS"]))
            sig[A] += float(r["sigma_contribution"]) * 10.0      # fm^2 -> mb
    return S, sig, f


def pol_stats(path):
    sm = cpe.read_smatrix(str(path))
    out = {}
    for A, data in ((14, cpe.N14_P), (16, cpe.O16_P)):
        P = np.array([cpe.polarization(A, th, sm) for th, _ in data])
        E = np.array([p for _, p in data])
        out[A] = (P, np.mean(np.abs(P - E)), np.sqrt(np.mean((P - E) ** 2)))
    return out


def dS(a, b, A):
    return max(abs(a[k] - b[k]) for k in a if k[0] == A)


rows = []
print("=== Radial step (R_M = 19 fm, r_max = 20 fm), reference = finest step h = 0.0015625 fm")
hs = ["0.0125", "0.00625", "0.003125", "0.0015625"]
for kind in ("SO", "C"):
    ref, sref, fref = load(f"{kind}_h0.0015625", kind)
    pref = pol_stats(fref) if kind == "SO" else None
    for h in hs[:-1]:
        S, sig, f = load(f"{kind}_h{h}", kind)
        for A in (14, 16):
            line = dict(test="radial_step", kind=kind, h=h, A=A, dS_max=dS(S, ref, A),
                        sigma_R_mb=sig[A], dsigma_R_mb=sig[A] - sref[A])
            if kind == "SO":
                p = pol_stats(f)[A]
                line.update(dP_max=float(np.max(np.abs(p[0] - pref[A][0]))), MAE=p[1], RMSE=p[2])
            rows.append(line)
            print(f"{kind:2s} h={h:>9s} A={A}: max|dS| = {line['dS_max']:.2e}  sigma_R = {sig[A]:.8f} mb  "
                  f"d(sigma_R) = {line['dsigma_R_mb']:+.2e} mb" +
                  (f"  max|dP| = {line['dP_max']:.2e}  MAE = {p[1]:.6f}" if kind == "SO" else ""))
    # successive differences (order estimate)
    for A in (14, 16):
        d = [dS(load(f"{kind}_h{hs[i]}", kind)[0], load(f"{kind}_h{hs[i+1]}", kind)[0], A) for i in range(3)]
        print(f"{kind:2s} A={A}: successive max|dS| (0.0125-0.00625, 0.00625-0.003125, 0.003125-0.0015625) = "
              + ", ".join(f"{x:.2e}" for x in d))

print("\n=== Matching radius (h = 0.003125 fm), reference R_M = 19 fm")
for kind in ("SO", "C"):
    ref, sref, fref = load(f"{kind}_h0.003125", kind)
    pref = pol_stats(fref) if kind == "SO" else None
    for rm in ("18.0", "19.5"):
        S, sig, f = load(f"{kind}_h0.003125_RM{rm}", kind)
        for A in (14, 16):
            line = dict(test="matching_radius", kind=kind, R_M=rm, A=A, dS_max=dS(S, ref, A),
                        sigma_R_mb=sig[A], dsigma_R_mb=sig[A] - sref[A])
            if kind == "SO":
                p = pol_stats(f)[A]
                line.update(dP_max=float(np.max(np.abs(p[0] - pref[A][0]))), MAE=p[1], RMSE=p[2])
            rows.append(line)
            print(f"{kind:2s} R_M={rm:>4s} A={A}: max|dS| = {line['dS_max']:.2e}  d(sigma_R) = {line['dsigma_R_mb']:+.2e} mb" +
                  (f"  max|dP| = {line['dP_max']:.2e}" if kind == "SO" else ""))

print("\n=== Unified step h = 0.003125 fm: central versus spin-orbit")
Sc, sc, _ = load("C_h0.003125", "C"); Ss, ss, _ = load("SO_h0.003125", "SO")
for A in (14, 16):
    print(f"A={A}: sigma_R central {sc[A]:.6f} mb, spin-orbit {ss[A]:.6f} mb, difference {sc[A]-ss[A]:.6f} mb")
    rows.append(dict(test="unified_step", kind="C-SO", h="0.003125", A=A, sigma_R_mb=sc[A], dsigma_R_mb=sc[A] - ss[A]))
keys = sorted({k for r in rows for k in r})
with open(HERE / "convergence_summary.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
print("\nwritten convergence_summary.csv")
