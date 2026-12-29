"""Figures of the article built from existing files (no new physics).

Usage (from Pej_pcmt_final):  py tools/make_article_figures.py OUTPUT_DIR
 - fig_potentials.png : radial shape of the potentials of Table II (parameters + conventions of Section 2)
 - fig_smatrix_moduli.png : |S_lj| versus l from the delivered S-matrix files (polarization energies)
"""
import csv
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
OUTD = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "figures"
OUTD.mkdir(parents=True, exist_ok=True)
E2, LAM2 = 1.439964, (197.327 / 139.57) ** 2          # e^2 (MeV fm), (hbar/m_pi c)^2 (fm^2)
PAR = {  # Table II of Baron et al. + r_c = 1.19 fm (assumption of this work)
    "14N": dict(A=14, Z=7, V=48.0, W=4.37, Vso=6.02),
    "16O": dict(A=16, Z=8, V=47.2, W=4.94, Vso=1.10),
}
G = dict(r0=1.19, a0=0.70, ri=1.25, ai=0.64, rso=1.05, aso=0.55, rc=1.19)
f = lambda r, R, a: 1.0 / (1.0 + np.exp((r - R) / a))

fig, ax = plt.subplots(1, 3, figsize=(13, 4.0))
cols = {"14N": "tab:blue", "16O": "tab:red"}
r = np.linspace(0.02, 9.0, 900)
for name, p in PAR.items():
    c = p["A"] ** (1 / 3)
    Rn, Ri, Rs, Rc = G["r0"] * c, G["ri"] * c, G["rso"] * c, G["rc"] * c
    VN = -p["V"] * f(r, Rn, G["a0"])
    VC = np.where(r <= Rc, p["Z"] * E2 / (2 * Rc) * (3 - (r / Rc) ** 2), p["Z"] * E2 / r)
    UI = -4 * p["W"] * f(r, Ri, G["ai"]) * (1 - f(r, Ri, G["ai"]))
    fs = f(r, Rs, G["aso"])
    Uso = -LAM2 * p["Vso"] / (G["aso"] * r) * fs * (1 - fs)
    ax[0].plot(r, VN + VC, color=cols[name], label=rf"$^{{{p['A']}}}$" + ("N" if name == "14N" else "O"))
    ax[1].plot(r, UI, color=cols[name])
    ax[2].plot(r, Uso, color=cols[name])
ax[0].set(xlabel="r (fm)", ylabel=r"Re $U_c$ = $V_N+V_C$ (MeV)", title="Real central potential")
ax[1].set(xlabel="r (fm)", ylabel=r"$U_I$ (MeV)", title="Surface imaginary potential")
ax[2].set(xlabel="r (fm)", ylabel=r"$U_{so}$ (MeV)", title="Spin-orbit radial factor", ylim=(-3.6, 0.1))
for a in ax:
    a.grid(alpha=0.3)
ax[0].legend()
fig.tight_layout()
fig.savefig(OUTD / "fig_potentials.png", dpi=300)
plt.close(fig)

def load(path):
    d = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            d[(int(row["A"]), int(row["l"]), row["channel"].strip())] = abs(complex(float(row["ReS"]), float(row["ImS"])))
    return d

pol = ROOT / "polarization_20.8_20.7"
SO, CE = load(pol / "S_matrix_spinorbit.csv"), load(pol / "S_matrix_central.csv")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.0), sharey=True)
for a, (A, lab) in zip(ax, ((14, r"$^{14}$N, 20.8 MeV"), (16, r"$^{16}$O, 20.7 MeV"))):
    ls = np.arange(0, 16)
    a.plot(ls, [CE[(A, l, "plus")] for l in ls], "k-", lw=1.2, label="central")
    a.plot(ls, [SO[(A, l, "plus")] for l in ls], "^", color="tab:orange", label=r"spin-orbit, $j=l+1/2$")
    a.plot(ls[1:], [SO[(A, l, "minus")] for l in ls[1:]], "s", mfc="none", color="tab:green", label=r"spin-orbit, $j=l-1/2$")
    a.set(xlabel="l", title=lab)
    a.grid(alpha=0.3)
ax[0].set_ylabel(r"$|S_{lj}|$")
ax[0].legend(loc="lower right")
fig.tight_layout()
fig.savefig(OUTD / "fig_smatrix_moduli.png", dpi=300)
print("figures written to", OUTD)
