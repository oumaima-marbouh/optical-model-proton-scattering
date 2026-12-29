"""Add an Elab_MeV column to a legacy S-matrix CSV after checking the energy.

The energy is verified from the file itself: the column sigma_contribution was
written by calculate_S_*.py with the wave number k of the energy used there, so
sum(sigma_contribution) must equal pi/k^2 * sum(weight*(1-|S|^2)) recomputed
with the claimed energy. If it does not, the file is NOT tagged.

Usage:  py tag_smatrix_energy.py INPUT.csv OUTPUT.csv 14=20.8 16=20.7
"""
import csv
import sys
import numpy as np

HBARC, MP, AMU = 197.327, 938.272, 931.494   # same constants as the scripts
TOL = 1e-6


def k_of(A, elab):
    ecm = elab * A / (A + 1)
    mA = A * AMU
    mu = MP * mA / (MP + mA)
    return np.sqrt(2 * mu * ecm) / HBARC


def main(src, dst, pairs):
    claimed = {int(a): float(e) for a, e in (p.split("=") for p in pairs)}
    with open(src, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if "Elab_MeV" in rows[0]:
        raise SystemExit(f"{src} already has an Elab_MeV column; nothing to do.")
    for A, elab in claimed.items():
        sel = [r for r in rows if int(r["A"]) == A]
        if not sel:
            raise SystemExit(f"No rows with A={A} in {src}")
        k = k_of(A, elab)
        sig = 0.0
        for r in sel:
            l = int(r["l"])
            w = (l + 1) if r["channel"].strip() == "plus" else l
            s2 = float(r["ReS"]) ** 2 + float(r["ImS"]) ** 2
            sig += np.pi / k ** 2 * w * (1 - s2)
        file_sig = sum(float(r["sigma_contribution"]) for r in sel)
        rel = abs(sig - file_sig) / file_sig
        print(f"A={A} claimed {elab} MeV: sigma_R recomputed {10*sig:.6f} mb, "
              f"stored {10*file_sig:.6f} mb, relative difference {rel:.2e}")
        if rel > TOL:
            raise SystemExit(f"REFUSED: the file is not consistent with {elab} MeV for A={A}.")
    for r in rows:
        r["Elab_MeV"] = repr(claimed[int(r["A"])])
    with open(dst, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Tagged file written: {dst}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
