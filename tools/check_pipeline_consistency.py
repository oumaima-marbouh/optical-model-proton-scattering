"""Static check: the energies written in the sources and in the S-matrix CSVs
of each pipeline folder must match the folder's expected energies.

Usage (from Pej_pcmt_final):  py tools/check_pipeline_consistency.py
Exit code 0 = consistent, 1 = at least one mismatch.
"""
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXPECTED = {
    "polarization_20.8_20.7": {14: 20.8, 16: 20.7},
    "xsec_21.02_20.93": {14: 21.02, 16: 20.93},
}
bad = 0


def report(ok, msg):
    global bad
    print(("OK   " if ok else "FAIL ") + msg)
    bad += (not ok)


for folder, exp in EXPECTED.items():
    base = ROOT / folder
    print(f"\n== {folder}  (expected 14N: {exp[14]}, 16O: {exp[16]})")
    for f in sorted(base.glob("*.f90")):
        m = re.search(r"Elab\s*=\s*\[\s*([0-9.]+)d0\s*,\s*([0-9.]+)d0\s*\]", f.read_text())
        if m:
            got = (float(m.group(1)), float(m.group(2)))
            report(got == (exp[14], exp[16]), f"{f.name}: Elab = {got}")
    for f in sorted(base.glob("*.py")):
        t = f.read_text()
        m = re.findall(r'\("1[46]N?O?",\s*1[46],\s*[78],\s*([0-9.]+)\)', t)
        m2 = re.findall(r'"Elab":\s*([0-9.]+)', t)
        vals = [float(x) for x in (m or m2)]
        if vals:
            report(vals == [exp[14], exp[16]], f"{f.name}: Elab = {vals}")
    for f in sorted(base.glob("S_matrix_*.csv")):
        with open(f, newline="") as fh:
            rows = list(csv.DictReader(fh))
        if "Elab_MeV" not in rows[0]:
            report(False, f"{f.name}: no Elab_MeV column (legacy file)")
            continue
        for A in (14, 16):
            tags = {float(r["Elab_MeV"]) for r in rows if int(r["A"]) == A}
            report(tags == {exp[A]}, f"{f.name}: A={A} tagged {sorted(tags)}")
sys.exit(1 if bad else 0)
