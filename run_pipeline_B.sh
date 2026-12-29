#!/usr/bin/env bash
# Pipeline B: differential cross sections (21.02 MeV for 14N, 20.93 MeV for 16O).
set -euo pipefail
PYTHON="${PYTHON:-python3}"
export MPLBACKEND=Agg
cd "$(dirname "$0")/xsec_21.02_20.93"
gfortran -O2 numerov_spinorbit_pion_test.f90 -o numerov_spinorbit_pion_test
./numerov_spinorbit_pion_test           # writes spin_wave_*.dat
"$PYTHON" calculate_S_spinorbit.py      # writes S_matrix_spinorbit.csv (with Elab_MeV = 21.02 / 20.93)
"$PYTHON" compare_article_spinorbit.py  # writes spinorbit_comparison_metrics.csv, spinorbit_comparison/, figures/
echo "Pipeline B completed."
