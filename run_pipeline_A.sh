#!/usr/bin/env bash
# Pipeline A: polarization energies (20.8 MeV for 14N, 20.7 MeV for 16O).
# Works in bash on Linux or in an MSYS2 UCRT64 shell. Set PYTHON=py if needed.
set -euo pipefail
PYTHON="${PYTHON:-python3}"
export MPLBACKEND=Agg
cd "$(dirname "$0")/polarization_20.8_20.7"
gfortran -O2 numerov_spinorbit_polarization.f90 -o numerov_spinorbit_polarization
gfortran -O2 numerov_central_polarization.f90   -o numerov_central_polarization
./numerov_spinorbit_polarization        # writes spin_wave_*.dat
./numerov_central_polarization          # writes central_wave_*.dat
"$PYTHON" calculate_S_polarization.py   # writes S_matrix_spinorbit.csv (with Elab_MeV)
"$PYTHON" calculate_S_central.py        # writes S_matrix_central.csv   (with Elab_MeV)
"$PYTHON" compare_polarization_energy.py   # writes polarization_comparison.csv
"$PYTHON" compare_polarization_central.py  # writes polarization_central_comparison.csv
"$PYTHON" make_final_results.py            # writes final_results/
echo "Pipeline A completed."
