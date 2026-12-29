#!/usr/bin/env bash
# Radial-step and matching-radius tests of pipeline A (polarization energies 20.8 / 20.7 MeV).
# The delivered sources are NOT edited: each variant is built from a temporary copy in which only
# the grid parameters (dr, nmax) of the Fortran file or the matching radius (target_r) of the
# Python file are replaced. Results are written to results/<variant>/S_matrix_*.csv and *.log.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$HERE/.."
PYTHON="${PYTHON:-python3}"
export MPLBACKEND=Agg
RES="$HERE/results"; rm -rf "$RES"; mkdir -p "$RES"
WORK="$(mktemp -d)"   # compile and run in a scratch folder (wave files are large; some file systems forbid executables)

run_variant () {   # name  kind(spinorbit|central)  dr  nmax  target_r  [reuse_dir]
  local name="$1" kind="$2" dr="$3" nmax="$4" rm_="$5" reuse="${6:-}"
  local d="$WORK/$name"; mkdir -p "$d"; cd "$d"
  if [ "$kind" = spinorbit ]; then f90=numerov_spinorbit_polarization.f90; py=calculate_S_polarization.py; out=S_matrix_spinorbit.csv
  else f90=numerov_central_polarization.f90; py=calculate_S_central.py; out=S_matrix_central.csv; fi
  if [ -z "$reuse" ]; then
    sed -E "s/nmax=[0-9]+/nmax=$nmax/; s/dr = [0-9.]+d0/dr = ${dr}d0/" "$SRC/$f90" > run.f90
    gfortran -O2 run.f90 -o run.exe && ./run.exe > fortran.log 2>&1
  else
    cp "$WORK/$reuse"/*_wave_*.dat . ; echo "wave functions reused from $reuse" > fortran.log
  fi
  sed -E "s/^target_r = [0-9.]+/target_r = $rm_/" "$SRC/$py" > run_S.py
  "$PYTHON" run_S.py > calcS.log 2>&1
  grep -E "sigma_R = .* mb" calcS.log | tr '\n' ' ' > sigmaR.txt
  echo "$name: kind=$kind dr=$dr nmax=$nmax R_M=$rm_ -> $(cat sigmaR.txt)"
  mkdir -p "$RES/$name"; cp S_matrix_*.csv calcS.log sigmaR.txt fortran.log run.f90 "$RES/$name/" 2>/dev/null || cp S_matrix_*.csv calcS.log sigmaR.txt fortran.log "$RES/$name/"
  cd "$HERE"
}
# radial step (R_M = 19 fm, r_max = 20 fm)
for h in "0.0125 1600" "0.00625 3200" "0.003125 6400" "0.0015625 12800"; do set -- $h
  run_variant "SO_h$1" spinorbit "$1" "$2" 19.0
  run_variant "C_h$1"  central   "$1" "$2" 19.0
done
# matching radius, on the wave functions of h = 0.003125 fm
for rm_ in 18.0 19.5; do
  run_variant "SO_h0.003125_RM$rm_" spinorbit 0.003125 6400 "$rm_" SO_h0.003125
  run_variant "C_h0.003125_RM$rm_"  central   0.003125 6400 "$rm_" C_h0.003125
done
echo "done"
