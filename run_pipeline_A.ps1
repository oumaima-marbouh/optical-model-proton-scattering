# Pipeline A (polarization, 20.8 / 20.7 MeV). PowerShell + MSYS2 gfortran on the PATH.
# NOT executed in the environment where this package was prepared (Linux): see README.
$ErrorActionPreference = "Stop"
$env:MPLBACKEND = "Agg"
Set-Location (Join-Path $PSScriptRoot "polarization_20.8_20.7")
gfortran -O2 numerov_spinorbit_polarization.f90 -o numerov_spinorbit_polarization.exe
gfortran -O2 numerov_central_polarization.f90   -o numerov_central_polarization.exe
.\numerov_spinorbit_polarization.exe
.\numerov_central_polarization.exe
py calculate_S_polarization.py
py calculate_S_central.py
py compare_polarization_energy.py
py compare_polarization_central.py
py make_final_results.py
Write-Host "Pipeline A completed."
