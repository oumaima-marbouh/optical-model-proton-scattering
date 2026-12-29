# Pipeline B (differential cross sections, 21.02 / 20.93 MeV). PowerShell + MSYS2 gfortran on the PATH.
# NOT executed in the environment where this package was prepared (Linux): see README.
$ErrorActionPreference = "Stop"
$env:MPLBACKEND = "Agg"
Set-Location (Join-Path $PSScriptRoot "xsec_21.02_20.93")
gfortran -O2 numerov_spinorbit_pion_test.f90 -o numerov_spinorbit_pion_test.exe
.\numerov_spinorbit_pion_test.exe
py calculate_S_spinorbit.py
py compare_article_spinorbit.py
Write-Host "Pipeline B completed."
