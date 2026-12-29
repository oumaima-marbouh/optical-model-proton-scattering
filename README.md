# Optical-model study of proton elastic scattering on 14N and 16O

Numerical reproduction of the calculation in N. Baron, R. F. Leonard and D. A. Lind,
NASA TN D-4932 (1968). Parameters are taken from Table II and are not refitted.
This is a reproduction of published work, not a validation of the model.

## Method
Woods-Saxon real and surface imaginary terms, Coulomb and Thomas-form spin-orbit terms.
Numerov integration (Fortran); Coulomb-function matching and analysis (Python).

## Run
Requires gfortran, Python 3 and the packages in `requirements.txt`.

    pip install -r requirements.txt
    bash run_pipeline_A.sh  # polarization, 20.8 MeV (14N) and 20.7 MeV (16O)
    bash run_pipeline_B.sh  # differential cross sections, 21.02 and 20.93 MeV

PowerShell versions of the scripts are provided but have not been tested.
Convergence tests: `polarization_20.8_20.7/convergence_tests/`.

## Main results
| | 14N | 16O |
|---|---|---|
| Reaction cross section (mb), spin-orbit | 529.77 | 599.97 |
| chi2/N, differential cross section (10 % errors) | 1.84 | 5.49 |
| Polarization mean absolute error | 0.199 | 0.320 |

## Limits
- Large differences with the measured polarization remain.
- 14N is treated as a spin-zero target.
- The Coulomb radius (1.19 fm) and the use of the pion mass in the spin-orbit term are assumptions.
- Convergence tests were run at the polarization energies only.

Data and published values: NASA TN D-4932.
