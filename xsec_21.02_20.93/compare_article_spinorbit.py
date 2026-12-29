
import os
import numpy as np
import matplotlib.pyplot as plt
import mpmath as mp
from pathlib import Path

mp.mp.dps = 30

# ==========================================================
# 1. CONSTANTS
# ==========================================================

hbarc = 197.327
e2 = 1.439964
mp_mass = 938.272

nuclei = {
    "14N": {
        "A": 14,
        "Z": 7,
        "Elab": 21.02
    },
    "16O": {
        "A": 16,
        "Z": 8,
        "Elab": 20.93
    }
}

# ==========================================================
# 2. EXPERIMENTAL DATA FROM ARTICLE
# TABLE IV: 14N
# TABLE V: 16O
# Units: angle in degrees, cross section in mb/sr
# ==========================================================

experimental = {

    "14N": {
        "theta": np.array([
            5.25, 6.32, 8.46, 9.53, 10.60, 11.68, 12.75, 13.82,
            14.89, 15.96, 17.03, 19.16, 21.30, 23.43, 25.57, 27.70,
            29.82, 31.95, 37.25, 42.54, 47.80, 53.05, 58.27, 63.46,
            68.62, 73.76, 78.87, 83.95, 88.99, 94.01, 98.99, 103.94,
            108.86, 113.76, 118.62, 123.45, 128.26, 133.04, 137.79,
            142.53, 147.24, 151.94, 156.62, 161.28, 165.94, 170.59
        ]),
        "dsigma": np.array([
            4.47e4, 1.84e4, 5.04e3, 3.48e3, 2.33e3, 2.00e3,
            1.62e3, 1.40e3, 1.28e3, 1.16e3, 1.03e3, 8.98e2,
            7.97e2, 6.81e2, 5.79e2, 4.80e2, 3.97e2, 3.22e2,
            1.81e2, 9.44e1, 4.54e1, 2.84e1, 2.63e1, 3.01e1,
            3.35e1, 3.55e1, 3.27e1, 2.82e1, 2.16e1, 1.64e1,
            1.15e1, 7.90, 5.22, 4.27, 3.64, 3.58, 3.90, 4.09,
            4.25, 4.48, 4.47, 4.49, 4.34, 4.43, 4.38, 4.21
        ]),
        "error": np.array([
            1.50e2, 1.57e2, 2.47e1, 2.52e1, 1.43e1, 1.40e1,
            1.34e1, 1.04e1, 8.22, 8.27, 3.77, 3.58, 5.03,
            3.54, 4.55, 1.76, 1.55, 1.52, 8.78e-1, 8.62e-1,
            4.21e-1, 4.34e-1, 2.58e-1, 2.84e-1, 3.36e-1,
            3.84e-1, 3.60e-1, 3.19e-1, 2.83e-1, 2.28e-1,
            1.78e-1, 1.61e-1, 9.30e-2, 8.20e-2, 6.49e-2,
            7.89e-2, 6.98e-2, 5.50e-2, 6.89e-2, 7.66e-2,
            7.44e-2, 5.12e-2, 7.64e-2, 6.07e-2, 4.81e-2,
            6.95e-2
        ])
    },

    "16O": {
        "theta": np.array([
            5.19, 6.25, 8.38, 10.50, 12.63, 12.84, 15.96, 17.08,
            19.20, 21.32, 23.44, 25.55, 26.61, 31.68, 31.89,
            37.16, 42.41, 47.43, 47.64, 52.85, 54.93, 57.01,
            60.12, 63.22, 65.79, 68.15, 68.36, 70.92, 73.48, 78.58,
            83.65, 88.69, 93.70, 98.69, 103.65, 108.58, 113.49,
            118.37, 123.22, 128.95, 132.86, 137.44, 137.65,
            142.42, 146.96, 147.17, 151.90, 156.62, 161.33
        ]),
        "dsigma": np.array([
            6.02e4, 2.39e4, 6.55e3, 3.00e3, 1.88e3, 1.73e3,
            1.35e3, 1.11e3, 9.40e2, 7.91e2, 6.68e2, 5.71e2,
            4.69e2, 2.99e2, 2.97e2, 1.64e2, 7.71e1, 3.47e1,
            3.58e1, 2.31e1, 2.27e1, 2.45e1, 2.75e1, 3.09e1,
            3.48e1, 3.39e1, 3.56e1, 3.76e1, 3.71e1, 3.59e1, 2.97e1,
            2.47e1, 1.75e1, 1.21e1, 7.73, 5.06, 3.31, 2.85,
            2.67, 2.78, 2.76, 2.61, 2.57, 2.69, 2.73, 2.87,
            3.29, 3.87, 4.55
        ]),
        "error": np.array([
            1.18e2, 6.53e1, 4.04e1, 2.37e1, 1.40e1, 8.35,
            7.35, 4.65, 4.50, 3.62, 3.33, 3.07, 2.22, 3.07,
            1.92, 1.23, 6.32e-1, 5.37e-1, 3.23e-1, 2.26e-1,
            2.12e-1, 4.32e-1, 3.22e-1, 2.89e-1, 4.39e-1,
            5.54e-1, 3.59e-1, 4.08e-1, 3.69e-1, 3.47e-1, 3.36e-1,
            2.95e-1, 2.26e-1, 2.12e-1, 1.67e-1, 1.34e-1,
            1.08e-1, 9.00e-2, 9.38e-2, 8.53e-2, 9.06e-2,
            3.86e-2, 8.43e-2, 8.25e-2, 5.33e-2, 8.09e-2,
            8.67e-2, 8.11e-2, 1.02e-1
        ])
    }
}

for key, values in experimental.items():
    assert len(values["theta"]) == len(values["dsigma"]) == len(values["error"]), key
    assert np.all(values["error"] > 0), key

# ==========================================================
# 3. PHYSICAL QUANTITIES
# ==========================================================

def get_physics(A, Z, Elab):

    Ecm = Elab * A / (A + 1)

    mA = A * 931.494
    mu = mp_mass * mA / (mp_mass + mA)

    k = float(mp.sqrt(2 * mu * Ecm) / hbarc)

    eta = Z * e2 * mu / (hbarc**2 * k)

    return Ecm, mu, k, eta


# ==========================================================
# ==========================================================
# 4. LOAD CENTRAL AND SPIN-ORBIT S MATRICES
# ==========================================================

spin_data = np.genfromtxt(
    "S_matrix_spinorbit.csv",
    delimiter=",",
    names=True,
    dtype=None,
    encoding="utf-8"
)

# Optional central S matrix, used only by central_limit_test (an algebraic
# check of the amplitude formulas). If the file is absent, the test uses
# the spin-orbit S(l,+) values as input (the identity does not depend on them).
CENTRAL_FILE = "S_matrix_fine_l15.csv"
central_data = (
    np.genfromtxt(CENTRAL_FILE, delimiter=",", names=True)
    if os.path.exists(CENTRAL_FILE) else None
)

# Energy safeguard: the S matrix must have been computed at the energies of
# the cross-section data used below.
if "Elab_MeV" not in spin_data.dtype.names:
    raise SystemExit(
        "ERROR: S_matrix_spinorbit.csv has no Elab_MeV column (legacy file). "
        "Regenerate it with calculate_S_spinorbit.py."
    )
_expected = {p["A"]: p["Elab"] for p in nuclei.values()}
for _row in spin_data:
    _A = int(_row["A"])
    if abs(float(_row["Elab_MeV"]) - _expected[_A]) > 1e-9:
        raise SystemExit(
            f"ERROR: S_matrix_spinorbit.csv: A={_A} was computed at "
            f"{_row['Elab_MeV']} MeV but this script expects {_expected[_A]} MeV."
        )


# ==========================================================
# 5. COULOMB PHASE SHIFTS
# ==========================================================

def coulomb_phase(l, eta):

    z = mp.mpc(l + 1, eta)

    return float(mp.im(mp.loggamma(z)))


# ==========================================================
# ==========================================================
# 6. DIFFERENTIAL CROSS SECTION WITH SPIN-ORBIT
# ==========================================================

def calculate_dsigma_spinorbit(theta_deg, k, eta, S_plus, S_minus):

    theta = np.radians(theta_deg)
    x = np.cos(theta)

    sigma0 = coulomb_phase(0, eta)
    sin2 = np.sin(theta / 2.0)**2

    f_c = (
        -eta / (2.0 * k * sin2)
        * np.exp(2j * sigma0 - 1j * eta * np.log(sin2))
    )

    amplitude_A = f_c
    amplitude_B = 0.0j

    for l in sorted(S_plus):

        sigma_l = coulomb_phase(l, eta)
        phase = np.exp(2j * sigma_l)

        coeff = [0] * l + [1]
        P_l = np.polynomial.legendre.legval(x, coeff)

        derivative_coeff = np.polynomial.legendre.legder(coeff)
        P_l_derivative = np.polynomial.legendre.legval(
            x, derivative_coeff
        )

        P_l_1 = -np.sqrt(1.0 - x*x) * P_l_derivative

        Sp = S_plus[l]
        Sm = S_minus[l]

        amplitude_A += (
            phase
            * ((l + 1) * (Sp - 1.0) + l * (Sm - 1.0))
            * P_l
            / (2j * k)
        )

        amplitude_B += (
            phase * (Sp - Sm) * P_l_1 / (2j * k)
        )

    return (abs(amplitude_A)**2 + abs(amplitude_B)**2) * 10.0


def calculate_dsigma_central(theta_deg, k, eta, S_values):

    theta = np.radians(theta_deg)
    x = np.cos(theta)

    sigma0 = coulomb_phase(0, eta)
    sin2 = np.sin(theta / 2.0)**2

    f_c = (
        -eta / (2.0 * k * sin2)
        * np.exp(2j * sigma0 - 1j * eta * np.log(sin2))
    )

    f_n = 0.0j

    for l, S in S_values.items():

        sigma_l = coulomb_phase(l, eta)

        coeff = [0] * l + [1]
        P_l = np.polynomial.legendre.legval(x, coeff)

        f_n += (
            (2*l + 1)
            * np.exp(2j * sigma_l)
            * (S - 1.0)
            * P_l
        )

    f_n /= 2j * k

    return abs(f_c + f_n)**2 * 10.0


def extract_spin_channels(rows):

    S_plus = {}
    S_minus = {}

    for row in rows:
        l = int(row["l"])
        value = complex(row["ReS"], row["ImS"])

        if row["channel"] == "plus":
            S_plus[l] = value
        elif row["channel"] == "minus":
            S_minus[l] = value

    for l in S_plus:
        if l > 0 and l not in S_minus:
            raise ValueError(f"Missing minus channel for l={l}")

    if not S_plus:
        raise ValueError("No spin-orbit channels found")

    # For l=0, the minus channel has zero statistical weight.
    S_minus.setdefault(0, S_plus[0])

    return S_plus, S_minus


def central_limit_test(A, k, eta, S_plus):

    if central_data is None:
        print("NOTE: S_matrix_fine_l15.csv not found; the central-limit "
              "test uses the spin-orbit S(l,+) values as input.")
        S_central = dict(S_plus)
    else:
        rows = central_data[central_data["A"] == A]
        S_central = {
            int(row["l"]): complex(row["ReS"], row["ImS"])
            for row in rows
        }

    # Artificially impose S(l,+) = S(l,-) = S_central(l).
    S_equal = dict(S_central)

    angles = [25.0, 60.0, 120.0, 160.0]

    errors = []

    for angle in angles:

        result_spin = calculate_dsigma_spinorbit(
            angle, k, eta, S_equal, S_equal
        )

        result_central = calculate_dsigma_central(
            angle, k, eta, S_central
        )

        errors.append(abs(result_spin - result_central))

    max_error = max(errors)

    print(
        f"Central-limit test A={A}: "
        f"maximum absolute difference = {max_error:.6e} mb/sr"
    )

    if max_error > 1e-8:
        raise RuntimeError(
            f"Central-limit test FAILED for A={A}"
        )

    print("CENTRAL-LIMIT TEST: PASS")


# ==========================================================
# 7. SPIN-ORBIT CALCULATIONS AND COMPARISON WITH EXPERIMENT
# ==========================================================

Path("figures").mkdir(exist_ok=True)
Path("spinorbit_comparison").mkdir(exist_ok=True)

metrics_rows = []

for name, params in nuclei.items():

    A = params["A"]
    Z = params["Z"]
    Elab = params["Elab"]

    Ecm, mu, k, eta = get_physics(A, Z, Elab)

    rows = spin_data[spin_data["A"] == A]

    if len(rows) != 31:
        raise ValueError(
            f"{name}: expected 31 spin-orbit rows, found {len(rows)}"
        )

    S_plus, S_minus = extract_spin_channels(rows)

    if len(S_plus) != 16 or len(S_minus) != 16:
        raise ValueError(
            f"{name}: incomplete spin-orbit channels"
        )

    # Verify that the new formula reduces to the central formula.
    central_limit_test(A, k, eta, S_plus)

    theta_theory = np.linspace(2.0, 180.0, 500)

    dsigma_theory = np.array([
        calculate_dsigma_spinorbit(
            t, k, eta, S_plus, S_minus
        )
        for t in theta_theory
    ])

    theta_exp = experimental[name]["theta"]
    dsigma_exp = experimental[name]["dsigma"]
    stat_error = experimental[name]["error"]

    dsigma_theory_exp = np.array([
        calculate_dsigma_spinorbit(
            t, k, eta, S_plus, S_minus
        )
        for t in theta_exp
    ])

    residuals = dsigma_theory_exp - dsigma_exp

    rmse = np.sqrt(np.mean(residuals**2))
    mae = np.mean(np.abs(residuals))
    mape = np.mean(np.abs(residuals / dsigma_exp)) * 100.0

    log_rmse = np.sqrt(np.mean(
        (np.log10(dsigma_theory_exp) - np.log10(dsigma_exp))**2
    ))

    nrmse = rmse / np.mean(dsigma_exp) * 100.0

    chi2_stat = np.mean((residuals / stat_error)**2)
    chi2_10 = np.mean((residuals / (0.10 * dsigma_exp))**2)

    print("\n" + "=" * 65)
    print(f"SPIN-ORBIT COMPARISON: {name}")
    print("=" * 65)
    print(f"Number of experimental points = {len(theta_exp)}")
    print(f"RMSE       = {rmse:.6e} mb/sr")
    print(f"MAE        = {mae:.6e} mb/sr")
    print(f"MAPE       = {mape:.4f} %")
    print(f"NRMSE      = {nrmse:.4f} %")
    print(f"Log-RMSE   = {log_rmse:.6f}")
    print(f"Chi2/N (statistical errors) = {chi2_stat:.6e}")
    print(f"Chi2/N (10% errors)         = {chi2_10:.6e}")

    metrics_rows.append([
        A, len(theta_exp), rmse, mae, mape, nrmse,
        log_rmse, chi2_stat, chi2_10
    ])

    # Save theoretical values at the experimental angles.
    point_file = f"spinorbit_comparison/{name}_points.csv"

    np.savetxt(
        point_file,
        np.column_stack((
            theta_exp,
            dsigma_exp,
            stat_error,
            dsigma_theory_exp,
            residuals
        )),
        delimiter=",",
        header=(
            "theta_cm_deg,experimental_mb_sr,stat_error_mb_sr,"
            "spinorbit_theory_mb_sr,residual_mb_sr"
        ),
        comments="",
        fmt="%.10e"
    )

    # Plot.
    plt.figure(figsize=(9, 6))

    plt.semilogy(
        theta_theory,
        dsigma_theory,
        linewidth=2,
        label="Numerov - central + spin-orbit"
    )

    plt.errorbar(
        theta_exp,
        dsigma_exp,
        yerr=stat_error,
        fmt="o",
        markersize=4,
        capsize=2,
        label="Experimental data - NASA 1968"
    )

    plt.xlabel(r"Center-of-mass angle $\theta_{cm}$ (degrees)")
    plt.ylabel(r"$d\sigma/d\Omega$ (mb/sr)")

    plt.title(
        f"Spin-orbit proton scattering on {name}\\n"
        f"Elab = {Elab:.2f} MeV"
    )

    plt.xlim(0, 180)
    plt.ylim(bottom=1e-2)
    plt.grid(True, which="both", alpha=0.3)
    plt.legend()
    plt.tight_layout()

    output = f"figures/spinorbit_comparison_{name}.png"
    plt.savefig(output, dpi=300)
    plt.close()

    print(f"Ecm = {Ecm:.6f} MeV")
    print(f"k   = {k:.8f} fm^-1")
    print(f"eta = {eta:.8f}")
    print(f"Figure saved: {output}")
    print(f"Point data saved: {point_file}")
    # ADDITIONAL FIGURE: DCS / RUTHERFORD
    theta_exp_rad = np.radians(theta_exp)
    theta_theory_rad = np.radians(theta_theory)

    sigma_R_exp = 10.0 * (eta / (2.0*k*np.sin(theta_exp_rad/2.0)**2))**2
    sigma_R_theory = 10.0 * (eta / (2.0*k*np.sin(theta_theory_rad/2.0)**2))**2

    ratio_exp = dsigma_exp / sigma_R_exp
    ratio_error = stat_error / sigma_R_exp
    ratio_theory = dsigma_theory / sigma_R_theory

    fig_ratio, ax_ratio = plt.subplots(figsize=(8, 6))
    ax_ratio.errorbar(
        theta_exp, ratio_exp, yerr=ratio_error,
        fmt="o", color="black", capsize=3,
        label="Experimental data"
    )
    ax_ratio.plot(
        theta_theory, ratio_theory, "r-",
        linewidth=1.8, label="Spin-orbit calculation"
    )
    ax_ratio.set_yscale("log")
    ax_ratio.set_xlabel("Scattering angle (deg)")
    ax_ratio.set_ylabel(r"$(d\sigma/d\Omega)/(d\sigma/d\Omega)_R$")
    ax_ratio.set_title(f"{name}: Rutherford-normalized cross section")
    ax_ratio.grid(True, which="both", alpha=0.3)
    ax_ratio.legend()
    fig_ratio.tight_layout()

    ratio_output = f"figures/ratio_rutherford_spinorbit_{name}.png"
    fig_ratio.savefig(ratio_output, dpi=300)
    plt.close(fig_ratio)
    print(f"Rutherford ratio figure saved: {ratio_output}")



metrics_header = (
    "A,N_points,RMSE_mb_sr,MAE_mb_sr,"
    "MAPE_percent,NRMSE_percent,Log_RMSE,"
    "Chi2N_statistical_errors,Chi2N_10_percent_errors"
)

np.savetxt(
    "spinorbit_comparison_metrics.csv",
    np.array(metrics_rows),
    delimiter=",",
    header=metrics_header,
    comments="",
    fmt="%.10e"
)

print("\nSaved: spinorbit_comparison_metrics.csv")
print("SPIN-ORBIT COMPARISON COMPLETED")
