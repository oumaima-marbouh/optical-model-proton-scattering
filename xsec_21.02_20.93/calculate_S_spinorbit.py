import numpy as np
import mpmath as mp
import csv

mp.mp.dps = 30

# ==================================================
# PHYSICAL CONSTANTS
# ==================================================

hbarc = 197.327
e2 = 1.439964
mp_mass = 938.272

# ==================================================
# NUMERICAL SETTINGS
# ==================================================

target_r = 19.0
l_values = range(16)

nuclei = [
    ("14N", 14, 7, 21.02),
    ("16O", 16, 8, 20.93)
]


def get_physics(A, Z, Elab):

    Ecm = Elab * A / (A + 1)

    mA = A * 931.494
    mu = mp_mass * mA / (mp_mass + mA)

    k = mp.sqrt(2 * mu * Ecm) / hbarc

    eta = Z * e2 * mu / (hbarc**2 * k)

    return Ecm, mu, k, eta


def logarithmic_derivative(filename):

    data = np.loadtxt(filename, comments="#")

    if data.ndim != 2 or data.shape[1] != 4 or data.shape[0] < 5:
        raise ValueError(
            f"Invalid data dimensions in {filename}: {data.shape}"
        )

    if not np.isfinite(data).all():
        raise ValueError(f"NaN or Inf in {filename}")

    r = data[:, 0]

    if not np.all(np.diff(r) > 0):
        raise ValueError(f"Radius is not strictly increasing: {filename}")

    u = data[:, 1] + 1j * data[:, 2]

    i = np.argmin(np.abs(r - target_r))

    if i < 2 or i >= len(r) - 2:
        raise ValueError("Matching point too close to boundary")

    h = r[i + 1] - r[i]

    if not np.allclose(np.diff(r), h, rtol=1e-8, atol=1e-10):
        raise ValueError(f"Nonuniform grid in {filename}")

    if abs(u[i]) < 1e-14:
        raise ValueError(f"Wave function near zero: {filename}")

    du = (
        u[i-2] - 8*u[i-1]
        + 8*u[i+1] - u[i+2]
    ) / (12*h)

    return r[i], du/u[i]


def calculate_S(L, l, r, k, eta):

    rho = k*r

    F = mp.coulombf(l, eta, rho)
    G = mp.coulombg(l, eta, rho)

    dF = mp.diff(
        lambda x: mp.coulombf(l, eta, x), rho
    )

    dG = mp.diff(
        lambda x: mp.coulombg(l, eta, x), rho
    )

    H_minus = G - 1j*F
    H_plus = G + 1j*F

    dH_minus = k*(dG - 1j*dF)
    dH_plus = k*(dG + 1j*dF)

    denominator = dH_plus - L*H_plus

    if abs(denominator) < mp.mpf("1e-30"):
        raise ZeroDivisionError(
            f"Matching denominator near zero, l={l}"
        )

    S = (dH_minus - L*H_minus)/denominator

    return complex(S)


# ==================================================
# SPIN-ORBIT S-MATRIX
# ==================================================

all_results = []

for name, A, Z, Elab in nuclei:

    Ecm, mu, k, eta = get_physics(A, Z, Elab)

    kf = float(k)

    print("\n" + "="*100)
    print(f"NUCLEUS: {name}")
    print("="*100)

    print(f"Elab = {Elab:.4f} MeV")
    print(f"Ecm  = {float(Ecm):.8f} MeV")
    print(f"k    = {kf:.8f} fm^-1")
    print(f"eta  = {float(eta):.8f}")
    print(f"Matching radius = {target_r:.2f} fm")

    sigma_total = 0.0
    max_absS = 0.0
    violations = []

    print(
        "\n l  channel    j"
        "          Re(S)          Im(S)"
        "          |S|       Pabs(%)"
        "       sigma(fm2)"
    )
    print("-"*100)

    for l in l_values:

        channels = [
            ("plus", l + 0.5, l + 1)
        ]

        if l >= 1:
            channels.append(
                ("minus", l - 0.5, l)
            )

        for channel, j, weight in channels:

            filename = (
                f"spin_wave_{name}_l{l:02d}_{channel}.dat"
            )

            r, L = logarithmic_derivative(filename)

            S = calculate_S(L, l, r, k, eta)

            absS = abs(S)
            Pabs = 1.0 - absS**2

            contribution = (
                np.pi/kf**2 * weight * Pabs
            )

            sigma_total += contribution
            max_absS = max(max_absS, absS)

            if absS > 1.00001:
                violations.append((l, channel, absS))

            print(
                f"{l:2d}  {channel:6s} "
                f"{j:5.1f} "
                f"{S.real:14.9f} "
                f"{S.imag:14.9f} "
                f"{absS:12.9f} "
                f"{100*Pabs:12.6f} "
                f"{contribution:16.9f}"
            )

            all_results.append([
                A, l, channel, j,
                S.real, S.imag, absS, Pabs,
                contribution, Elab
            ])

    print("-"*100)
    print(f"Maximum |S_lj| = {max_absS:.9f}")
    print(f"sigma_R = {sigma_total:.8f} fm^2")
    print(f"sigma_R = {10*sigma_total:.8f} mb")

    if violations:
        print("ABSORPTION CHECK: FAIL")
        for item in violations:
            print("WARNING:", item)
    else:
        print("ABSORPTION CHECK: PASS")


# ==================================================
# SAVE CSV
# ==================================================

header = [
    "A", "l", "channel", "j",
    "ReS", "ImS", "AbsS", "Pabs",
    "sigma_contribution", "Elab_MeV"
]

with open(
    "S_matrix_spinorbit.csv",
    "w",
    newline=""
) as file:

    writer = csv.writer(file)
    writer.writerow(header)
    writer.writerows(all_results)

print("\nResults saved in S_matrix_spinorbit.csv")
print("SPIN-ORBIT CALCULATION COMPLETED")
