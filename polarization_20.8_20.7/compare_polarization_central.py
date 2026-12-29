import csv
import numpy as np
from scipy.special import loggamma
from numpy.polynomial.legendre import legval, legder

HBARC = 197.327
E2 = 1.439964
MP = 938.272
TARGET_MASS_UNIT = 931.494

SYSTEMS = {
    14: {"Z": 7, "Elab": 20.8},
    16: {"Z": 8, "Elab": 20.7},
}

N14_P = [
    (40.1,-.367),(47.8,-.464),(55.8,-.105),
    (63.7,.187),(71.4,.245),(79.1,.197),
    (86.7,.173),(94.2,.152),(101.8,-.059),
    (109.1,.007),(116.4,-.077),(123.7,.321),
    (130.8,.589),(138.0,.773),(145.1,.872),
    (152.2,.791),(159.1,.581),(166.1,.506)
]

O16_P = [
    (39.70,-.441),(47.30,-.531),(55.30,.034),
    (58.05,.002),(63.10,.023),(70.92,-.183),
    (73.48,-.121),(78.58,-.371),(86.1,-.307),
    (88.69,-.288),(93.70,-.424),(101.1,-.502),
    (103.65,-.452),(108.58,-.434),(115.8,-.344),
    (118.37,-.170),(123.22,.062),(130.3,.344),
    (132.86,.460),(137.44,.590),(144.7,.700),
    (151.90,.858),(158.9,.751),(165.82,.498)
]

def _check_energy_tag(row, A, filename):
    """Stop if the S-matrix file was not computed at the energy expected by this script."""
    tag = row.get("Elab_MeV")
    if tag in (None, ""):
        raise SystemExit(
            f"ERROR: {filename} has no Elab_MeV column (legacy file). "
            "Regenerate it or run tag_smatrix_energy.py."
        )
    if abs(float(tag) - SYSTEMS[A]["Elab"]) > 1e-9:
        raise SystemExit(
            f"ERROR: {filename}: A={A} was computed at {tag} MeV but this "
            f"script expects {SYSTEMS[A]['Elab']} MeV."
        )


def read_smatrix(filename="S_matrix_central.csv"):
    result = {}
    with open(filename, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            A = int(row["A"])
            _check_energy_tag(row, A, filename)
            l = int(row["l"])
            ch = row["channel"].strip().lower()
            result[(A, l, ch)] = complex(
                float(row["ReS"]), float(row["ImS"])
            )
    return result

def get_physics(A):
    p = SYSTEMS[A]
    mA = A * TARGET_MASS_UNIT
    mu = MP * mA / (MP + mA)
    Ecm = p["Elab"] * A / (A + 1.0)
    k = np.sqrt(2.0 * mu * Ecm) / HBARC
    eta = p["Z"] * E2 * mu / (HBARC**2 * k)
    return mu, Ecm, k, eta

def coulomb_phase(l, eta):
    return np.imag(loggamma(l + 1 + 1j * eta))

def amplitudes(A, theta, smatrix):
    _, _, k, eta = get_physics(A)
    rad = np.radians(theta)
    x = np.cos(rad)
    st = np.sin(rad)
    sin2 = np.sin(rad / 2.0)**2

    sigma0 = coulomb_phase(0, eta)
    fc = (
        -eta / (2.0 * k * sin2)
        * np.exp(2j*sigma0 - 1j*eta*np.log(sin2))
    )

    amp_A = fc
    amp_B = 0j

    for l in range(16):
        Sp = smatrix[(A, l, "plus")]
        Sm = 1.0 + 0j if l == 0 else smatrix[(A, l, "minus")]

        coeff = np.zeros(l + 1)
        coeff[l] = 1.0
        Pl = legval(x, coeff)
        dPl = legval(x, legder(coeff))
        phase = np.exp(2j*coulomb_phase(l, eta))

        amp_A += (
            phase * ((l+1)*(Sp-1.0) + l*(Sm-1.0))
            * Pl / (2j*k)
        )
        amp_B += (
            phase * (Sp-Sm) * st * dPl / (2j*k)
        )

    return amp_A, amp_B

def polarization(A, theta, smatrix):
    a, b = amplitudes(A, theta, smatrix)
    den = abs(a)**2 + abs(b)**2
    if den == 0:
        return 0.0
    return 2.0*np.imag(a*np.conjugate(b))/den

def main():
    smatrix = read_smatrix()

    print("POLARIZATION COMPARISON")
    print("S-matrix file: S_matrix_central.csv (polarization_energy)")
    print("Kinematics: exact target mass, same as S-matrix extractor")

    all_rows = []

    for A, data in ((14, N14_P), (16, O16_P)):
        mu, Ecm, k, eta = get_physics(A)
        print("\n" + "="*68)
        print(f"{A} nucleus: Elab={SYSTEMS[A]['Elab']:.3f} MeV")
        print(f"mu={mu:.8f} MeV, Ecm={Ecm:.8f} MeV")
        print(f"k={k:.8f} fm^-1, eta={eta:.8f}")
        print(f"Experimental polarization points: {len(data)}")

        residual_plus = []
        residual_minus = []

        for theta, pexp in data:
            pcalc = polarization(A, theta, smatrix)
            residual_plus.append(pcalc - pexp)
            residual_minus.append(-pcalc - pexp)
            all_rows.append({
                "A": A,
                "theta_deg": theta,
                "P_experiment": pexp,
                "P_calculated": pcalc,
                "P_calculated_opposite_sign": -pcalc,
                "residual_P": pcalc - pexp,
                "residual_minus_P": -pcalc - pexp,
            })

        rp = np.asarray(residual_plus)
        rm = np.asarray(residual_minus)

        print("\nSign convention diagnostics (NOT a fitted sign):")
        print(f"  +P: MAE={np.mean(np.abs(rp)):.6f}, "
              f"RMSE={np.sqrt(np.mean(rp**2)):.6f}")
        print(f"  -P: MAE={np.mean(np.abs(rm)):.6f}, "
              f"RMSE={np.sqrt(np.mean(rm**2)):.6f}")

    with open("polarization_central_comparison.csv", "w",
              newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(all_rows[0]))
        writer.writeheader()
        writer.writerows(all_rows)

    print("\nSaved: polarization_central_comparison.csv")
    print("No experimental uncertainties or chi-square were assumed.")

if __name__ == "__main__":
    main()
