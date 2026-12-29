import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# --------------------------------------------------
# Paths
# --------------------------------------------------
HERE = Path(__file__).resolve().parent
BASE = HERE  # central comparison and S matrix are in this same folder
OUT = HERE / "final_results"
OUT.mkdir(exist_ok=True)

central = pd.read_csv(BASE / "polarization_central_comparison.csv")
spin = pd.read_csv(HERE / "polarization_comparison.csv")

central_s = pd.read_csv(BASE / "S_matrix_central.csv")
spin_s = pd.read_csv(HERE / "S_matrix_spinorbit.csv")

# --------------------------------------------------
# Validate experimental data
# --------------------------------------------------
for A in [14, 16]:
    c = central[central.A == A].sort_values("theta_deg")
    s = spin[spin.A == A].sort_values("theta_deg")

    assert len(c) == len(s), f"Point count mismatch for A={A}"
    assert np.allclose(c.theta_deg, s.theta_deg), f"Angle mismatch for A={A}"
    assert np.allclose(c.P_experiment, s.P_experiment), f"Data mismatch for A={A}"

# --------------------------------------------------
# Metrics and tables
# --------------------------------------------------
metrics = []
cross_sections = []
combined = []

for A in [14, 16]:
    c = central[central.A == A].sort_values("theta_deg").copy()
    s = spin[spin.A == A].sort_values("theta_deg").copy()

    exp = c.P_experiment.to_numpy()
    pc = c.P_calculated.to_numpy()
    ps = s.P_calculated.to_numpy()

    mae_c = np.mean(np.abs(exp - pc))
    rmse_c = np.sqrt(np.mean((exp - pc)**2))
    mae_s = np.mean(np.abs(exp - ps))
    rmse_s = np.sqrt(np.mean((exp - ps)**2))

    improvement = 100.0 * (mae_c - mae_s) / mae_c

    metrics.append({
        "A": A,
        "N_points": len(exp),
        "MAE_central": mae_c,
        "RMSE_central": rmse_c,
        "MAE_central_SO": mae_s,
        "RMSE_central_SO": rmse_s,
        "MAE_improvement_percent": improvement
    })

    sig_c = central_s.loc[
        central_s.A == A, "sigma_contribution"
    ].sum()

    sig_s = spin_s.loc[
        spin_s.A == A, "sigma_contribution"
    ].sum()

    cross_sections.append({
        "A": A,
        "sigma_central_fm2": sig_c,
        "sigma_central_mb": 10 * sig_c,
        "sigma_central_SO_fm2": sig_s,
        "sigma_central_SO_mb": 10 * sig_s
    })

    combined.append(pd.DataFrame({
        "A": A,
        "theta_deg": c.theta_deg.to_numpy(),
        "P_experiment": exp,
        "P_central": pc,
        "P_central_SO": ps,
        "residual_central": exp - pc,
        "residual_central_SO": exp - ps
    }))

metrics_df = pd.DataFrame(metrics)
sigma_df = pd.DataFrame(cross_sections)
points_df = pd.concat(combined, ignore_index=True)

metrics_df.to_csv(OUT / "polarization_metrics.csv", index=False)
sigma_df.to_csv(OUT / "reaction_cross_sections.csv", index=False)
points_df.to_csv(OUT / "all_polarization_points.csv", index=False)

# --------------------------------------------------
# Plot style
# --------------------------------------------------
plt.rcParams.update({
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "legend.fontsize": 9,
    "figure.dpi": 150,
    "savefig.dpi": 300
})

# --------------------------------------------------
# Polarization and residual plots
# --------------------------------------------------
for A in [14, 16]:
    d = points_df[points_df.A == A].sort_values("theta_deg")
    theta = d.theta_deg.to_numpy()

    fig, axes = plt.subplots(
        2, 1, figsize=(8, 8),
        sharex=True,
        gridspec_kw={"height_ratios": [2, 1]}
    )

    ax = axes[0]
    ax.axhline(0, color="gray", linewidth=0.8)
    ax.scatter(
        theta, d.P_experiment,
        marker="o", facecolors="none", edgecolors="black",
        label="Experiment", zorder=3
    )
    ax.plot(
        theta, d.P_central,
        linestyle="--", marker="s",
        label="Central-only"
    )
    ax.plot(
        theta, d.P_central_SO,
        linestyle="-", marker="^",
        label="Central + spin-orbit"
    )

    ax.set_ylabel("Polarization P")
    ax.set_title(
        rf"Proton elastic scattering from $^{{{A}}}$"
        + ("N" if A == 14 else "O")
    )
    ax.grid(True, alpha=0.3)
    ax.legend()

    ax = axes[1]
    ax.axhline(0, color="black", linewidth=0.8)
    ax.plot(
        theta, d.residual_central,
        linestyle="--", marker="s",
        label="Central-only residual"
    )
    ax.plot(
        theta, d.residual_central_SO,
        linestyle="-", marker="^",
        label="Central + SO residual"
    )
    ax.set_xlabel(r"Scattering angle $\theta_{\rm c.m.}$ (degrees)")
    ax.set_ylabel("Experiment - theory")
    ax.grid(True, alpha=0.3)
    ax.legend()

    fig.tight_layout()
    fig.savefig(OUT / f"polarization_{A}.png", bbox_inches="tight")
    fig.savefig(OUT / f"polarization_{A}.pdf", bbox_inches="tight")
    plt.close(fig)

# --------------------------------------------------
# Summary metric plot
# --------------------------------------------------
fig, ax = plt.subplots(figsize=(7, 4.5))
x = np.arange(2)
width = 0.34

ax.bar(
    x - width/2,
    metrics_df.MAE_central,
    width,
    label="Central-only"
)
ax.bar(
    x + width/2,
    metrics_df.MAE_central_SO,
    width,
    label="Central + spin-orbit"
)

ax.set_xticks(x)
ax.set_xticklabels([r"$^{14}$N", r"$^{16}$O"])
ax.set_ylabel("Mean absolute error (MAE)")
ax.set_title("Polarization description: central vs spin-orbit")
ax.grid(axis="y", alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "MAE_comparison.png", bbox_inches="tight")
fig.savefig(OUT / "MAE_comparison.pdf", bbox_inches="tight")
plt.close(fig)

# --------------------------------------------------
# Text summary
# --------------------------------------------------
with open(OUT / "README_results.txt", "w", encoding="utf-8") as f:
    f.write("FINAL NUMERICAL RESULTS\n")
    f.write("=======================\n\n")
    f.write("Numerical settings:\n")
    f.write("dr = 0.003125 fm\n")
    f.write("lmax = 15\n")
    f.write("nmax = 6400\n")
    f.write("matching radius = 19 fm\n\n")
    f.write("Polarization metrics:\n")
    f.write(metrics_df.to_string(index=False))
    f.write("\n\nReaction cross sections:\n")
    f.write(sigma_df.to_string(index=False))
    f.write("\n\n")
    f.write(
        "Residual definition: experimental polarization minus "
        "calculated polarization.\n"
    )
    f.write(
        "No experimental uncertainties or chi-square values "
        "were assumed.\n"
    )

print("\nFINAL RESULTS CREATED IN:", OUT.resolve())
print("\nPOLARIZATION METRICS")
print(metrics_df.to_string(index=False))
print("\nREACTION CROSS SECTIONS")
print(sigma_df.to_string(index=False))
print("\nFILES:")
for p in sorted(OUT.iterdir()):
    print(p.name)
