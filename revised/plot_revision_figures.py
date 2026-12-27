"""
Publication-grade Supplementary Figures for Reviewer 2 Major Comment 4 & Reviewer 1 Fit Metrics.
Reads only CSV outputs inside V2/revised/ and ../PSSP7_ZT145.xlsx (read-only).
Writes all figures inside V2/revised/.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REV_DIR = Path(__file__).resolve().parent
DATA_XLSX = REV_DIR.parent / "PSSP7_ZT145.xlsx"

# Styling
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

MODEL_ORDER = ["HighMOI", "Resistance", "Adsorption", "Eclipse", "Combined"]
MODEL_NAMES = {
    "HighMOI": "High-MOI",
    "Adsorption": "Adsorption",
    "Resistance": "Resistance",
    "Eclipse": "Eclipse–lysis",
    "Combined": "Combined",
}
MODEL_COLORS = {
    "HighMOI": "#7f7f7f",
    "Adsorption": "#2ca02c",
    "Resistance": "#9467bd",
    "Eclipse": "#ff7f0e",
    "Combined": "#1f77b4",
}

# Load CSVs
conv_df = pd.read_csv(REV_DIR / "convergence_30k_curves.csv")
rep_df = pd.read_csv(REV_DIR / "repeats_5x10k_summary.csv")
s2_df = pd.read_csv(REV_DIR / "Supplementary_Table_S2_model_comparison.csv")
traj_df = pd.read_csv(REV_DIR / "optimized_trajectories.csv")

# Load observations (read-only)
host_obs = pd.read_excel(DATA_XLSX, sheet_name="Host")
host_obs.columns = ["time", "rep1", "rep2"]
host_obs["mean"] = 0.5 * (host_obs["rep1"] + host_obs["rep2"])

virus_obs = pd.read_excel(DATA_XLSX, sheet_name="Virus")
virus_obs.columns = ["time", "rep1", "rep2"]
virus_obs["mean"] = 0.5 * (virus_obs["rep1"] + virus_obs["rep2"])

# ==============================================================================
# Figure S1 (Sampling convergence + 5x10k repeats + Optimization & Bounds comparison)
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), gridspec_kw={"width_ratios": [1.25, 0.9, 1.35]})

# Panel A: 1k -> 30k convergence curve
ax = axes[0]
for m in MODEL_ORDER:
    sub = conv_df[conv_df["Model"] == m].sort_values("N_draws")
    ax.plot(sub["N_draws"] / 1000.0, sub["Best_Total_Score"],
            label=MODEL_NAMES[m], color=MODEL_COLORS[m], lw=2.0)
ax.axvline(10.0, color="black", ls="--", lw=1.1, alpha=0.75)
ax.text(10.5, 0.71, "Original\n10,000 draws", fontsize=7.8, va="top", ha="left")
ax.set_xlabel("Random parameter draws (×1,000)")
ax.set_ylabel("Cumulative best total score (NRMSE)")
ax.set_title("A. Sampling convergence (original bounds)", fontweight="bold", loc="left")
ax.set_xlim(0, 30.5)
ax.set_ylim(0.05, 0.85)
ax.grid(alpha=0.25, ls=":")
ax.legend(frameon=False, loc="center right")

# Panel B: 5 independent repeats of 10,000 draws
ax = axes[1]
x_pos = np.arange(len(MODEL_ORDER))
for i, m in enumerate(MODEL_ORDER):
    vals = rep_df[rep_df["Model"] == m]["Best_Total_Score"].values
    jitter = np.linspace(-0.14, 0.14, len(vals))
    ax.scatter(np.full_like(vals, i, dtype=float) + jitter, vals,
               color=MODEL_COLORS[m], s=36, alpha=0.85, zorder=3, edgecolors="white", lw=0.4)
    ax.errorbar(i, np.mean(vals), yerr=np.std(vals, ddof=1),
                fmt="_", color="black", markersize=11, elinewidth=1.4, capsize=3.5, zorder=4)
ax.set_xticks(x_pos)
ax.set_xticklabels([MODEL_NAMES[m] for m in MODEL_ORDER], rotation=22, ha="right")
ax.set_ylabel("Best total score (5 × 10,000 draws)")
ax.set_title("B. Repeatability across 5 seeds", fontweight="bold", loc="left")
ax.set_ylim(0.05, 0.85)
ax.grid(axis="y", alpha=0.25, ls=":")

# Panel C: Comparison across Original 10k, 30k, Original Opt, Ext3A Opt, Ext3B Opt
ax = axes[2]
cond_list = [
    ("Original_10k", "Orig 10k", "#b0c4de"),
    ("Original_30k", "Orig 30k", "#6495ed"),
    ("Original_Optimized", "Orig Opt", "#1f77b4"),
    ("Ext3A_Mech_Optimized", "Ext3A Opt", "#ff7f0e"),
    ("Ext3B_All_Optimized", "Ext3B Opt", "#d62728"),
]
n_c = len(cond_list)
width = 0.15
for ci, (ckey, clabel, ccol) in enumerate(cond_list):
    scores = []
    for m in MODEL_ORDER:
        row = s2_df[(s2_df["Model"] == m) & (s2_df["Condition"] == ckey)]
        scores.append(row["Total_Score"].values[0] if len(row) else np.nan)
    offset = (ci - (n_c - 1) / 2.0) * width
    ax.bar(x_pos + offset, scores, width=width, label=clabel, color=ccol, edgecolor="white", lw=0.4)

ax.set_xticks(x_pos)
ax.set_xticklabels([MODEL_NAMES[m] for m in MODEL_ORDER], rotation=22, ha="right")
ax.set_ylabel("Best total score (NRMSE; lower is better)")
ax.set_title("C. Random sampling vs. formal optimization", fontweight="bold", loc="left")
ax.set_ylim(0.0, 0.85)
ax.grid(axis="y", alpha=0.25, ls=":")
ax.legend(frameon=False, ncol=2, loc="upper right", fontsize=7.5)

plt.tight_layout()
fig.savefig(REV_DIR / "Supplementary_Fig_Convergence_and_Optimization.png", dpi=300, bbox_inches="tight")
fig.savefig(REV_DIR / "Supplementary_Fig_Convergence_and_Optimization.pdf", bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# Figure S2 (Optimized trajectories vs. observations across all 5 models)
# ==============================================================================
fig, axes = plt.subplots(2, 5, figsize=(15.5, 5.6), sharex=True)
cond_styles = [
    ("Original_10k", "Orig 10k best", "#7f7f7f", "--", 1.3),
    ("Original_Optimized", "Orig bounds Opt", "#1f77b4", "-", 1.9),
    ("Ext3A_Mech_Optimized", "Ext3A (Mech) Opt", "#ff7f0e", "-", 1.8),
    ("Ext3B_All_Optimized", "Ext3B (All) Opt", "#d62728", ":", 1.8),
]

for col, m in enumerate(MODEL_ORDER):
    # Top row: Host
    ax_h = axes[0, col]
    for ckey, clab, ccol, cls, clw in cond_styles:
        sub = traj_df[(traj_df["Model"] == m) & (traj_df["Condition"] == ckey)]
        if len(sub):
            ax_h.plot(sub["time_h"], sub["host_total"] / 1e8,
                      label=clab, color=ccol, ls=cls, lw=clw)
    ax_h.scatter(host_obs["time"], host_obs["mean"] / 1e8,
                 color="black", s=24, zorder=5, label="Observed" if col == 0 else None)
    ax_h.set_title(MODEL_NAMES[m], fontweight="bold")
    if col == 0:
        ax_h.set_ylabel("Host abundance\n(×10⁸ cells mL⁻¹)")
    ax_h.set_ylim(0, 3.2)
    ax_h.grid(alpha=0.2, ls=":")

    # Bottom row: Virus (log10)
    ax_v = axes[1, col]
    for ckey, clab, ccol, cls, clw in cond_styles:
        sub = traj_df[(traj_df["Model"] == m) & (traj_df["Condition"] == ckey)]
        if len(sub):
            ax_v.plot(sub["time_h"], np.maximum(sub["virus"], 1.0),
                      label=clab, color=ccol, ls=cls, lw=clw)
    ax_v.scatter(virus_obs["time"], virus_obs["mean"],
                 color="black", s=16, zorder=5)
    ax_v.set_yscale("log")
    ax_v.set_xlabel("Culture time (h)")
    if col == 0:
        ax_v.set_ylabel("Extracellular phage\n(gene copies mL⁻¹)")
    ax_v.set_ylim(1e6, 5e10)
    ax_v.grid(alpha=0.2, ls=":")

handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 1.02))
plt.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(REV_DIR / "Supplementary_Fig_Optimized_Trajectories.png", dpi=300, bbox_inches="tight")
fig.savefig(REV_DIR / "Supplementary_Fig_Optimized_Trajectories.pdf", bbox_inches="tight")
plt.close(fig)

print("Saved Supplementary Figures to:", REV_DIR)
