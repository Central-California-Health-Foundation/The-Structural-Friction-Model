#!/usr/bin/env python3
"""Figures for the v2 manuscript. Requires matplotlib, geopandas, numpy."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import geopandas as gpd
from matplotlib.colors import Normalize
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib
analysis = importlib.import_module("01_analysis")

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

wide, places, ces, maps, panel = analysis.load()
m, s20, s24, delta_df, pca_info, anchor = analysis.prepare(wide, places, ces, maps, panel)
m["checkup_crudeprev"] = pd.to_numeric(m["checkup_crudeprev"], errors="coerce")

# ---------- Figure 1: illustrative ICAM elasticity and dispersion ----------
b0 = np.log(0.7 / 0.3)
b1, b2, b3 = 1.0, 0.5, 0.5
tc = np.linspace(0, 2.0, 201)
rng = np.random.default_rng(20261218)
v = rng.normal(0, 1, 50000)
p0 = expit(b0 - b2 * tc)
mean_p = np.array([np.mean(expit(b0 + b1 * v - b2 * t - b3 * v * t)) for t in tc])
sd_p = np.array([np.std(expit(b0 + b1 * v - b2 * t - b3 * v * t), ddof=1) for t in tc])
mean_me = np.array([np.mean(expit(b0 + b1 * v - b2 * t - b3 * v * t) * (1 - expit(b0 + b1 * v - b2 * t - b3 * v * t))) * (b1 - b3 * t) for t in tc])
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
axes[0].plot(tc, mean_me, color="#1d4f91", lw=2.2)
axes[0].axvline(b1 / b3, color="#777777", ls="--", lw=1)
axes[0].axhline(0, color="#777777", lw=1)
axes[0].set_xlabel("Transaction-cost exposure TC (standardized units)")
axes[0].set_ylabel("Mean marginal effect of latent V on P(adherence)")
axes[0].set_title("A. Slope attenuation")
axes[0].annotate("TC* = β1/β3", xy=(b1/b3, 0), xytext=(1.58, 0.14), fontsize=9,
                 color="#555555", arrowprops=dict(arrowstyle="->", color="#777777", lw=0.8))
axes[0].set_xlim(0, 2)
axes[1].plot(tc, sd_p, color="#b23a2a", lw=2.2)
axes[1].axvline(b1 / b3, color="#777777", ls="--", lw=1)
# Mean predicted prevalence crosses 0.50 below TC*, where P(1-P) peaks.
cross = float(np.interp(0.5, mean_p[::-1], tc[::-1]))
axes[1].axvline(cross, color="#2a7f62", ls=":", lw=1.2)
axes[1].annotate(f"mean P(A) = 0.50\nTC ≈ {cross:.2f}", xy=(cross, 0.05), xytext=(0.02, 0.09),
                 fontsize=8, color="#2a7f62")
axes[1].set_xlabel("Transaction-cost exposure TC (standardized units)")
axes[1].set_ylabel("SD of P(adherence) across latent V")
axes[1].set_title("B. Distributional dispersion")
axes[1].set_xlim(0, 2)
for ax in axes:
    ax.grid(alpha=.18)
fig.suptitle("Illustrative ICAM: β0 = logit(0.70), β1 = 1.0, β2 = 0.5, β3 = 0.5; V ~ N(0,1)", fontsize=10, y=1.03)
fig.savefig(OUT / "fig1_icam_concept.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 2: TCI and ΔTCI maps ----------
g = gpd.read_file(analysis.TRACT_SHP)
g["GeoID"] = g["GeoID"].astype(str).str.zfill(11)
g = g.set_index("GeoID")
mg = g.join(m)
fig, axes = plt.subplots(1, 2, figsize=(14, 7.2))
# symmetric color limits preserve direction and make panels comparable
lim = max(abs(mg["tci_anchor"].min()), abs(mg["tci_anchor"].max()))
mg.plot(column="tci_anchor", ax=axes[0], cmap="RdBu_r", vmin=-lim, vmax=lim, legend=False,
        edgecolor="white", linewidth=0.35)
sm = plt.cm.ScalarMappable(norm=Normalize(vmin=-lim, vmax=lim), cmap="RdBu_r")
fig.colorbar(sm, ax=axes[0], fraction=0.05, pad=0.02, label="2020-anchored TCI (z-sum)")
axes[0].set_title("A. TCI 2024")
axes[0].set_axis_off()
lim2 = max(abs(mg["delta_tci_anchor"].min()), abs(mg["delta_tci_anchor"].max()))
mg.plot(column="delta_tci_anchor", ax=axes[1], cmap="RdBu_r", vmin=-lim2, vmax=lim2, legend=False,
        edgecolor="white", linewidth=0.35, missing_kwds={"color": "#d9d9d9", "edgecolor": "#999999"})
sm2 = plt.cm.ScalarMappable(norm=Normalize(vmin=-lim2, vmax=lim2), cmap="RdBu_r")
fig.colorbar(sm2, ax=axes[1], fraction=0.05, pad=0.02, label="ΔTCI, 2020→2024 (anchored z-sum difference)")
axes[1].set_title("B. ΔTCI 2020→2024")
axes[1].set_axis_off()
for ax in axes:
    out = mg.loc["06019003401"]
    ax.annotate("06019003401", xy=(out.geometry.centroid.x, out.geometry.centroid.y),
                xytext=(out.geometry.centroid.x + 12000, out.geometry.centroid.y + 16000),
                fontsize=8, arrowprops=dict(arrowstyle="-", color="black", lw=0.8),
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#666666", alpha=0.85))
    ax.plot(*out.geometry.exterior.xy, color="black", lw=1.1)
fig.suptitle("Fresno city census tracts, 2020 boundaries (136 tracts)", fontsize=10)
fig.subplots_adjust(top=0.90, bottom=0.02, left=0.02, right=0.98, wspace=0.05)
fig.savefig(OUT / "fig2_tci_maps.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 3: variance slope by outcome ----------
out = pd.read_csv(ROOT / "outputs" / "table_outcomes.csv")
order = ["PLACES routine checkup", "PLACES dental visit", "PLACES colorectal screening",
         "CalEnviroScreen low birth weight", "CalEnviroScreen asthma ED rate", "CalEnviroScreen CVD ED rate"]
order_plot = list(reversed(order))
colors = {"PLACES MRP": "#1d4f91", "birth records": "#c07b1b", "ED administrative": "#b23a2a"}
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True, constrained_layout=True)
for ax, exp in zip(axes, ["TCI 2024", "ΔTCI"]):
    d = out[out["exposure"] == exp].set_index("outcome").reindex(order_plot)
    y = np.arange(len(order_plot))
    for i, name in enumerate(order_plot):
        row = d.loc[name]
        lo = row["gamma1_boot_lo"] if pd.notna(row.get("gamma1_boot_lo")) else row["gamma1"] - 1.96 * row["gamma1_se"]
        hi = row["gamma1_boot_hi"] if pd.notna(row.get("gamma1_boot_hi")) else row["gamma1"] + 1.96 * row["gamma1_se"]
        ax.plot([lo, hi], [i, i], color=colors.get(row["family"], "#555555"), lw=2.2)
        ax.plot(row["gamma1"], i, "o", color=colors.get(row["family"], "#555555"), ms=7)
    ax.axvline(0, color="#555555", ls="-", lw=1)
    ax.axvline(-0.5, color="#d0d0d0", ls=":", lw=1)
    ax.set_xlabel("Variance slope γ1 with percentile bootstrap 95% CI (negative = compression)")
    ax.set_title(exp + (" (level)" if exp == "TCI 2024" else " (change)"))
for ax in axes:
    ax.grid(axis="y", alpha=.15)
    ax.set_yticks(np.arange(len(order_plot)))
    ax.set_yticklabels(order_plot, fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8.5)
fig.suptitle("Location-scale variance slopes with bootstrap 95% CIs; all outcomes oriented so higher = better", fontsize=9.5, y=1.03)
fig.savefig(OUT / "fig3_variance_forest.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 4: quartile dispersion and archetypes ----------
base = m.dropna(subset=["checkup_crudeprev", "tci_z"]).copy()
q = pd.qcut(base["tci_z"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True)
groups = [base.loc[q == lab, "checkup_crudeprev"].dropna().values for lab in ["Q1", "Q2", "Q3", "Q4"]]
bp = axes[0].boxplot(groups, tick_labels=["Q1", "Q2", "Q3", "Q4"], patch_artist=True, widths=.55,
                     medianprops=dict(color="#222222", lw=1.3), whis=1.5)
for patch in bp["boxes"]:
    patch.set_facecolor("#dce8f7")
    patch.set_edgecolor("#1d4f91")
axes[0].set_ylabel("Routine checkup (%)")
axes[0].set_xlabel("TCI 2024 quartile")
axes[0].set_title("A. Raw checkup dispersion by TCI quartile")
iqr = {lab: base.loc[q == lab, "checkup_crudeprev"].quantile(.75) - base.loc[q == lab, "checkup_crudeprev"].quantile(.25) for lab in ["Q1", "Q2", "Q3", "Q4"]}
for i, lab in enumerate(["Q1", "Q2", "Q3", "Q4"]):
    axes[0].text(i + 1, max(groups[i]) + .45, f"IQR {iqr[lab]:.2f}", ha="center", fontsize=8, color="#444444")
axes[0].set_ylim(60, 82)
axes[0].grid(axis="y", alpha=.18)

ids = ["06019004301", "06019000400", "06019003401", "06019002903"]
labels = ["a 43.01", "b 4", "c 34.01", "d 29.03"]
colors2 = ["#2a9d8f", "#457b9d", "#e76f51", "#8e5ea2"]
axes[1].scatter(base["tci_z"], base["checkup_crudeprev"], s=22, color="#9e9e9e", alpha=.55)
for gid, lab, col in zip(ids, labels, colors2):
    r = base.loc[gid]
    axes[1].scatter(r["tci_z"], r["checkup_crudeprev"], s=90, color=col, edgecolor="black", zorder=5)
    axes[1].errorbar(r["tci_z"], r["checkup_crudeprev"],
                     yerr=[[r["checkup_crudeprev"] - r["checkup_ci_low"]],
                           [r["checkup_ci_high"] - r["checkup_crudeprev"]]],
                     fmt="none", ecolor=col, capsize=3, lw=1.4, alpha=.75, zorder=4)
    axes[1].annotate(lab, (r["tci_z"], r["checkup_crudeprev"]), xytext=(r["tci_z"] + 0.25, r["checkup_crudeprev"] + 1.0),
                     fontsize=8.5, color=col, fontweight="bold")
axes[1].set_xlabel("TCI 2024 (standardized, 2020-anchored)")
axes[1].set_ylabel("Routine checkup (%)")
axes[1].set_title("B. Illustrative archetypes")
axes[1].grid(alpha=.18)
axes[1].set_xlim(base["tci_z"].min() - .25, base["tci_z"].max() + .9)
fig.suptitle("Archetypes: (a) low friction/wide dispersion; (b) high friction/compressed; (c) falling poverty rate but rising ΔTCI (candidate positive deviant); (d) high friction/candidate positive deviant; error bars are PLACES 95% CIs", fontsize=9.5, y=1.03)
fig.savefig(OUT / "fig4_dispersion_archetypes.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 5: raw vs demographic-adjusted dispersion ----------
demog_adj = pd.read_csv(ROOT / "outputs" / "table_demographic_adjusted.csv")
row = demog_adj[(demog_adj["outcome"] == "PLACES routine checkup") & (demog_adj["exposure"] == "TCI 2024")].iloc[0]
fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), constrained_layout=True)
iqr_vals = [iqr[lab] for lab in ["Q1", "Q2", "Q3", "Q4"]]
axes[0].bar(["Q1", "Q2", "Q3", "Q4"], iqr_vals, color="#1d4f91", alpha=.85, width=.62)
axes[0].set_ylabel("Checkup IQR (percentage points)")
axes[0].set_title("A. Raw checkup dispersion by TCI quartile")
axes[0].set_ylim(0, 6)
for i, v in enumerate(iqr_vals):
    axes[0].text(i, v + .12, f"{v:.2f}", ha="center", fontsize=8.5)
axes[0].grid(axis="y", alpha=.18)
sd_vals = [row["leverage_adjusted_sd_q1"], row["leverage_adjusted_sd_q2"], row["leverage_adjusted_sd_q3"], row["leverage_adjusted_sd_q4"]]
axes[1].bar(["Q1", "Q2", "Q3", "Q4"], sd_vals, color="#b23a2a", alpha=.85, width=.62)
axes[1].set_ylabel("Leverage-adjusted residual SD (standardized Y)")
axes[1].set_title("B. Dispersion after adding ACS 2023 demographics")
axes[1].set_ylim(0, .45)
for i, v in enumerate(sd_vals):
    axes[1].text(i, v + .012, f"{v:.2f}", ha="center", fontsize=8.5)
axes[1].grid(axis="y", alpha=.18)
axes[1].text(0.02, .93, f"BP p = {row['bp_p_leverage_adjusted']:.3f}\nLevene p = {row['levene_p_leverage_adjusted']:.3f}",
             transform=axes[1].transAxes, fontsize=9, color="#333333")
fig.suptitle("The raw TCI-quartile dispersion difference does not survive demographic adjustment", fontsize=10, y=1.03)
fig.savefig(OUT / "fig5_adjusted_dispersion.png", dpi=300, bbox_inches="tight")
plt.close(fig)

print("Wrote figures:", ", ".join(p.name for p in sorted(OUT.glob("*.png"))))
