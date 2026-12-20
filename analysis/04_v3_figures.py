#!/usr/bin/env python3
"""Version 3 figures.

Figure 1: illustrative ICAM.
Figure 2: PLACES MRP interval-width-to-dispersion diagnostic (city quartiles and county scatter).
Figure 3: adjusted interactions and LBW residual dispersion.
Figure 4: Central Valley TCI map.
Figure 5: Fresno city GTFS physical-access map and commute scatter.

Requires matplotlib, geopandas, pandas, numpy (spatialml conda environment).
"""
import importlib.util
import json
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize, TwoSlopeNorm
from scipy.special import expit


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(Path(__file__).resolve().parent))


def load_analysis_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


v2 = load_analysis_module("v2_analysis", "01_analysis.py")
v3 = load_analysis_module("v3_analysis", "03_v3_analysis.py")

with open(ROOT / "outputs" / "v3_regression_outputs.json") as fh:
    results = json.load(fh)

city = v3.load_city()
city_geoids = set(city["geoid_clean"].astype(str).str.zfill(11))
cv = v3.load_cv(city_geoids)


# ---------- Figure 1: illustrative ICAM elasticity and dispersion ----------
b0 = np.log(0.7 / 0.3)
b1, b2, b3 = 1.0, 0.5, 0.5
tc = np.linspace(0, 2.0, 201)
rng = np.random.default_rng(20261218)
v = rng.normal(0, 1, 50000)
p0 = expit(b0 - b2 * tc)
mean_p = np.array([np.mean(expit(b0 + b1 * v - b2 * t - b3 * v * t)) for t in tc])
sd_p = np.array([np.std(expit(b0 + b1 * v - b2 * t - b3 * v * t), ddof=1) for t in tc])
mean_me = np.array([
    np.mean(expit(b0 + b1 * v - b2 * t - b3 * v * t) * (1 - expit(b0 + b1 * v - b2 * t - b3 * v * t))) * (b1 - b3 * t)
    for t in tc
])
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True)
axes[0].plot(tc, mean_me, color="#1d4f91", lw=2.2)
axes[0].axvline(b1 / b3, color="#777777", ls="--", lw=1)
axes[0].axhline(0, color="#777777", lw=1)
axes[0].set_xlabel("Transaction-cost exposure TC (standardized units)")
axes[0].set_ylabel("Mean marginal effect of latent V on P(adherence)")
axes[0].set_title("A. Slope attenuation")
axes[0].annotate("TC* = β1/β3", xy=(b1 / b3, 0), xytext=(1.58, 0.14), fontsize=9,
                 color="#555555", arrowprops=dict(arrowstyle="->", color="#777777", lw=0.8))
axes[0].set_xlim(0, 2)
axes[1].plot(tc, sd_p, color="#b23a2a", lw=2.2)
axes[1].axvline(b1 / b3, color="#777777", ls="--", lw=1)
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
fig.savefig(OUT / "fig_v3_1_icam_concept.png", dpi=300, bbox_inches="tight")
plt.close(fig)


# ---------- Figure 2: MRP interval-width diagnostic ----------
city_prec = results["city_mrp_precision"]
qrows = [r for r in city_prec if r["quartile"] in ("Q1", "Q2", "Q3", "Q4")]

county_rows = [r for r in results["county_mrp_precision"] if r["n"] > 1]
x_sd = np.array([r["sd"] for r in county_rows])
y_se = np.array([r["implied_se"] for r in county_rows])
above = np.array([r["se_gt_sd"] for r in county_rows])

fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.1), gridspec_kw={"width_ratios": [1.0, 1.2]}, constrained_layout=True)

x = np.arange(4)
w = 0.24
sd_vals = [r["sd"] for r in qrows]
se_vals = [r["implied_se"] for r in qrows]
adj_vals = [r["adjusted_resid_sd_pp"] for r in qrows]
axes[0].bar(x - w, sd_vals, w, label="Observed SD across tracts", color="#1d4f91")
axes[0].bar(x, se_vals, w, label="Implied MRP SE (mean CI width / 3.92)", color="#c07b1b")
axes[0].bar(x + w, adj_vals, w, label="Adjusted residual SD (raw pp)", color="#6b8e23")
axes[0].set_xticks(x)
axes[0].set_xticklabels(["Q1", "Q2", "Q3", "Q4"])
axes[0].set_xlabel("TCI 2024 quartile")
axes[0].set_ylabel("Percentage points")
axes[0].set_title("A. Fresno city checkup (136 tracts)")
axes[0].set_ylim(0, 4.8)
for i, r in enumerate(qrows):
    axes[0].text(i, max(sd_vals[i], se_vals[i], adj_vals[i]) + .18, f"SE/SD {r['se_sd_ratio']:.2f}", ha="center", fontsize=8, color="#444444")
axes[0].annotate("Q4: implied SE 1.98 > observed SD 1.67;\nadjusted residual SD 1.01", xy=(3, se_vals[3]),
                 xytext=(1.65, 3.9), fontsize=8.0, color="#b23a2a",
                 arrowprops=dict(arrowstyle="->", color="#b23a2a", lw=0.9))
axes[0].axvline(3.5, color="#d0d0d0", ls=":", lw=0.8)
axes[0].legend(loc="upper left", fontsize=7.8, frameon=False)
axes[0].grid(axis="y", alpha=.18)

colors = np.where(above, "#c07b1b", "#1d4f91")
axes[1].scatter(x_sd, y_se, s=55, c=colors, edgecolor="white", lw=0.6, zorder=3)
axes[1].plot([0.8, 5.6], [0.8, 5.6], color="#777777", ls="--", lw=1.1)
axes[1].set_xlim(0.8, 5.6)
axes[1].set_ylim(1.55, 2.4)
axes[1].set_xlabel("Observed cross-tract SD of checkup (percentage points)")
axes[1].set_ylabel("Implied MRP SE (percentage points)")
axes[1].set_title("B. Central Valley counties with >1 tract (n = 19)")
axes[1].grid(alpha=.18)
axes[1].text(0.02, 0.96, "Above the 45° line: SE > SD\nColusa, Glenn, Merced, Sutter,\nTehama (ratio 1.004, parity)",
             transform=axes[1].transAxes, va="top", fontsize=8.2,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#999999", alpha=0.9))
axes[1].text(0.99, 0.04, "Sierra County (1 tract) omitted", transform=axes[1].transAxes,
             ha="right", va="bottom", fontsize=7.4, color="#777777")
fig.suptitle("MRP interval-width diagnostic: mean implied SE versus observed tract SD", fontsize=9.6, y=1.04)
fig.savefig(OUT / "fig_v3_2_mrp_precision.png", dpi=300, bbox_inches="tight")
plt.close(fig)


# ---------- Figure 3: LBW MRP-proxy attenuation without dispersion compression ----------
def rec(store, key):
    return results[store][key]

forest_rows = [
    ("Fresno city LBW, TCI", rec("city_models", "City LBW, TCI, demographics"), "#c07b1b"),
    ("Central Valley LBW, TCI", rec("cv_models", "CV LBW, TCI, demographics"), "#c07b1b"),
    ("Central Valley LBW, TCI + county FE", rec("cv_models", "CV LBW, TCI, demographics + county FE"), "#c07b1b"),
    ("Central Valley LBW, ΔTCI + county FE", rec("cv_models", "CV LBW, ΔTCI, demographics + county FE"), "#ddb066"),
    ("Fresno city checkup, TCI", rec("city_models", "City checkup, TCI, demographics"), "#1d4f91"),
    ("Central Valley checkup, TCI", rec("cv_models", "CV checkup, TCI, demographics"), "#1d4f91"),
    ("Central Valley checkup, TCI + county FE", rec("cv_models", "CV checkup, TCI, demographics + county FE"), "#1d4f91"),
]

fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), gridspec_kw={"width_ratios": [1.15, 1.0]}, constrained_layout=True)
ypos = np.arange(len(forest_rows))[::-1]
for y, (label, r, col) in zip(ypos, forest_rows):
    axes[0].plot([r["theta_ci_lo"], r["theta_ci_hi"]], [y, y], color=col, lw=2.5)
    axes[0].plot(r["theta"], y, "o", color=col, ms=7, markeredgecolor="white", markeredgewidth=0.7)
    axes[0].text(r["theta_ci_lo"] - 0.012, y, label, ha="right", va="center", fontsize=8.1)
axes[0].axvline(0, color="#444444", lw=1.1)
axes[0].axvline(-0.10, color="#d0d0d0", ls=":", lw=0.9)
axes[0].set_yticks([])
axes[0].set_xlim(-0.52, 0.12)
axes[0].set_xlabel("Intent × exposure interaction θ3 (standardized outcome units)")
axes[0].set_title("A. Adjusted interactions with 95% HC3 CIs")
axes[0].text(-0.505, len(forest_rows) - 0.65, "Negative = MRP-proxy slope attenuation", fontsize=8.2, color="#555555")
axes[0].grid(axis="x", alpha=.18)
axes[0].set_ylim(-0.8, len(forest_rows) - 0.25)

city_lbw_q = rec("city_models", "City LBW, TCI, demographics")["leverage_resid_sd_by_quartile"]
cv_lbw_q = rec("cv_models", "CV LBW, TCI, demographics + county FE")["leverage_resid_sd_by_quartile"]
qs = ["Q1", "Q2", "Q3", "Q4"]
axes[1].plot(qs, [city_lbw_q[q] for q in qs], "o--", color="#c07b1b", lw=1.8, ms=6,
             label="Fresno city LBW (demographics)")
axes[1].plot(qs, [cv_lbw_q[q] for q in qs], "s-", color="#8c4f0c", lw=2.2, ms=6,
             label="Central Valley LBW (demographics + county FE)")
axes[1].set_ylim(.68, .98)
axes[1].set_xlabel("TCI quartile")
axes[1].set_ylabel("Leverage-adjusted residual SD (standardized units)")
axes[1].set_title("B. LBW residual dispersion is not significantly compressed")
axes[1].legend(loc="upper left", fontsize=8.0, frameon=False)
axes[1].grid(alpha=.18)
fig.suptitle("Low birth weight shows MRP-proxy attenuation without variance compression", fontsize=9.8, y=1.03)
fig.savefig(OUT / "fig_v3_3_lbw_interaction.png", dpi=300, bbox_inches="tight")
plt.close(fig)


# ---------- Figure 4: Central Valley TCI map ----------
g = gpd.read_file(ROOT / "data" / "central_valley_tracts_2020.gpkg").to_crs(3310)
g["geoid_clean"] = g["GEOID"].astype(str).str.zfill(11)
g = g.merge(cv[["geoid_clean", "tci_z"]], on="geoid_clean", how="left")
city_shape = gpd.read_file(v2.TRACT_SHP).to_crs(3310)
city_shape["GeoID"] = city_shape["GeoID"].astype(str).str.zfill(11)

fig, ax = plt.subplots(figsize=(7.4, 9.4), constrained_layout=True)
norm_tci = TwoSlopeNorm(vmin=-2.2, vcenter=0, vmax=4.9)
g.plot(column="tci_z", ax=ax, cmap="RdBu_r", norm=norm_tci, legend=False,
       edgecolor="white", linewidth=0.18,
       missing_kwds={"color": "#d9d9d9", "edgecolor": "#999999"})
counties = g.dissolve(by="COUNTYFP")
counties.boundary.plot(ax=ax, color="#3b3b3b", linewidth=0.9)
city_outline = city_shape.dissolve()
city_outline.boundary.plot(ax=ax, color="black", linewidth=1.5, linestyle="--")
sm = plt.cm.ScalarMappable(norm=norm_tci, cmap="RdBu_r")
fig.colorbar(sm, ax=ax, fraction=0.04, pad=0.02, label="TCI 2024 (standardized; higher = more friction)")
ax.set_title("Central Valley census tracts, 2020 boundaries\n20 counties, 1,583 tracts (TCI available for 1,573)")
ax.set_axis_off()
cent = city_shape.geometry.centroid
ax.annotate("Fresno city", xy=(cent.x.mean(), cent.y.mean()), xytext=(cent.x.mean() + 45000, cent.y.mean() - 15000),
            fontsize=8.3, arrowprops=dict(arrowstyle="-", color="black", lw=0.8),
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#888888", alpha=0.9))
fig.savefig(OUT / "fig_v3_4_cv_tci_map.png", dpi=300, bbox_inches="tight")
plt.close(fig)


# ---------- Figure 5: GTFS physical-access map and commute scatter ----------
city_shape["geoid_clean"] = city_shape["GeoID"].astype(str).str.zfill(11)
city_geo = city_shape.merge(
    city[["geoid_clean", "departures_per_1000_pop", "weekday_departures", "commute_time"]],
    on="geoid_clean", how="left",
)

fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2), gridspec_kw={"width_ratios": [1.0, 1.0]}, constrained_layout=True)
norm_supply = Normalize(vmin=0, vmax=500)
city_geo.plot(column="departures_per_1000_pop", ax=axes[0], cmap="YlGnBu", norm=norm_supply, legend=False,
              edgecolor="white", linewidth=0.3,
              missing_kwds={"color": "#d9d9d9", "edgecolor": "#999999"})
sm2 = plt.cm.ScalarMappable(norm=norm_supply, cmap="YlGnBu")
fig.colorbar(sm2, ax=axes[0], fraction=0.05, pad=0.02, label="GTFS weekday departures per 1,000 residents")
axes[0].set_title("A. Fresno city transit supply (FAX GTFS, 2026 weekday snapshot)")
axes[0].set_axis_off()

axes[1].scatter(city["commute_time"], city["departures_per_1000_pop"], s=26, color="#1d4f91", alpha=.68)
coef = np.polyfit(city["commute_time"], city["departures_per_1000_pop"], 1)
xx = np.linspace(city["commute_time"].min(), city["commute_time"].max(), 100)
axes[1].plot(xx, np.polyval(coef, xx), color="#b23a2a", lw=1.8)
r = city["commute_time"].corr(city["departures_per_1000_pop"])
axes[1].set_xlabel("ACS mean commute time (minutes)")
axes[1].set_ylabel("GTFS weekday departures per 1,000 residents")
axes[1].set_title("B. Commute time and transit supply are nearly unrelated")
axes[1].text(0.04, 0.96, f"Pearson r = {r:.3f}", transform=axes[1].transAxes, va="top",
             fontsize=9, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9))
axes[1].grid(alpha=.18)
fig.suptitle("GTFS transit access is a different construct from ACS commute time", fontsize=9.7, y=1.03)
fig.savefig(OUT / "fig_v3_5_physical_access.png", dpi=300, bbox_inches="tight")
plt.close(fig)

print("Wrote v3 figures to", OUT)
