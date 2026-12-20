#!/usr/bin/env python3
"""Version 3 analysis for the structural-friction paper.

This script adds the v3 evidence to the v2 Fresno-city pipeline:

* the PLACES MRP interval-width-to-dispersion diagnostic;
* a 20-county Central Valley expansion with county fixed effects;
* the low-birth-weight slope-attenuation-without-compression models;
* a Fresno city FAX GTFS physical-access sensitivity;
* a campus-tract exclusion sensitivity.

It reads credential-free, derived extracts under data/ and writes results to
outputs/v3_regression_outputs.{json,md} plus v3 table CSV files.
Requires pandas, numpy, scipy, and statsmodels (spatialml conda environment).
"""
import json
import sys
from pathlib import Path
import importlib.util

import numpy as np
import pandas as pd
import statsmodels.api as sm
from esda.moran import Moran
import geopandas as gpd
import libpysal.weights as weights
import spreg
from scipy.stats import levene, spearmanr
from scipy.stats import chi2
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.outliers_influence import variance_inflation_factor


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)

sys.path.insert(0, str(Path(__file__).resolve().parent))
spec = importlib.util.spec_from_file_location("v2_analysis", Path(__file__).resolve().parent / "01_analysis.py")
v2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v2)

DEMOGRAPHICS = v2.DEMOGRAPHICS
COMPONENTS = ["commute_time", "poverty_rate", "uninsured_rate"]
FREQS_PLACES_KEYS = ["checkup_crudeprev", "dental_crudeprev", "colon_screen_crudeprev"]
CV_PLACES_KEYS = ["checkup_crudeprev", "dental_crudeprev", "colon_screen_crudeprev"]
SE_COUNTY = "091"  # Sierra County has one tract; county FE gives h=1.
CAMPUS_GEOID = "06019005408"
CV_TRACT_SHP = DATA / "central_valley_tracts_2020.gpkg"


# ---------------------------------------------------------------------------
# Loading and harmonizing the two scopes
# ---------------------------------------------------------------------------
def load_city():
    args = v2.load()
    m = v2.prepare(*args)[0].reset_index()
    dem = pd.read_csv(DATA / "acs_demographics_2023.csv", dtype={"geoid_clean": str})
    dem["geoid_clean"] = dem["geoid_clean"].str.zfill(11)
    m = m.merge(dem[["geoid_clean"] + DEMOGRAPHICS], on="geoid_clean", how="left")

    transit = pd.read_csv(DATA / "fresno_transit" / "fresno_city_transit.csv", dtype={"geoid_clean": str})
    transit["geoid_clean"] = transit["geoid_clean"].str.zfill(11)
    transit_cols = [
        "geoid_clean", "weekday_departures", "departures_per_1000_pop",
        "median_stop_headway_min", "served_stops", "n_stops", "routes_served",
        "stops_per_km2",
    ]
    m = m.merge(transit[transit_cols], on="geoid_clean", how="left")
    m["campus"] = m["geoid_clean"] == CAMPUS_GEOID
    m["transit_friction"] = -v2.zscore(np.log1p(m["departures_per_1000_pop"]))
    m["headway_friction"] = v2.zscore(np.log(m["median_stop_headway_min"]))
    m["tci_physical"] = v2.zscore(
        m["z24_poverty_rate"] + m["z24_uninsured_rate"] + m["transit_friction"]
    )
    # Standard short names used throughout v3.
    m["Y_checkup"] = m["Y_checkup_crudeprev"]
    m["Y_dental"] = m["Y_dental_crudeprev"]
    m["Y_colon"] = m["Y_colon_screen_crudeprev"]
    return m


def load_cv(city_geoids):
    base = DATA / "central_valley"
    pl = pd.read_csv(base / "places2025_central_valley.csv", dtype={"geoid_clean": str})
    pl["geoid_clean"] = pl["geoid_clean"].str.zfill(11)
    pl["county_code"] = pl["geoid_clean"].str[2:5]
    ces = pd.read_csv(base / "ces5_central_valley.csv", dtype={"geoid_clean": str})
    ces["geoid_clean"] = ces["geoid_clean"].str.zfill(11)
    demo = pd.read_csv(base / "acs_demographics_2023.csv", dtype={"geoid_clean": str})
    demo["geoid_clean"] = demo["geoid_clean"].str.zfill(11)
    cpov = pd.read_csv(base / "county_poverty_2023.csv", dtype={"county_code": str})
    w20 = pd.read_csv(base / "acs_wide_2020.csv", dtype={"geoid_clean": str})
    w24 = pd.read_csv(base / "acs_wide_2024.csv", dtype={"geoid_clean": str})
    w20["geoid_clean"] = w20["geoid_clean"].str.zfill(11)
    w24["geoid_clean"] = w24["geoid_clean"].str.zfill(11)
    w20["geoid_clean"] = w20["geoid_clean"].str.zfill(11)
    w24["geoid_clean"] = w24["geoid_clean"].str.zfill(11)
    w20 = w20[w20["geoid_clean"].isin(set(pl["geoid_clean"]))].copy()
    for c in COMPONENTS:
        mu20 = w20[c].dropna().mean()
        sd20 = w20[c].dropna().std(ddof=0)
        w20[f"za_{c}"] = (w20[c] - mu20) / sd20
        w24[f"za_{c}"] = (w24[c] - mu20) / sd20
        w24[f"z24_{c}"] = v2.zscore(w24[c])
    w20["tci_anchor"] = w20[[f"za_{c}" for c in COMPONENTS]].sum(axis=1, min_count=3)
    w24["tci_anchor"] = w24[[f"za_{c}" for c in COMPONENTS]].sum(axis=1, min_count=3)

    m = pl.merge(
        ces.drop(columns=["county_name", "county_code"], errors="ignore")[
            ["geoid_clean", "asthma", "lbw", "cvd", "pm", "traffic"]
        ],
        on="geoid_clean", how="left",
    )
    m = m.merge(
        demo.drop(columns=["county_code", "county_name"], errors="ignore"),
        on="geoid_clean", how="left",
    )
    m = m.merge(cpov[["county_code", "county_poverty_rate"]], on="county_code", how="left")
    w24_cols = ["geoid_clean", "tci_anchor"] + COMPONENTS
    m = m.merge(w24[w24_cols], on="geoid_clean", how="left")
    m = m.merge(
        w20[["geoid_clean", "tci_anchor"]].rename(columns={"tci_anchor": "tci_anchor_2020"}),
        on="geoid_clean", how="left",
    )
    m["delta_tci_anchor"] = m["tci_anchor"] - m["tci_anchor_2020"]
    m["I_z"] = -v2.zscore(m["lpa_crudeprev"])
    m["tci_z"] = v2.zscore(m["tci_anchor"])
    m["delta_tci_z"] = v2.zscore(m["delta_tci_anchor"])
    for raw, sign, col in [
        ("checkup_crudeprev", 1, "Y_checkup"),
        ("dental_crudeprev", 1, "Y_dental"),
        ("colon_screen_crudeprev", 1, "Y_colon"),
        ("lbw", -1, "Y_lbw"),
        ("asthma", -1, "Y_asthma"),
        ("cvd", -1, "Y_cvd"),
    ]:
        m[col] = v2.zscore(sign * m[raw])
    m["is_city"] = m["geoid_clean"].isin(city_geoids)
    m["campus"] = m["geoid_clean"] == CAMPUS_GEOID
    return m


# ---------------------------------------------------------------------------
# Estimation helpers
# ---------------------------------------------------------------------------
def fit_core(df, ycol, exposure, extra=(), county_fe=False, exclude_counties=(), maxiter=5000):
    """Mean model (I, E, I*E + extras) plus direct location-scale model.

    ``extra`` is a sequence of column names. With ``county_fe`` the county
    indicators are added after excluding any single-tract counties passed in
    ``exclude_counties``. Counts in this function are the analysis counts.
    """
    extra = list(extra)
    d = df.copy()
    if exclude_counties and "county_code" in d.columns:
        d = d[~d["county_code"].isin(exclude_counties)]
    drop_cols = [ycol, "I_z", exposure] + extra
    if county_fe:
        drop_cols = drop_cols + ["county_code"]
    d = d.dropna(subset=drop_cols).copy()

    if county_fe:
        dummies = pd.get_dummies(d["county_code"], drop_first=True, dtype=float)
        dummies.columns = [f"cty_{str(c)}" for c in dummies.columns]
        d = pd.concat([d, dummies], axis=1)
        ext = extra + list(dummies.columns)
    else:
        ext = extra

    d["Ix"] = d["I_z"] * d[exposure]
    X = sm.add_constant(d[["I_z", exposure, "Ix"] + ext], has_constant="add")
    VX = sm.add_constant(d[[exposure]], has_constant="add")
    y = d[ycol].astype(float)

    ols_h = sm.OLS(y, X).fit(cov_type="HC3")
    ols_p = sm.OLS(y, X).fit()
    vif_values = {
        c: float(variance_inflation_factor(X.values, X.columns.get_loc(c)))
        for c in ["I_z", exposure, "Ix"]
    }
    hd = ols_p.get_influence().hat_matrix_diag
    hatmax = float(np.max(hd))
    hat_invalid = int(np.sum(hd >= 1.0 - 1e-9))
    if hat_invalid == 0:
        st = ols_p.resid / np.sqrt(1.0 - hd)
        bp = het_breuschpagan(st, sm.add_constant(d[[exposure]], has_constant="add"))
        q = pd.qcut(d[exposure], 4, duplicates="drop")
        q_groups = [st[q == cat].values for cat in q.cat.categories]
        lev = levene(*q_groups, center="median")
        bp_p = float(bp[1])
        levene_p = float(lev.pvalue)
        leverage_resid_sd = float(st.std(ddof=1))
        q_sd = {
            f"Q{i + 1}": float(st[q == cat].std(ddof=1))
            for i, cat in enumerate(q.cat.categories)
        }
    else:
        st = np.full(len(d), np.nan)
        bp_p = np.nan
        levene_p = np.nan
        leverage_resid_sd = np.nan
        q_sd = {}

    res, se, pval, _, _ = v2.het_fit(y.values, X.values, VX.values)
    k = X.shape[1]
    gamma1 = float(res.x[k + 1])
    gamma1_se = float(se[k + 1])
    gamma1_p = float(pval[k + 1])
    grad = float(np.linalg.norm(res.jac))
    gamma1_usable = bool(np.isfinite(gamma1) and grad < 1e-3)
    precision_loss = bool((not res.success) and gamma1_usable)

    return {
        "n": int(len(d)),
        "df_resid": int(len(d) - X.shape[1]),
        "intent": float(ols_h.params["I_z"]),
        "intent_se": float(ols_h.bse["I_z"]),
        "intent_p": float(ols_h.pvalues["I_z"]),
        "exposure": float(ols_h.params[exposure]),
        "exposure_se": float(ols_h.bse[exposure]),
        "exposure_p": float(ols_h.pvalues[exposure]),
        "theta": float(ols_h.params["Ix"]),
        "theta_se": float(ols_h.bse["Ix"]),
        "theta_p": float(ols_h.pvalues["Ix"]),
        "theta_ci_lo": float(ols_h.params["Ix"] - 1.96 * ols_h.bse["Ix"]),
        "theta_ci_hi": float(ols_h.params["Ix"] + 1.96 * ols_h.bse["Ix"]),
        "r2": float(ols_p.rsquared),
        "adj_r2": float(ols_p.rsquared_adj),
        "vif_I": vif_values["I_z"],
        "vif_E": vif_values[exposure],
        "vif_IE": vif_values["Ix"],
        "bp_p": bp_p,
        "levene_p": levene_p,
        "leverage_resid_sd": leverage_resid_sd,
        "hatmax": hatmax,
        "hat_invalid": hat_invalid,
        "leverage_resid_sd_by_quartile": q_sd,
        "gamma1": gamma1,
        "gamma1_se": gamma1_se,
        "gamma1_p": gamma1_p,
        "gamma1_usable": gamma1_usable,
        "bfgs_success": bool(res.success),
        "precision_loss": precision_loss,
        "grad_norm": grad,
        "hat_groups": int(len(q.cat.categories)) if hat_invalid == 0 else 0,
    }


def r2_demographics(df, ycol):
    d = df.dropna(subset=[ycol])
    X = sm.add_constant(d[DEMOGRAPHICS], has_constant="add")
    fit = sm.OLS(d[ycol], X).fit()
    cv = v2.cv_r2_ols(d[ycol].values, X.values)
    return {"n": int(len(d)), "r2": float(fit.rsquared), "cv_r2": float(cv)}


def r2_cv_components(df, ycol):
    d = df.dropna(subset=[ycol])
    X = sm.add_constant(d[DEMOGRAPHICS], has_constant="add")
    demo = sm.OLS(d[ycol], X).fit().rsquared
    demo_cv = v2.cv_r2_ols(d[ycol].values, X.values)
    d2 = d[d["county_code"] != SE_COUNTY]
    dummies = pd.get_dummies(d2["county_code"], drop_first=True, dtype=float)
    r_county = sm.OLS(d2[ycol], sm.add_constant(dummies, has_constant="add")).fit().rsquared
    Xboth = sm.add_constant(pd.concat([d2[DEMOGRAPHICS], dummies], axis=1), has_constant="add")
    r_both = sm.OLS(d2[ycol], Xboth).fit().rsquared
    return {
        "n_demographic": int(len(d)),
        "demographic_r2": float(demo),
        "demographic_cv_r2": float(demo_cv),
        "n_county_fe": int(len(d2)),
        "county_fe_r2": float(r_county),
        "combined_r2": float(r_both),
    }


def precision_rows(df, scope, outcome="checkup_crudeprev", width="checkup_ci_width", exposure="tci_z"):
    rows = []
    all_ = df.dropna(subset=[outcome, width])
    rows.append({
        "scope": scope, "quartile": "All", "n": int(len(all_)),
        "mean_checkup": float(all_[outcome].mean()),
        "sd": float(all_[outcome].std(ddof=1)),
        "mean_width": float(all_[width].mean()),
        "implied_se": float(all_[width].mean() / 3.92),
    })
    base = df.dropna(subset=[outcome, width, exposure])
    q = pd.qcut(base[exposure], 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
    for label in q.cat.categories:
        g = base[q == label]
        rows.append({
            "scope": scope, "quartile": str(label), "n": int(len(g)),
            "mean_checkup": float(g[outcome].mean()),
            "sd": float(g[outcome].std(ddof=1)),
            "mean_width": float(g[width].mean()),
            "implied_se": float(g[width].mean() / 3.92),
        })
    for r in rows:
        r["se_sd_ratio"] = r["implied_se"] / r["sd"]
        r["se_gt_sd"] = bool(r["implied_se"] > r["sd"])
        p = r["mean_checkup"] / 100.0
        r["sqrt_p_1_minus_p_pct"] = float(np.sqrt(p * (1 - p)) * 100)
    return rows


def county_precision(df):
    rows = []
    for name, g in df.groupby("county_name"):
        sd = float(g["checkup_crudeprev"].std(ddof=1)) if len(g) > 1 else np.nan
        implied_se = float(g["checkup_ci_width"].mean() / 3.92)
        rows.append({
            "county": name,
            "county_code": str(g["county_code"].iloc[0]),
            "n": int(len(g)),
            "county_poverty_rate": float(g["county_poverty_rate"].mean()),
            "total_population": float(g["totalpopulation"].sum()) if "totalpopulation" in g.columns else np.nan,
            "mean_population_per_tract": float(g["totalpopulation"].mean()) if "totalpopulation" in g.columns else np.nan,
            "mean_checkup": float(g["checkup_crudeprev"].mean()),
            "sd": sd,
            "mean_width": float(g["checkup_ci_width"].mean()),
            "implied_se": implied_se,
            "se_sd_ratio": (implied_se / sd) if np.isfinite(sd) and sd > 0 else np.nan,
            "se_gt_sd": bool(np.isfinite(sd) and implied_se > sd),
        })
    return sorted(rows, key=lambda r: r["county"])


def finite_sample_sd(vals, implied_se, n_boot=10000, rng=None):
    """Finite-sample and bootstrap uncertainty for an observed tract SD."""
    vals = np.asarray(vals, dtype=float)
    n = len(vals)
    sd = float(vals.std(ddof=1))
    se = float(implied_se)
    if rng is None:
        rng = np.random.default_rng(int(v2.SEED) + 7)
    boots = np.array(
        [rng.choice(vals, size=n, replace=True).std(ddof=1) for _ in range(n_boot)]
    )
    boot_lo, boot_hi = np.percentile(boots, [2.5, 97.5])
    df_resid = n - 1
    chi_lo = chi2.ppf(0.025, df_resid)
    chi_hi = chi2.ppf(0.975, df_resid)
    sd_ci_lo = float(np.sqrt(df_resid * sd**2 / chi_hi))
    sd_ci_hi = float(np.sqrt(df_resid * sd**2 / chi_lo))
    chi_stat = df_resid * (sd / se) ** 2
    return {
        "n": int(n),
        "sd": sd,
        "implied_se": se,
        "se_sd_ratio": se / sd,
        "se_gt_sd": bool(se > sd),
        "boot_sd_lo": float(boot_lo),
        "boot_sd_hi": float(boot_hi),
        "boot_p_sd_below_se": float((boots < se).mean()),
        "chi_sd_ci_lo": sd_ci_lo,
        "chi_sd_ci_hi": sd_ci_hi,
        "se_in_chi_ci": bool(sd_ci_lo <= se <= sd_ci_hi),
        "chi_p_sd_below_se": float(chi2.cdf(chi_stat, df_resid)),
    }


def county_precision_uncertainty(rows, df, area_by_code, n_boot=10000):
    """Finite-sample and bootstrap audit of county SE > SD flags.

    The chi-square interval treats the across-tract outcome distribution as
    approximately normal and uses (n - 1) s^2 / sigma^2 ~ chi-square(df). It is
    a diagnostic screen for whether the observed SD is statistically lower than
    the interval-implied precision scale, not a formal MRP variance model.
    """
    rng = np.random.default_rng(int(v2.SEED) + 7)
    audit = []
    for r in rows:
        n = int(r["n"])
        if n <= 1 or not np.isfinite(r["sd"]) or not np.isfinite(r["implied_se"]):
            continue
        vals = df.loc[df["county_name"] == r["county"], "checkup_crudeprev"].dropna().astype(float).values
        rec = finite_sample_sd(vals, r["implied_se"], n_boot=n_boot, rng=rng)
        rec.update({
            "county": r["county"],
            "county_code": r["county_code"],
            "area_km2": area_by_code.get(r["county_code"]),
            "total_population": r.get("total_population"),
            "mean_population_per_tract": r.get("mean_population_per_tract"),
        })
        audit.append(rec)
    return audit


def city_q4_precision_uncertainty(rows, df, n_boot=10000):
    """Finite-sample audit for the Fresno city Q4 interval-width flag."""
    row = next(r for r in rows if r["quartile"] == "Q4")
    base = df.dropna(subset=["checkup_crudeprev", "checkup_ci_width", "tci_z"])
    q = pd.qcut(base["tci_z"], 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
    vals = base.loc[q == row["quartile"], "checkup_crudeprev"].astype(float).values
    rec = finite_sample_sd(
        vals, row["implied_se"], n_boot=n_boot,
        rng=np.random.default_rng(int(v2.SEED) + 8),
    )
    rec.update({"scope": row["scope"], "quartile": row["quartile"]})
    return rec


def spatial_error_model(df, gdf, label, ycol, exposure, extra=(), county_fe=False, exclude_counties=()):
    """Fit one row-standardized Queen ML_Error mean model."""
    d = df.copy()
    if exclude_counties:
        d = d[~d["county_code"].isin(exclude_counties)]
    needed = [ycol, "I_z", exposure] + list(extra) + (["county_code"] if county_fe else [])
    d = d.dropna(subset=needed).copy()
    if county_fe:
        dummies = pd.get_dummies(d["county_code"], drop_first=True, dtype=float)
        dummies.columns = [f"cty_{str(c)}" for c in dummies.columns]
        d = pd.concat([d, dummies], axis=1)
        ext = list(extra) + list(dummies.columns)
    else:
        ext = list(extra)
    d["Ix"] = d["I_z"] * d[exposure]
    covcols = ["I_z", exposure, "Ix"] + ext
    gs = gdf[gdf["geoid_clean"].isin(set(d["geoid_clean"]))].reset_index(drop=True)
    w = weights.Queen.from_dataframe(gs.reset_index(), ids="geoid_clean")
    w.transform = "r"
    d = d.set_index("geoid_clean").loc[w.id_order].reset_index()
    X = d[covcols].astype(float).values
    y = d[ycol].astype(float).values
    fit = spreg.ML_Error(y, X, w.sparse)
    k = len(covcols)
    lam_i = k + 1
    np.random.seed(int(v2.SEED))
    # ML_Error.u is the unfiltered y - Xb residual; e_filtered is the spatially
    # whitened innovation u - lambda*Wu, which is the appropriate residual
    # diagnostic after the spatial-error model.
    mi = Moran(fit.e_filtered.flatten(), w, permutations=999)
    return {
        "label": label,
        "model": "ML_Error",
        "weights": "queen_row_standardized",
        "se_type": "classical ML (non-HC3)",
        "n": int(len(d)),
        "theta": float(np.asarray(fit.betas[3]).item()),
        "theta_se": float(fit.std_err[3]),
        "theta_p": float(fit.z_stat[3][1]),
        "intent": float(np.asarray(fit.betas[1]).item()),
        "intent_se": float(fit.std_err[1]),
        "intent_p": float(fit.z_stat[1][1]),
        "exposure": float(np.asarray(fit.betas[2]).item()),
        "exposure_se": float(fit.std_err[2]),
        "exposure_p": float(fit.z_stat[2][1]),
        "lambda": float(np.asarray(fit.betas[lam_i]).item()),
        "lambda_se": float(fit.std_err[lam_i]),
        "lambda_p": float(fit.z_stat[lam_i][1]),
        "resid_moran_I": float(mi.I),
        "resid_moran_p": float(mi.p_sim),
        "n_neighbors_mean": float(w.mean_neighbors),
        "n_components": int(w.n_components),
        "islands": len(w.islands),
        "n_covariates": int(k),
    }


def cv_spatial_error_models(cv, gdf):
    """Mean-model spatial-error sensitivity for Central Valley LBW and checkup.

    Queen contiguity weights are row-standardized. The analysis frame is
    reordered to the exact weight-matrix id order before extracting X.
    """
    specs = [
        ("CV LBW, TCI, unadjusted", "Y_lbw", "tci_z", (), False, ()),
        ("CV LBW, TCI, demographics", "Y_lbw", "tci_z", tuple(DEMOGRAPHICS), False, ()),
        ("CV LBW, TCI, demographics + county FE", "Y_lbw", "tci_z", tuple(DEMOGRAPHICS), True, (SE_COUNTY,)),
        ("CV LBW, ΔTCI, demographics", "Y_lbw", "delta_tci_z", tuple(DEMOGRAPHICS), False, ()),
        ("CV LBW, ΔTCI, demographics + county FE", "Y_lbw", "delta_tci_z", tuple(DEMOGRAPHICS), True, (SE_COUNTY,)),
        ("CV checkup, TCI, unadjusted", "Y_checkup", "tci_z", (), False, ()),
        ("CV checkup, TCI, demographics", "Y_checkup", "tci_z", tuple(DEMOGRAPHICS), False, ()),
        ("CV checkup, TCI, demographics + county FE", "Y_checkup", "tci_z", tuple(DEMOGRAPHICS), True, (SE_COUNTY,)),
    ]
    return [
        spatial_error_model(cv, gdf, label, ycol, exposure, extra, county_fe, exclude_counties)
        for label, ycol, exposure, extra, county_fe, exclude_counties in specs
    ]


def spatial_alternative_models(cv, gdf):
    """Alternative weight and spatial-lag checks for CV county-FE LBW/checkup."""
    specs = [
        ("CV LBW, TCI, demographics + county FE", "Y_lbw", "tci_z", tuple(DEMOGRAPHICS)),
        ("CV checkup, TCI, demographics + county FE", "Y_checkup", "tci_z", tuple(DEMOGRAPHICS)),
    ]
    rows = []
    for label, ycol, exposure, extra in specs:
        d = cv[cv["county_code"] != SE_COUNTY].dropna(
            subset=[ycol, "I_z", exposure, *extra, "county_code"]
        ).copy()
        dummies = pd.get_dummies(d["county_code"], drop_first=True, dtype=float)
        dummies.columns = [f"cty_{str(c)}" for c in dummies.columns]
        d = pd.concat([d, dummies], axis=1)
        covcols = ["I_z", exposure] + list(extra) + list(dummies.columns)
        d["Ix"] = d["I_z"] * d[exposure]
        covcols = ["I_z", exposure, "Ix"] + list(extra) + list(dummies.columns)
        gs = gdf[gdf["geoid_clean"].isin(set(d["geoid_clean"]))].reset_index(drop=True)
        for wk, model in [("queen_lag", "lag"), ("knn6_error", "error"), ("knn10_error", "error")]:
            if wk == "queen_lag":
                w = weights.Queen.from_dataframe(gs.reset_index(), ids="geoid_clean")
            else:
                w = weights.KNN.from_dataframe(gs.reset_index(), ids="geoid_clean", k=int(wk[3:].split("_")[0]))
            w.transform = "r"
            d2 = d.set_index("geoid_clean").loc[w.id_order].reset_index()
            X = d2[covcols].astype(float).values
            y = d2[ycol].astype(float).values
            fit = spreg.ML_Lag(y, X, w.sparse) if model == "lag" else spreg.ML_Error(y, X, w.sparse)
            lam_i = len(covcols) + 1
            np.random.seed(int(v2.SEED))
            resid = fit.e_filtered.flatten() if model == "error" else fit.u.flatten()
            mi = Moran(resid, w, permutations=999)
            param = "rho" if model == "lag" else "lambda"
            param_val = float(np.asarray(fit.betas[lam_i]).item())
            param_se = float(fit.std_err[lam_i])
            param_p = float(fit.z_stat[lam_i][1])
            rows.append({
                "label": label,
                "model": "ML_Lag" if model == "lag" else "ML_Error",
                "weights": wk,
                "se_type": "classical ML (non-HC3)",
                "n": int(len(d2)),
                "theta": float(np.asarray(fit.betas[3]).item()),
                "theta_se": float(fit.std_err[3]),
                "theta_p": float(fit.z_stat[3][1]),
                param: param_val,
                f"{param}_se": param_se,
                f"{param}_p": param_p,
                "spatial_param": param,
                "resid_moran_I": float(mi.I),
                "resid_moran_p": float(mi.p_sim),
                "n_neighbors_mean": float(w.mean_neighbors),
                "n_components": int(w.n_components),
                "islands": len(w.islands),
            })
    return rows


def lbw_proxy_sensitivity(city, cv):
    """Residualized-intent and demographic-by-exposure sensitivity for LBW."""
    rows = []
    for scope, df, exclude, county_fe in [
        ("City", city, (), False),
        ("CV", cv, (SE_COUNTY,), True),
    ]:
        d = df.copy()
        dd = d.dropna(subset=["I_z", *DEMOGRAPHICS]).copy()
        Xd = np.column_stack(
            [np.ones(len(dd))] + [dd[c].astype(float).values for c in DEMOGRAPHICS]
        )
        b = np.linalg.lstsq(Xd, dd["I_z"].astype(float).values, rcond=None)[0]
        d["I_resid"] = np.nan
        d.loc[dd.index, "I_resid"] = dd["I_z"].values - Xd @ b
        d["I_z"] = d["I_resid"]
        rec = fit_core(
            d, "Y_lbw", "tci_z", tuple(DEMOGRAPHICS),
            county_fe=county_fe, exclude_counties=exclude,
        )
        suffix = " + county FE" if county_fe else ""
        rec["label"] = f"{scope} LBW, residualized I, demographics{suffix}"
        rows.append(rec)

        d = df.copy()
        for c in DEMOGRAPHICS:
            d[f"{c}_xE"] = d[c].astype(float) * d["tci_z"].astype(float)
        extra = list(DEMOGRAPHICS) + [f"{c}_xE" for c in DEMOGRAPHICS]
        rec = fit_core(
            d, "Y_lbw", "tci_z", extra,
            county_fe=county_fe, exclude_counties=exclude,
        )
        rec["label"] = f"{scope} LBW, demographic x exposure{suffix}"
        rows.append(rec)
    return rows


def describe(df, label, counties):
    keys = [
        ("checkup_crudeprev", "PLACES routine checkup (%)"),
        ("lpa_crudeprev", "PLACES leisure-time physical inactivity (%)"),
        ("lbw", "CalEnviroScreen low birth weight (%)"),
        ("commute_time", "ACS mean commute time (minutes)"),
        ("poverty_rate", "ACS poverty rate (%)"),
        ("uninsured_rate", "ACS uninsured rate (%)"),
        ("tci_anchor", "2020-anchored TCI 2024 (z-sum)"),
        ("delta_tci_anchor", "ΔTCI 2020→2024 (anchored z-sum)"),
        ("checkup_ci_width", "PLACES checkup 95% CI width (pp)"),
    ]
    rows = []
    for c, lab in keys:
        if c not in df.columns:
            continue
        s = pd.to_numeric(df[c], errors="coerce")
        rows.append({
            "scope": label, "measure": lab, "n": int(s.notna().sum()),
            "mean": float(s.mean()), "sd": float(s.std(ddof=1)),
        })
    return {
        "scope": label, "counties": counties, "n_rows": int(len(df)),
        "rows": rows,
        "implied_se": float(df["checkup_ci_width"].mean() / 3.92),
    }


# ---------------------------------------------------------------------------
# Run the analysis
# ---------------------------------------------------------------------------
def main():
    city = load_city()
    city_geoids = set(city["geoid_clean"].astype(str).str.zfill(11))
    cv = load_cv(city_geoids)

    # ---- descriptive scope ----
    city_desc = describe(city, "Fresno city", 1)
    cv_desc = describe(cv, "Central Valley", int(cv["county_name"].nunique()))
    city_wide_2020 = pd.read_csv(DATA / "acs_wide_2020.csv")
    city_wide_2020["geoid_clean"] = city_wide_2020["geoid_clean"].astype(str).str.zfill(11)
    city_wide_2020 = city_wide_2020[
        city_wide_2020["geoid_clean"].isin(set(city["geoid_clean"]))
    ].copy()
    for c in COMPONENTS:
        city_wide_2020[c] = pd.to_numeric(city_wide_2020[c], errors="coerce")
    cv_wide_2020 = pd.read_csv(DATA / "central_valley" / "acs_wide_2020.csv")
    cv_wide_2020["geoid_clean"] = cv_wide_2020["geoid_clean"].astype(str).str.zfill(11)
    cv_wide_2020 = cv_wide_2020[
        cv_wide_2020["geoid_clean"].isin(set(cv["geoid_clean"]))
    ].copy()
    for c in COMPONENTS:
        cv_wide_2020[c] = pd.to_numeric(cv_wide_2020[c], errors="coerce")
    anchor_2020 = {}
    for scope, d20 in [("Fresno city", city_wide_2020), ("Central Valley", cv_wide_2020)]:
        anchor_2020[scope] = {
            c: {
                "n": int(d20[c].notna().sum()),
                "mean": float(d20[c].dropna().mean()),
                "sd_ddof0": float(d20[c].dropna().std(ddof=0)),
            }
            for c in COMPONENTS
        }

    # ---- MRP precision ----
    city_precision = precision_rows(city, "Fresno city")
    cv_precision = precision_rows(cv, "Central Valley")
    county_precision_rows = county_precision(cv)
    cv_gdf = gpd.read_file(CV_TRACT_SHP)
    cv_gdf["geoid_clean"] = cv_gdf["GEOID"].astype(str).str.zfill(11)
    city_gdf = gpd.read_file(v2.TRACT_SHP)
    city_gdf["geoid_clean"] = city_gdf["GeoID"].astype(str).str.zfill(11)
    cv_gdf_proj = cv_gdf.to_crs(3310)
    area_by_code = (
        cv_gdf_proj.assign(county_code=cv_gdf_proj["geoid_clean"].str[2:5])
        .dissolve(by="county_code")
        .geometry.area / 1e6
    ).to_dict()
    county_uncertainty_rows = county_precision_uncertainty(
        county_precision_rows, cv, area_by_code
    )
    city_q4_uncertainty = city_q4_precision_uncertainty(city_precision, city)
    multi_unc = [r for r in county_uncertainty_rows if r["n"] > 1]
    flagged_unc = [r for r in multi_unc if r["se_gt_sd"]]
    unflagged_unc = [r for r in multi_unc if not r["se_gt_sd"]]
    rho, rho_p = spearmanr(
        [r["n"] for r in multi_unc], [r["se_sd_ratio"] for r in multi_unc]
    )
    try:
        logit_y = np.array([int(r["se_gt_sd"]) for r in multi_unc], dtype=float)
        logit_X = sm.add_constant(
            np.log(np.array([r["n"] for r in multi_unc], dtype=float)),
            has_constant="add",
        )
        logit_fit = sm.Logit(logit_y, logit_X).fit(disp=0)
        logit_summary = {
            "coef_log_n": float(logit_fit.params[1]),
            "p_log_n": float(logit_fit.pvalues[1]),
            "pseudo_r2": float(logit_fit.prsquared),
        }
    except Exception as exc:
        logit_summary = {"error": str(exc)}
    county_size_summary = {
        "flagged_count": int(len(flagged_unc)),
        "flagged_counties": [r["county"] for r in flagged_unc],
        "flagged_tract_counts": [int(r["n"]) for r in flagged_unc],
        "flagged_n_mean": float(np.mean([r["n"] for r in flagged_unc])),
        "unflagged_n_mean": float(np.mean([r["n"] for r in unflagged_unc])),
        "flagged_n_median": float(np.median([r["n"] for r in flagged_unc])),
        "unflagged_n_median": float(np.median([r["n"] for r in unflagged_unc])),
        "flagged_mean_area_km2": float(np.mean([r["area_km2"] for r in flagged_unc])),
        "unflagged_mean_area_km2": float(np.mean([r["area_km2"] for r in unflagged_unc])),
        "flagged_mean_population_per_tract": float(
            np.mean([r["mean_population_per_tract"] for r in flagged_unc])
        ),
        "unflagged_mean_population_per_tract": float(
            np.mean([r["mean_population_per_tract"] for r in unflagged_unc])
        ),
        "chi_ci_overlap_count": int(sum(r["se_in_chi_ci"] for r in flagged_unc)),
        "chi_p_sd_below_se_min": float(min(r["chi_p_sd_below_se"] for r in flagged_unc)),
        "chi_p_sd_below_se_max": float(max(r["chi_p_sd_below_se"] for r in flagged_unc)),
        "spearman_n_vs_se_sd_ratio": {"rho": float(rho), "p": float(rho_p)},
        "logit_se_gt_sd_on_log_n": logit_summary,
        "note": (
            "The chi-square and bootstrap checks describe finite-sample uncertainty in "
            "observed tract SD; they are not formal MRP variance tests."
        ),
    }

    # ---- demographic-composition variance shares ----
    city_labels = {
        "PLACES routine checkup": "checkup_crudeprev",
        "PLACES dental visit": "dental_crudeprev",
        "PLACES colorectal screening": "colon_screen_crudeprev",
        "PLACES leisure-time physical inactivity (LPA)": "lpa_crudeprev",
        "CalEnviroScreen low birth weight": "lbw",
        "CalEnviroScreen asthma ED rate": "asthma",
        "CalEnviroScreen CVD ED rate": "cvd",
        "TCI 2024 (standardized)": "tci_z",
        "ΔTCI 2020→2024 (standardized)": "delta_tci_z",
    }
    cv_labels = {
        "PLACES routine checkup": "checkup_crudeprev",
        "PLACES dental visit": "dental_crudeprev",
        "PLACES colorectal screening": "colon_screen_crudeprev",
        "PLACES leisure-time physical inactivity (LPA)": "lpa_crudeprev",
        "CalEnviroScreen low birth weight": "lbw",
        "CalEnviroScreen asthma ED rate": "asthma",
        "CalEnviroScreen CVD ED rate": "cvd",
        "TCI 2024 (standardized)": "tci_z",
        "ΔTCI 2020→2024 (standardized)": "delta_tci_z",
    }
    city_r2 = {lab: r2_demographics(city, col) for lab, col in city_labels.items()}
    cv_r2 = {lab: r2_cv_components(cv, col) for lab, col in cv_labels.items()}

    # ---- model collections ----
    city_models = {}
    cv_models = {}

    def add(store, label, df, ycol, exposure, extra=(), county_fe=False, exclude_counties=()):
        rec = fit_core(df, ycol, exposure, extra, county_fe=county_fe, exclude_counties=exclude_counties)
        rec["label"] = label
        rec["outcome"] = ycol
        rec["exposure"] = exposure
        rec["extra_n"] = len(list(extra))
        rec["county_fe"] = bool(county_fe)
        store[label] = rec
        return rec

    # Fresno city baseline, composition, campus, physical access
    add(city_models, "City checkup, TCI, unadjusted", city, "Y_checkup", "tci_z")
    add(city_models, "City checkup, ΔTCI, unadjusted", city, "Y_checkup", "delta_tci_z")
    add(city_models, "City checkup, TCI, demographics", city, "Y_checkup", "tci_z", DEMOGRAPHICS)
    add(city_models, "City checkup, TCI, demographics, no campus", city[~city["campus"]], "Y_checkup", "tci_z", DEMOGRAPHICS)
    add(city_models, "City checkup, ΔTCI, demographics", city, "Y_checkup", "delta_tci_z", DEMOGRAPHICS)
    add(city_models, "City LBW, TCI, unadjusted", city, "Y_lbw", "tci_z")
    add(city_models, "City LBW, TCI, demographics", city, "Y_lbw", "tci_z", DEMOGRAPHICS)
    add(city_models, "City LBW, TCI, demographics, no campus", city[~city["campus"]], "Y_lbw", "tci_z", DEMOGRAPHICS)
    add(city_models, "City LBW, ΔTCI, unadjusted", city, "Y_lbw", "delta_tci_z")
    add(city_models, "City LBW, ΔTCI, demographics", city, "Y_lbw", "delta_tci_z", DEMOGRAPHICS)
    for exp, name in [
        ("transit_friction", "Transit supply friction"),
        ("headway_friction", "Median headway friction"),
        ("tci_physical", "Physical-access TCI"),
    ]:
        add(city_models, f"City checkup, {name}, unadjusted", city, "Y_checkup", exp)
        add(city_models, f"City checkup, {name}, demographics", city, "Y_checkup", exp, DEMOGRAPHICS)
        add(city_models, f"City LBW, {name}, unadjusted", city, "Y_lbw", exp)
        add(city_models, f"City LBW, {name}, demographics", city, "Y_lbw", exp, DEMOGRAPHICS)
        add(city_models, f"City checkup, {name}, demographics, no campus", city[~city["campus"]], "Y_checkup", exp, DEMOGRAPHICS)

    # Central Valley: no county FE and with county FE / county poverty
    add(cv_models, "CV checkup, TCI, unadjusted", cv, "Y_checkup", "tci_z")
    add(cv_models, "CV checkup, ΔTCI, unadjusted", cv, "Y_checkup", "delta_tci_z")
    add(cv_models, "CV checkup, TCI, demographics", cv, "Y_checkup", "tci_z", DEMOGRAPHICS)
    add(cv_models, "CV checkup, TCI, demographics + county poverty", cv, "Y_checkup", "tci_z", DEMOGRAPHICS + ["county_poverty_rate"])
    add(cv_models, "CV checkup, TCI, demographics + county FE", cv, "Y_checkup", "tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])
    add(cv_models, "CV checkup, TCI, demographics + county FE, no campus", cv[~cv["campus"]], "Y_checkup", "tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])
    add(cv_models, "CV checkup, ΔTCI, demographics", cv, "Y_checkup", "delta_tci_z", DEMOGRAPHICS)
    add(cv_models, "CV checkup, ΔTCI, demographics + county FE", cv, "Y_checkup", "delta_tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])

    add(cv_models, "CV LBW, TCI, unadjusted", cv, "Y_lbw", "tci_z")
    add(cv_models, "CV LBW, ΔTCI, unadjusted", cv, "Y_lbw", "delta_tci_z")
    add(cv_models, "CV LBW, TCI, demographics", cv, "Y_lbw", "tci_z", DEMOGRAPHICS)
    add(cv_models, "CV LBW, TCI, demographics + county poverty", cv, "Y_lbw", "tci_z", DEMOGRAPHICS + ["county_poverty_rate"])
    add(cv_models, "CV LBW, TCI, demographics + county FE", cv, "Y_lbw", "tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])
    add(cv_models, "CV LBW, TCI, demographics + county FE, no campus", cv[~cv["campus"]], "Y_lbw", "tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])
    add(cv_models, "CV LBW, ΔTCI, demographics", cv, "Y_lbw", "delta_tci_z", DEMOGRAPHICS)
    add(cv_models, "CV LBW, ΔTCI, demographics + county FE", cv, "Y_lbw", "delta_tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])

    for y, name in [("Y_dental", "dental"), ("Y_colon", "colorectal"), ("Y_asthma", "asthma"), ("Y_cvd", "CVD")]:
        add(cv_models, f"CV {name}, TCI, demographics", cv, y, "tci_z", DEMOGRAPHICS)
        add(cv_models, f"CV {name}, TCI, demographics + county FE", cv, y, "tci_z", DEMOGRAPHICS, county_fe=True, exclude_counties=[SE_COUNTY])

    # ---- Central Valley spatial-error mean-model sensitivity ----
    cv_spatial_error_rows = cv_spatial_error_models(cv, cv_gdf)
    city_lbw_spatial_row = spatial_error_model(
        city, city_gdf, "City LBW, TCI, demographics",
        "Y_lbw", "tci_z", tuple(DEMOGRAPHICS), False, (),
    )
    spatial_error_rows = [city_lbw_spatial_row] + cv_spatial_error_rows
    spatial_alt_rows = spatial_alternative_models(cv, cv_gdf)
    lbw_proxy_rows = lbw_proxy_sensitivity(city, cv)

    # ---- city/CV overlap audit ----
    overlap = cv[cv["is_city"]].merge(
        city[["geoid_clean", "checkup_crudeprev", "lpa_crudeprev", "commute_time", "poverty_rate", "uninsured_rate"]],
        on="geoid_clean", suffixes=("_cv", "_city"), how="left",
    )
    overlap_audit = {
        "n_city_tracts_in_cv": int(len(overlap)),
        "checkup_max_abs_diff": float((overlap["checkup_crudeprev_cv"] - overlap["checkup_crudeprev_city"]).abs().max()),
        "lpa_max_abs_diff": float((overlap["lpa_crudeprev_cv"] - overlap["lpa_crudeprev_city"]).abs().max()),
        "raw_component_max_abs_diff": {
            c: float((overlap[f"{c}_cv"] - overlap[f"{c}_city"]).abs().max()) for c in COMPONENTS
        },
        "note": "Raw ACS components match; TCI anchors differ because each scope standardizes its components to its own 2020 tract distribution.",
    }

    # ---- GTFS descriptive summary and correlations ----
    transit = {
        "stops_total": 1480,
        "stops_inside_city": 1466,
        "stops_unmapped": 14,
        "tracts": 136,
        "tracts_zero_weekday_departures": int((city["weekday_departures"] == 0).sum()),
        "tracts_with_headway": int(city["median_stop_headway_min"].notna().sum()),
        "weekday_departures_mean": float(city["weekday_departures"].mean()),
        "weekday_departures_sd": float(city["weekday_departures"].std(ddof=1)),
        "departures_per_1000_pop_mean": float(city["departures_per_1000_pop"].mean()),
        "departures_per_1000_pop_sd": float(city["departures_per_1000_pop"].std(ddof=1)),
        "median_headway_mean": float(city["median_stop_headway_min"].mean()),
        "median_headway_sd": float(city["median_stop_headway_min"].std(ddof=1)),
        "median_headway_min": float(city["median_stop_headway_min"].min()),
        "median_headway_max": float(city["median_stop_headway_min"].max()),
    }
    corr_cols = ["commute_time", "departures_per_1000_pop", "transit_friction", "headway_friction", "tci_z", "tci_physical"]
    transit_corr = city[corr_cols].corr().round(4)

    width_correlations = {
        "Fresno city": {
            "checkup_width_vs_checkup": float(city["checkup_ci_width"].corr(city["checkup_crudeprev"])),
            "checkup_width_vs_tci": float(city["checkup_ci_width"].corr(city["tci_z"])),
            "lpa_width_vs_lpa": float(city["lpa_ci_width"].corr(city["lpa_crudeprev"])),
            "lpa_width_vs_tci": float(city["lpa_ci_width"].corr(city["tci_z"])),
        },
        "Central Valley": {
            "checkup_width_vs_checkup": float(cv["checkup_ci_width"].corr(cv["checkup_crudeprev"])),
            "checkup_width_vs_tci": float(cv["checkup_ci_width"].corr(cv["tci_z"])),
            "lpa_width_vs_lpa": float(cv["lpa_ci_width"].corr(cv["lpa_crudeprev"])),
            "lpa_width_vs_tci": float(cv["lpa_ci_width"].corr(cv["tci_z"])),
        },
    }

    # ---- campus details ----
    campus_row = city.loc[city["campus"]].iloc[0]
    campus_info = {
        "geoid_clean": CAMPUS_GEOID,
        "pct_age18_24": float(campus_row["pct_age18_24"]),
        "checkup_crudeprev": float(campus_row["checkup_crudeprev"]),
        "lpa_crudeprev": float(campus_row["lpa_crudeprev"]),
        "lbw_missing": bool(pd.isna(campus_row["lbw"])),
        "in_cv": bool(CAMPUS_GEOID in set(cv["geoid_clean"])),
        "city_checkup_demographic_r2_full": float(r2_demographics(city, "checkup_crudeprev")["r2"]),
        "city_checkup_demographic_r2_no_campus": float(r2_demographics(city[~city["campus"]], "checkup_crudeprev")["r2"]),
        "city_checkup_cv_r2_full": float(r2_demographics(city, "checkup_crudeprev")["cv_r2"]),
        "city_checkup_cv_r2_no_campus": float(r2_demographics(city[~city["campus"]], "checkup_crudeprev")["cv_r2"]),
    }

    # ---- demographic-adjusted residual dispersion in raw outcome units ----
    city_check = city_models["City checkup, TCI, demographics"]
    cv_check = cv_models["CV checkup, TCI, demographics + county FE"]
    city_raw_sd = float(city["checkup_crudeprev"].std(ddof=1))
    cv_raw_sd = float(cv["checkup_crudeprev"].std(ddof=1))
    adjusted_resid_raw = {
        "Fresno city": {
            "raw_checkup_sd": city_raw_sd,
            "overall_standardized": city_check["leverage_resid_sd"],
            "overall_pp": city_check["leverage_resid_sd"] * city_raw_sd,
            "quartiles_pp": {q: v * city_raw_sd for q, v in city_check["leverage_resid_sd_by_quartile"].items()},
        },
        "Central Valley": {
            "raw_checkup_sd": cv_raw_sd,
            "overall_standardized": cv_check["leverage_resid_sd"],
            "overall_pp": cv_check["leverage_resid_sd"] * cv_raw_sd,
            "quartiles_pp": {q: v * cv_raw_sd for q, v in cv_check["leverage_resid_sd_by_quartile"].items()},
        },
    }
    for r in city_precision:
        if r["quartile"] != "All":
            r["adjusted_resid_sd_pp"] = adjusted_resid_raw["Fresno city"]["quartiles_pp"].get(r["quartile"])
    for r in cv_precision:
        if r["quartile"] != "All":
            r["adjusted_resid_sd_pp"] = adjusted_resid_raw["Central Valley"]["quartiles_pp"].get(r["quartile"])

    # ---- assemble JSON payload ----
    payload = {
        "meta": {
            "version": "3.0",
            "date": "2026-12-19",
            "city_tracts": int(len(city)),
            "cv_analysis_tracts": int(len(cv)),
            "cv_ces_tracts": 1583,
            "cv_counties": int(cv["county_name"].nunique()),
            "sierra_tracts": int((cv["county_code"] == SE_COUNTY).sum()),
            "unit": "census tract (2020 boundaries)",
        },
        "city_descriptives": city_desc,
        "cv_descriptives": cv_desc,
        "anchor_2020": anchor_2020,
        "city_mrp_precision": city_precision,
        "cv_mrp_precision": cv_precision,
        "county_mrp_precision": county_precision_rows,
        "county_precision_uncertainty": county_uncertainty_rows,
        "city_q4_precision_uncertainty": city_q4_uncertainty,
        "county_size_summary": county_size_summary,
        "cv_spatial_error": cv_spatial_error_rows,
        "city_lbw_spatial_error": city_lbw_spatial_row,
        "spatial_error_all": spatial_error_rows,
        "spatial_alternatives": spatial_alt_rows,
        "lbw_proxy_sensitivity": lbw_proxy_rows,
        "city_demographic_r2": city_r2,
        "cv_demographic_r2": cv_r2,
        "city_models": city_models,
        "cv_models": cv_models,
        "overlap_audit": overlap_audit,
        "transit": transit,
        "transit_correlations": {a: {b: float(transit_corr.loc[a, b]) for b in transit_corr.columns} for a in transit_corr.index},
        "mrp_width_correlations": width_correlations,
        "adjusted_residual_raw": adjusted_resid_raw,
        "campus": campus_info,
    }

    def json_default(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        return str(o)

    with open(OUT / "v3_regression_outputs.json", "w") as fh:
        json.dump(payload, fh, indent=2, default=json_default)

    # ---- table CSV files ----
    pd.DataFrame(city_precision + cv_precision).to_csv(OUT / "v3_table_mrp_precision.csv", index=False)
    pd.DataFrame(county_precision_rows).to_csv(OUT / "v3_table_county_precision.csv", index=False)
    pd.DataFrame(county_uncertainty_rows).to_csv(OUT / "v3_table_county_precision_uncertainty.csv", index=False)
    pd.DataFrame([city_q4_uncertainty]).to_csv(OUT / "v3_table_city_q4_precision_uncertainty.csv", index=False)
    pd.DataFrame(spatial_error_rows).to_csv(OUT / "v3_table_spatial_error.csv", index=False)
    alt_export = []
    for r in spatial_alt_rows:
        param = r["spatial_param"]
        alt_export.append({
            "label": r["label"], "model": r["model"], "weights": r["weights"],
            "se_type": r["se_type"], "n": r["n"], "theta": r["theta"],
            "theta_se": r["theta_se"], "theta_p": r["theta_p"],
            "spatial_param_name": param, "spatial_param": r[param],
            "spatial_param_se": r[f"{param}_se"], "spatial_param_p": r[f"{param}_p"],
            "resid_moran_I": r["resid_moran_I"], "resid_moran_p": r["resid_moran_p"],
            "n_neighbors_mean": r["n_neighbors_mean"],
            "n_components": r["n_components"], "islands": r["islands"],
        })
    pd.DataFrame(alt_export).to_csv(OUT / "v3_table_spatial_alternatives.csv", index=False)
    pd.DataFrame(lbw_proxy_rows).to_csv(OUT / "v3_table_lbw_proxy_sensitivity.csv", index=False)

    r2_rows = []
    for lab in city_labels:
        c = city_r2[lab]
        v = cv_r2[lab]
        r2_rows.append({
            "outcome": lab,
            "city_n": c["n"], "city_r2": c["r2"], "city_cv_r2": c["cv_r2"],
            "cv_n_demographic": v["n_demographic"], "cv_demographic_r2": v["demographic_r2"],
            "cv_demographic_cv_r2": v["demographic_cv_r2"],
            "cv_county_fe_r2": v["county_fe_r2"], "cv_combined_r2": v["combined_r2"],
        })
    pd.DataFrame(r2_rows).to_csv(OUT / "v3_table_demographic_r2.csv", index=False)

    # Main model tables
    checkup_keys = [
        "City checkup, TCI, demographics",
        "City checkup, TCI, demographics, no campus",
        "City checkup, ΔTCI, demographics",
        "CV checkup, TCI, demographics",
        "CV checkup, TCI, demographics + county poverty",
        "CV checkup, TCI, demographics + county FE",
        "CV checkup, TCI, demographics + county FE, no campus",
        "CV checkup, ΔTCI, demographics + county FE",
    ]
    lbw_keys = [
        "City LBW, TCI, demographics",
        "City LBW, TCI, demographics, no campus",
        "CV LBW, TCI, demographics",
        "CV LBW, TCI, demographics + county poverty",
        "CV LBW, TCI, demographics + county FE",
        "CV LBW, TCI, demographics + county FE, no campus",
        "CV LBW, ΔTCI, demographics",
        "CV LBW, ΔTCI, demographics + county FE",
    ]
    physical_keys = [
        "City checkup, Transit supply friction, demographics",
        "City LBW, Transit supply friction, demographics",
        "City checkup, Median headway friction, demographics",
        "City LBW, Median headway friction, demographics",
        "City checkup, Physical-access TCI, demographics",
        "City LBW, Physical-access TCI, demographics",
    ]
    campus_keys = [
        "City checkup, TCI, demographics",
        "City checkup, TCI, demographics, no campus",
        "City checkup, Transit supply friction, demographics",
        "City checkup, Transit supply friction, demographics, no campus",
        "City LBW, TCI, demographics",
        "City LBW, TCI, demographics, no campus",
        "CV checkup, TCI, demographics + county FE",
        "CV checkup, TCI, demographics + county FE, no campus",
        "CV LBW, TCI, demographics + county FE",
        "CV LBW, TCI, demographics + county FE, no campus",
    ]

    def models_frame(keys, store):
        rows = []
        for key in keys:
            rec = store[key]
            q = rec["leverage_resid_sd_by_quartile"]
            rows.append({
                "label": key,
                "n": rec["n"],
                "theta": rec["theta"],
                "theta_se": rec["theta_se"],
                "theta_p": rec["theta_p"],
                "theta_ci_lo": rec["theta_ci_lo"],
                "theta_ci_hi": rec["theta_ci_hi"],
                "bp_p": rec["bp_p"],
                "levene_p": rec["levene_p"],
                "resid_sd_q1": q.get("Q1"),
                "resid_sd_q4": q.get("Q4"),
                "gamma1": rec["gamma1"],
                "gamma1_se": rec["gamma1_se"],
                "gamma1_p": rec["gamma1_p"],
                "gamma1_usable": rec["gamma1_usable"],
                "precision_loss": rec["precision_loss"],
                "bfgs_success": rec["bfgs_success"],
                "grad_norm": rec["grad_norm"],
                "r2": rec["r2"],
                "vif_I": rec.get("vif_I"),
                "vif_E": rec.get("vif_E"),
                "vif_IE": rec.get("vif_IE"),
            })
        return pd.DataFrame(rows)

    checkup_df = models_frame(checkup_keys, city_models | cv_models)
    lbw_df = models_frame(lbw_keys, city_models | cv_models)
    physical_df = models_frame(physical_keys, city_models)
    campus_df = models_frame(campus_keys, city_models | cv_models)
    unadjusted_keys = [
        "City checkup, TCI, unadjusted",
        "City checkup, ΔTCI, unadjusted",
        "City LBW, TCI, unadjusted",
        "City LBW, ΔTCI, unadjusted",
        "CV checkup, TCI, unadjusted",
        "CV checkup, ΔTCI, unadjusted",
        "CV LBW, TCI, unadjusted",
        "CV LBW, ΔTCI, unadjusted",
        "City checkup, Transit supply friction, unadjusted",
        "City LBW, Transit supply friction, unadjusted",
        "City checkup, Median headway friction, unadjusted",
        "City LBW, Median headway friction, unadjusted",
        "City checkup, Physical-access TCI, unadjusted",
        "City LBW, Physical-access TCI, unadjusted",
    ]
    unadjusted_df = models_frame(unadjusted_keys, city_models | cv_models)
    checkup_df.to_csv(OUT / "v3_table_adjusted_checkup.csv", index=False)
    lbw_df.to_csv(OUT / "v3_table_lbw.csv", index=False)
    physical_df.to_csv(OUT / "v3_table_physical.csv", index=False)
    campus_df.to_csv(OUT / "v3_table_campus.csv", index=False)
    unadjusted_df.to_csv(OUT / "v3_table_unadjusted.csv", index=False)

    # Appendix: Central Valley outcomes
    cv_outcome_keys = []
    for name in ["checkup", "LBW", "dental", "colorectal", "asthma", "CVD"]:
        for suffix in ["demographics", "demographics + county FE"]:
            key = f"CV {name}, TCI, {suffix}"
            if key in cv_models:
                cv_outcome_keys.append(key)
    cv_outcome_df = models_frame(cv_outcome_keys, cv_models)
    cv_outcome_df.to_csv(OUT / "v3_table_cv_outcomes.csv", index=False)

    transit_corr.to_csv(OUT / "v3_table_transit_correlations.csv")

    # ---- Markdown regression record ----
    def md_table(headers, rows):
        out = ["| " + " | ".join(headers) + " |"]
        out.append("|" + "|".join(["---"] * len(headers)) + "|")
        for row in rows:
            out.append("| " + " | ".join(str(x) for x in row) + " |")
        return "\n".join(out)

    def f(x, d=3):
        if x is None or (isinstance(x, float) and not np.isfinite(x)):
            return "—"
        return f"{x:.{d}f}"

    def p(x):
        if x is None or (isinstance(x, float) and not np.isfinite(x)):
            return "—"
        return "< .001" if x < 0.001 else f"{x:.3f}"

    def mdesc(d, scope):
        out = []
        for r in d["rows"]:
            out.append((scope, r["measure"], r["n"], f"{r['mean']:.2f} ({r['sd']:.2f})"))
        return out

    lines = [
        "# Version 3 regression and diagnostic outputs",
        "",
        "Date: 2026-12-19. Unit: census tract (2020 boundaries). Outcomes are ",
        "standardized within each analysis scope and oriented so higher is better; ",
        "the intent proxy I is standardized inverse PLACES leisure-time physical inactivity. ",
        "`SE = mean PLACES 95% CI width / 3.92` is a diagnostic approximation, not a formal ",
        "posterior variance. BP and Levene tests after adjustment use leverage-adjusted ",
        "residuals e_i / sqrt(1 - h_ii). County FE models drop Sierra County (one tract) ",
        "because its single tract has leverage 1. BFGS precision-loss solutions with gradient ",
        "norm < 1e-3 are marked with a dagger and are not interpreted as variance-compression evidence.",
        "",
        "## 1. Analysis scope",
        "",
        md_table(["Scope", "n tracts", "Counties", "Implied SE"], [
            ("Fresno city", city_desc["n_rows"], city_desc["counties"], f(city_desc["implied_se"])),
            ("Central Valley", cv_desc["n_rows"], cv_desc["counties"], f(cv_desc["implied_se"])),
        ]),
        "",
        "### Descriptive statistics",
        md_table(["Scope", "Measure", "n", "Mean (SD)"], mdesc(city_desc, "Fresno city") + mdesc(cv_desc, "Central Valley")),
        "",
        "### 2020 anchor means (SD) used to standardize components",
        md_table(["Scope", "Component", "n", "Mean", "SD (ddof=0)"],
                 [(scope, c, v["n"], f(v["mean"], 2), f(v["sd_ddof0"], 2))
                  for scope, d in anchor_2020.items() for c, v in d.items()]),
        "",
        "## 2. PLACES MRP interval-width-to-dispersion diagnostic",
        "",
        md_table(["Scope", "Quartile", "n", "Mean checkup (%)", "Observed SD", "Mean CI width", "Implied SE", "SE/SD", "SE > SD", "Adjusted residual SD (pp)"],
                 [(r["scope"], r["quartile"], r["n"], f(r["mean_checkup"], 2), f(r["sd"]), f(r["mean_width"], 2), f(r["implied_se"]), f(r["se_sd_ratio"], 2), "Yes" if r["se_gt_sd"] else "No", f(r.get("adjusted_resid_sd_pp")))
                  for r in city_precision + cv_precision]),
        "",
        "Adjusted residual SD is the leverage-adjusted residual SD after ACS demographics (Fresno city) or demographics + county FE (Central Valley), converted to raw checkup percentage points by multiplying by the scope's raw checkup SD (Fresno city 3.072; Central Valley 3.322). The All rows omit this statistic because the CV adjusted model has fewer complete tracts than the raw checkup distribution (n = 1,572 versus 1,582); the city adjusted and raw samples both have n = 136. The overall adjusted residual SD is "
        f"{adjusted_resid_raw['Fresno city']['overall_pp']:.3f} pp in Fresno city and "
        f"{adjusted_resid_raw['Central Valley']['overall_pp']:.3f} pp in the Central Valley. This compares a post-composition residual dispersion with a marginal interval-derived scale and is descriptive, not a formal variance decomposition.",
        "",
        "### County-level precision (appendix table)",
        "",
        md_table(["County", "n", "County poverty (%)", "Checkup SD", "Implied SE", "SE/SD", "SE > SD"],
                 [(r["county"], r["n"], f(r["county_poverty_rate"], 1), f(r["sd"]), f(r["implied_se"]), f(r["se_sd_ratio"], 3), "Yes" if r["se_gt_sd"] else "No")
                  for r in county_precision_rows]),
        "",
        "### County precision finite-sample audit",
        "",
        md_table(["County", "n", "Checkup SD", "Implied SE", "SE/SD", "Chi-square 95% CI for SD", "One-sided p (SD < SE)", "Bootstrap 95% CI for SD", "SE in chi CI"],
                 [(r["county"], r["n"], f(r["sd"]), f(r["implied_se"]), f(r["se_sd_ratio"], 3),
                   f"{f(r['chi_sd_ci_lo'])} to {f(r['chi_sd_ci_hi'])}",
                   p(r["chi_p_sd_below_se"]),
                   f"{f(r['boot_sd_lo'])} to {f(r['boot_sd_hi'])}",
                   "Yes" if r["se_in_chi_ci"] else "No")
                  for r in county_uncertainty_rows]),
        "",
        (
            f"Flagged counties: {', '.join(county_size_summary['flagged_counties'])}. "
            f"The chi-square 95% CI for SD contains the implied SE in "
            f"{county_size_summary['chi_ci_overlap_count']} of "
            f"{county_size_summary['flagged_count']} flagged counties; one-sided p ranges "
            f"{county_size_summary['chi_p_sd_below_se_min']:.3f} to "
            f"{county_size_summary['chi_p_sd_below_se_max']:.3f}. "
            f"Flagged counties average {county_size_summary['flagged_n_mean']:.1f} tracts "
            f"(median {county_size_summary['flagged_n_median']:.0f}) versus "
            f"{county_size_summary['unflagged_n_mean']:.1f} "
            f"(median {county_size_summary['unflagged_n_median']:.1f}) in the other "
            f"{len(unflagged_unc)} multi-tract counties. "
            f"Mean population per tract is {county_size_summary['flagged_mean_population_per_tract']:.0f} "
            f"in flagged counties and {county_size_summary['unflagged_mean_population_per_tract']:.0f} "
            f"in unflagged counties. "
            f"Spearman tract-count vs SE/SD ratio rho = "
            f"{county_size_summary['spearman_n_vs_se_sd_ratio']['rho']:.2f} "
            f"(p = {county_size_summary['spearman_n_vs_se_sd_ratio']['p']:.3f})."
        ),
        "",
        (
            "The logit association of the SE>SD flag with log tract count is "
            f"coef = {county_size_summary['logit_se_gt_sd_on_log_n'].get('coef_log_n', float('nan')):.3f} "
            f"(p = {county_size_summary['logit_se_gt_sd_on_log_n'].get('p_log_n', float('nan')):.3f}). "
            "These checks treat the across-tract outcome as approximately normal and quantify "
            "finite-sample uncertainty in the observed SD; they are a diagnostic screen, not a formal "
            "MRP variance test."
        ),
        "",
        "### City Q4 finite-sample audit",
        md_table(["Scope", "Quartile", "n", "Checkup SD", "Implied SE", "SE/SD", "Chi-square 95% CI for SD", "One-sided p (SD < SE)", "Bootstrap 95% CI for SD"],
                 [(city_q4_uncertainty["scope"], city_q4_uncertainty["quartile"], city_q4_uncertainty["n"],
                   f(city_q4_uncertainty["sd"]), f(city_q4_uncertainty["implied_se"]),
                   f(city_q4_uncertainty["se_sd_ratio"], 2),
                   f"{f(city_q4_uncertainty['chi_sd_ci_lo'])} to {f(city_q4_uncertainty['chi_sd_ci_hi'])}",
                   p(city_q4_uncertainty["chi_p_sd_below_se"]),
                   f"{f(city_q4_uncertainty['boot_sd_lo'])} to {f(city_q4_uncertainty['boot_sd_hi'])}")]),
        "",
        "The city Q4 chi-square interval and bootstrap interval both contain the implied SE. The Q4 flag is a descriptive interval-width screen, not a formal test of a latent population SD.",
        "",
        "MRP interval-width correlations:",
        "",
        md_table(["Scope", "Width vs checkup", "Width vs TCI", "LPA width vs LPA", "LPA width vs TCI"],
                 [(scope, f"{d['checkup_width_vs_checkup']:.3f}", f"{d['checkup_width_vs_tci']:.3f}",
                   f"{d['lpa_width_vs_lpa']:.3f}", f"{d['lpa_width_vs_tci']:.3f}")
                  for scope, d in width_correlations.items()]),
        "",
        "## 3. Demographic-composition variance shares",
        "",
        md_table(["Outcome", "City n", "City R2", "City CV R2", "CV n", "CV demographic R2", "CV CV R2", "CV county FE R2", "CV combined R2"],
                 [(r["outcome"], r["city_n"], f(r["city_r2"]), f(r["city_cv_r2"]), r["cv_n_demographic"], f(r["cv_demographic_r2"]), f(r["cv_demographic_cv_r2"]), f(r["cv_county_fe_r2"]), f(r["cv_combined_r2"]))
                  for r in r2_rows]),
        "",
        "CV county-FE and combined R2 use n = 1,581 or fewer after dropping Sierra County; the demographic-only CV R2 uses all available tracts. ",
        "",
        "### Intent-proxy VIF diagnostics",
        md_table(["Model", "n", "VIF(I)", "VIF(E)", "VIF(I x E)"],
                 [(label, rec["n"], f(rec.get("vif_I"), 2), f(rec.get("vif_E"), 2), f(rec.get("vif_IE"), 2))
                  for label in [
                      "City checkup, TCI, demographics",
                      "City checkup, ΔTCI, demographics",
                      "City LBW, TCI, demographics",
                      "City LBW, ΔTCI, demographics",
                      "CV checkup, TCI, demographics",
                      "CV checkup, TCI, demographics + county FE",
                      "CV checkup, ΔTCI, demographics + county FE",
                      "CV LBW, TCI, demographics",
                      "CV LBW, TCI, demographics + county FE",
                      "CV LBW, ΔTCI, demographics",
                      "CV LBW, ΔTCI, demographics + county FE",
                  ]
                  for rec in [city_models.get(label) or cv_models.get(label)] if rec]),
        "",
        "VIF(I) is computed from the full OLS design matrix, including county indicators when present. The intent proxy is PLACES MRP and composition-loaded: LPA demographic R2 is .937 in Fresno city (residual variance 6.3%), .862 in the CV with demographics alone (13.8%), and .894 in the CV with demographics plus county FE (10.6%). These diagnostics are descriptive.",
        "",
        "## 4. Adjusted models",
        "",
        "### Checkup",
        md_table(["Model", "n", "theta (SE; p)", "BP p", "Levene p", "Residual SD Q1 to Q4", "gamma1 (p)"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})", p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['resid_sd_q1'])} to {f(r['resid_sd_q4'])}", f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""))
                  for r in checkup_df.to_dict("records")]),
        "",
        "### Low birth weight",
        md_table(["Model", "n", "theta (SE; p)", "BP p", "Levene p", "Residual SD Q1 to Q4", "gamma1 (p)"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})", p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['resid_sd_q1'])} to {f(r['resid_sd_q4'])}", f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""))
                  for r in lbw_df.to_dict("records")]),
        "",
        "### LBW proxy-composition sensitivity",
        md_table(["Model", "n", "theta (SE; p)", "HC3 95% CI", "BP p", "Levene p", "gamma1 (p)", "VIF(I)", "VIF(E)", "VIF(I x E)"],
                 [(r["label"], r["n"],
                   f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})",
                   f"[{f(r.get('theta_ci_lo'))}, {f(r.get('theta_ci_hi'))}]",
                   p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""),
                   f(r.get("vif_I"), 2), f(r.get("vif_E"), 2), f(r.get("vif_IE"), 2))
                  for r in lbw_proxy_rows]),
        "",
        "Residualized-I rows replace `I_z` with the residual from a linear fit on the 12 ACS demographic shares (not re-standardized; the CV model includes county FE); demographic-by-exposure rows add 12 demographic-share x exposure interactions to the original model. These are sensitivity diagnostics: they test whether adjusted LBW attenuation is residual intent or demographic exposure heterogeneity. The X-by-E rows are highly collinear (VIF(E) = 1,087 in the city and 521 in the CV); the residualized-I rows have low VIF(I) (1.19 city, 1.75 CV). Their 95% CIs include the baseline point estimates, so they show inability to isolate residual-intent attenuation, not its absence.",
        "",
        "### Physical-access sensitivity",
        md_table(["Model", "n", "theta (SE; p)", "BP p", "Levene p", "gamma1 (p)"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})", p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""))
                  for r in physical_df.to_dict("records")]),
        "",
        "### Campus-outlier sensitivity",
        md_table(["Model", "n", "theta (SE; p)", "BP p", "Levene p", "gamma1 (p)"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})", p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""))
                  for r in campus_df.to_dict("records")]),
        "",
        "### Central Valley outcomes (appendix)",
        md_table(["Model", "n", "theta (SE; p)", "BP p", "Levene p", "gamma1 (p)"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})", p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""))
                  for r in cv_outcome_df.to_dict("records")]),
        "",
        "### Unadjusted city and CV models (record completeness)",
        md_table(["Model", "n", "theta (SE; p)", "BP p", "Levene p", "gamma1 (p)"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})", p(r["bp_p"]), p(r["levene_p"]),
                   f"{f(r['gamma1'])} ({p(r['gamma1_p'])})" + ("†" if r["precision_loss"] else ""))
                  for r in unadjusted_df.to_dict("records")]),
        "",
        "### Central Valley and Fresno city spatial-error mean-model sensitivity",
        md_table(["Model", "n", "theta (SE; p)", "lambda (SE; p)", "Residual Moran I (p)", "Mean neighbors", "Components / islands"],
                 [(r["label"], r["n"], f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})",
                   f"{f(r['lambda'])} ({f(r['lambda_se'])}; {p(r['lambda_p'])})",
                   f"{f(r['resid_moran_I'])} ({p(r['resid_moran_p'])})",
                   f(r["n_neighbors_mean"], 2), f"{r['n_components']} / {r['islands']}")
                  for r in spatial_error_rows]),
        "",
        "Spatial-error models use Queen contiguity weights, row-standardized, and `spreg.ML_Error`. The analysis frame is reordered to the exact weight-matrix id order before fitting. Model SEs are classical homoskedastic ML SEs, not HC3 robust SEs. Lambda is the spatial-error autoregressive parameter; theta is the intent x exposure interaction; residual Moran I is computed on the spatially whitened ML_Error innovation (`e_filtered`, not the unfiltered `u`) with 999 permutations. These are mean-model sensitivities, not spatial variance tests.",
        "",
        "### Alternative weights and spatial-lag checks (CV county FE)",
        md_table(["Model", "Spatial model", "Weights", "n", "theta (SE; p)", "Spatial parameter (SE; p)", "Residual Moran I (p)"],
                 [(r["label"], r["model"], r["weights"], r["n"],
                   f"{f(r['theta'])} ({f(r['theta_se'])}; {p(r['theta_p'])})",
                   f"{'ρ' if r['spatial_param'] == 'rho' else 'λ'} = {f(r[r['spatial_param']])} ({f(r[r['spatial_param'] + '_se'])}; {p(r[r['spatial_param'] + '_p'])})",
                   f"{f(r['resid_moran_I'])} ({p(r['resid_moran_p'])})")
                  for r in spatial_alt_rows]),
        "",
        "Alternative specifications use row-standardized Queen contiguity for ML_Lag and row-standardized k-NN(6) or k-NN(10) for ML_Error; all models have one connected component and zero islands. Both outcomes preserve the county-FE sign across these specifications. The Queen ML_Lag LBW residual also retains weak directional dependence (Moran's I = -0.025, directional p_sim = .043; two-sided-equivalent .086), and the Queen ML_Lag checkup residual retains weak directional dependence (p = .031; two-sided-equivalent .062); the k-NN ML_Error rows are non-spatial. These p_sim values are directional one-sided pseudo-p values, not doubled two-sided tests. All SEs are classical ML (non-HC3).",
        "",
        "## 5. GTFS physical-access summary",
        "",
        md_table(["Metric", "Value"], [
            ("GTFS stops (total)", transit["stops_total"]),
            ("Stops mapped inside Fresno city", transit["stops_inside_city"]),
            ("Stops outside city boundary", transit["stops_unmapped"]),
            ("City tracts", transit["tracts"]),
            ("Tracts with zero weekday departures", transit["tracts_zero_weekday_departures"]),
            ("Tracts with median headway", transit["tracts_with_headway"]),
            ("Weekday departures, mean (SD)", f"{transit['weekday_departures_mean']:.2f} ({transit['weekday_departures_sd']:.2f})"),
            ("Departures per 1,000 population, mean (SD)", f"{transit['departures_per_1000_pop_mean']:.2f} ({transit['departures_per_1000_pop_sd']:.2f})"),
            ("Median stop headway (minutes), mean (SD)", f"{transit['median_headway_mean']:.2f} ({transit['median_headway_sd']:.2f})"),
            ("Median headway range", f"{transit['median_headway_min']:.2f} to {transit['median_headway_max']:.2f}"),
        ]),
        "",
        "Pairwise correlations among physical-access measures:",
        "",
        transit_corr.to_markdown(),
        "",
        "## 6. Overlap and campus audit",
        "",
        md_table(["Audit item", "Value"], [
            ("City tracts found in CV extract", overlap_audit["n_city_tracts_in_cv"]),
            ("Max checkup difference", overlap_audit["checkup_max_abs_diff"]),
            ("Max LPA difference", overlap_audit["lpa_max_abs_diff"]),
            ("Max raw ACS component differences", overlap_audit["raw_component_max_abs_diff"]),
            ("Campus tract", campus_info["geoid_clean"]),
            ("Campus tract % ages 18-24", f(campus_info["pct_age18_24"], 2)),
            ("Campus tract checkup (%)", f(campus_info["checkup_crudeprev"], 1)),
            ("Campus tract LPA (%)", f(campus_info["lpa_crudeprev"], 1)),
            ("Campus tract LBW missing", campus_info["lbw_missing"]),
            ("City checkup demographic R2, full / no campus", f"{campus_info['city_checkup_demographic_r2_full']:.4f} / {campus_info['city_checkup_demographic_r2_no_campus']:.4f}"),
            ("City checkup demographic CV R2, full / no campus", f"{campus_info['city_checkup_cv_r2_full']:.4f} / {campus_info['city_checkup_cv_r2_no_campus']:.4f}"),
        ]),
        "",
        "## Notes and limitations",
        "",
        "- `SE = mean CI width / 3.92` is an interval-derived diagnostic; PLACES intervals are model-based and not conventional sampling errors.",
        "- The interval-width ratio is a heuristic screen, not a formal resolution floor: shared county/state uncertainty cancels in cross-tract contrasts and empirical-Bayes shrinkage lowers observed dispersion. City Q4 and county `SE > SD` flags are finite-sample sensitive: chi-square SD intervals contain the implied SE for all five counties and city Q4 (one-sided p = .108). The flags are exploratory screens, not independent proof of a structural quirk.",
        "- City and CV TCI anchors are scope-specific: each component is standardized to that scope's 2020 tract distribution. Raw ACS components match across extracts, but anchored TCI values differ across scopes.",
        "- The GTFS feed is a 2026 weekday snapshot; it is not time-aligned with the 2020-2024 ACS panel or 2025 PLACES release.",
        "- Sierra County has a single tract; county-FE models exclude it to avoid leverage = 1 and undefined residual-variance diagnostics.",
        "- Central Valley and city spatial-error models use Queen contiguity weights, row-standardized, `spreg.ML_Error` classical (non-HC3) SEs, and apply to LBW/checkup mean models only; residual Moran I uses the spatially whitened ML_Error innovation `e_filtered` with 999 permutations. Alternative k-NN(6/10) ML_Error and Queen ML_Lag checks for CV county-FE models preserve the LBW and checkup signs; the lag parameter is rho, and they are also sensitivities, not spatial variance tests.",
        "- Seven S2701 sentinel tracts occur in each 2020-2024 S2701 extract (same seven tracts) and lack commute, poverty, and uninsured values in both 2020 and 2024; they are excluded from TCI and ΔTCI. No values were imputed.",
        "- The 2020 ACS 5-year vintage (2016-2020) carries COVID-era weighting and comparability caveats that affect the anchor and ΔTCI; interpret release-to-release differences accordingly.",
        "- 2020 anchors are computed on the 1,582-tract analysis frame, excluding tract 06107004000 (present in CES and ACS but absent from PLACES): commute n = 1,573; poverty and uninsured n = 1,575. The seven sentinel tracts are excluded in both 2020 and 2024.",
        "- City LBW p < .001 in the spatial-error row reflects classical ML SE .081 versus HC3 SE .107 for an unchanged point estimate; it is not evidence that spatial adjustment strengthens the estimate.",
        "- Residual Moran p values in Table A3 are directional one-sided esda permutation p_sim values from 999 permutations (the smaller-tail pseudo-p; not doubled two-sided p-values); the statistic is computed on the ML_Error filtered innovation `e_filtered`. ML_Lag rows in the alternative-weights table use the lag innovation y - rho*Wy - X*beta, not e_filtered.",
        "- LBW proxy-composition sensitivities residualize I on the 12 ACS demographic shares or add 12 demographic-share x exposure interactions. The residualized-intent and demographic-by-exposure rows do not retain a statistically significant negative interaction, and their CIs include the baseline point estimates; adjusted LBW attenuation should be read as attenuation in the MRP intent proxy, not a clean test of residual behavioral intent.",
        "- Unadjusted city and CV model results are included in this markdown record and the JSON (`city_models` and `cv_models`); city robustness results remain in the v2 regression file.",
    ]
    with open(OUT / "v3_regression_outputs.md", "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print("Wrote", OUT / "v3_regression_outputs.json")
    print("Wrote", OUT / "v3_regression_outputs.md")
    print("City n:", len(city), "CV n:", len(cv), "counties:", cv["county_name"].nunique())
    print("City Q4:", [r for r in city_precision if r["scope"] == "Fresno city" and r["quartile"] == "Q4"])
    print("CV counties SE>SD:", [r["county"] for r in county_precision_rows if r["se_gt_sd"]])
    print("City Q4 precision uncertainty:", city_q4_uncertainty)
    print("County precision uncertainty:", county_size_summary)
    print("CV spatial error:", cv_spatial_error_rows)
    print("City LBW spatial error:", city_lbw_spatial_row)
    print("Spatial alternatives:", spatial_alt_rows)
    print("LBW proxy sensitivity:", lbw_proxy_rows)
    print("City campus:", campus_info)


if __name__ == "__main__":
    main()
