#!/usr/bin/env python3
"""Fresno structural-friction v2 analysis.

Reads derived local extracts in data/ (no credentials). Reproduces v1 claims,
fits the tract-level ICAM approximation and direct location-scale variance
models, runs PCA/MOE/outlier/non-PLACES robustness checks, and writes results.
Requires: pandas, numpy, scipy, statsmodels, geopandas, libpysal, esda, spreg
(installed in the spatialml conda environment used for this pilot).
"""
import json
import re
from pathlib import Path

import numpy as np
from scipy.special import logit
import pandas as pd
import scipy.optimize as opt
import statsmodels.api as sm
from scipy.stats import levene, norm, spearmanr, pearsonr, t as tdist
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.outliers_influence import variance_inflation_factor

import geopandas as gpd
import spreg
from esda.moran import Moran
from libpysal.weights import Queen

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs"
TRACT_SHP = DATA / "fresno_city_tracts_2020" / "FresnoCity_censustracts2020.shp"
OUT.mkdir(exist_ok=True)
SEED = 20261219
N_BOOT = 2000
N_BOOT_OUT = 2000
N_MC = 5000
N_MC_OLS = 200

COMPONENTS = ["commute_time", "poverty_rate", "uninsured_rate"]
# Non-redundant ACS 2023 composition covariates (one reference category per additive share).
# Sex: male; age: 65+; race: White non-Hispanic; education: bachelor+.
DEMOGRAPHICS = [
    "pct_female",
    "pct_under18", "pct_age18_24", "pct_age25_44", "pct_age45_64",
    "pct_black", "pct_asian", "pct_hispanic", "pct_other_race",
    "pct_less_hs", "pct_hs_or_ged", "pct_some_college_or_assoc",
]
DEMOGRAPHIC_REFERENCES = {
    "sex": "male", "age": "65 years and older", "race": "White non-Hispanic", "education": "bachelor's degree or higher",
}
DEMOGRAPHIC_LABELS = {
    "pct_female": "% female (reference: male)",
    "pct_under18": "% under 18 (reference: 65+)",
    "pct_age18_24": "% ages 18–24 (reference: 65+)",
    "pct_age25_44": "% ages 25–44 (reference: 65+)",
    "pct_age45_64": "% ages 45–64 (reference: 65+)",
    "pct_black": "% Black (reference: White non-Hispanic)",
    "pct_asian": "% Asian (reference: White non-Hispanic)",
    "pct_hispanic": "% Hispanic (reference: White non-Hispanic)",
    "pct_other_race": "% other race (reference: White non-Hispanic)",
    "pct_less_hs": "% less than high school (reference: bachelor+)",
    "pct_hs_or_ged": "% high school or GED (reference: bachelor+)",
    "pct_some_college_or_assoc": "% some college or associate degree (reference: bachelor+)",
}
OUTCOMES = {
    "checkup_crudeprev": {"label": "PLACES routine checkup", "sign": 1.0, "family": "PLACES MRP"},
    "dental_crudeprev": {"label": "PLACES dental visit", "sign": 1.0, "family": "PLACES MRP"},
    "colon_screen_crudeprev": {"label": "PLACES colorectal screening", "sign": 1.0, "family": "PLACES MRP"},
    "lbw": {"label": "CalEnviroScreen low birth weight", "sign": -1.0, "family": "birth records"},
    "asthma": {"label": "CalEnviroScreen asthma ED rate", "sign": -1.0, "family": "ED administrative"},
    "cvd": {"label": "CalEnviroScreen CVD ED rate", "sign": -1.0, "family": "ED administrative"},
}


def load():
    wide = pd.concat([pd.read_csv(DATA / f"acs_wide_{y}.csv", dtype={"geoid_clean": str}) for y in range(2020, 2025)], ignore_index=True)
    wide["geoid_clean"] = wide["geoid_clean"].str.zfill(11)
    for c in ["commute_time", "commute_time_moe", "poverty_rate", "poverty_rate_moe", "uninsured_rate", "uninsured_rate_moe"]:
        wide[c] = pd.to_numeric(wide[c], errors="coerce")
    places = pd.read_csv(DATA / "places2025_fresno.csv", dtype={"tractfips": str})
    places["tractfips"] = places["tractfips"].str.zfill(11)
    # Preserve CI strings before coercing outcome fields.
    ci_cols = [c for c in places.columns if "95ci" in c]
    for c in places.columns:
        if c not in ["tractfips"] + ci_cols:
            places[c] = pd.to_numeric(places[c], errors="coerce")
    places = places.set_index("tractfips")
    ces = pd.read_csv(DATA / "ces5_fresno.csv", dtype={"geoid_clean": str})
    ces["geoid_clean"] = ces["geoid_clean"].str.zfill(11)
    for c in ces.columns:
        if c != "geoid_clean":
            ces[c] = pd.to_numeric(ces[c], errors="coerce")
    ces = ces.set_index("geoid_clean")
    maps = pd.read_csv(DATA / "city_tracts.csv", dtype={"geoid_clean": str})
    maps["geoid_clean"] = maps["geoid_clean"].str.zfill(11)
    maps = maps.set_index("geoid_clean")
    panel = pd.read_csv(DATA / "acs_panel_raw.csv", dtype={"geoid_clean": str})
    panel["geoid_clean"] = panel["geoid_clean"].str.zfill(11)
    for c in ["mean_commute_time", "no_vehicle", "total_pop_poverty_status", "total_below_poverty", "total_pop_insurance", "pop_uninsured"]:
        panel[c] = pd.to_numeric(panel[c], errors="coerce")
    panel["year"] = panel["year"].astype(int)
    return wide, places, ces, maps, panel


def zscore(x):
    x = pd.Series(x, dtype=float)
    return (x - x.mean()) / x.std(ddof=0)


def parse_ci(s):
    nums = re.findall(r"[-+]?\d*\.?\d+", str(s))
    return (float(nums[0]), float(nums[1])) if len(nums) >= 2 else (np.nan, np.nan)


def prepare(wide, places, ces, maps, panel):
    w = wide.copy()
    s20 = w[w.year == 2020].copy()
    s24 = w[w.year == 2024].copy()
    comp_anchor_20 = {}
    for comp in COMPONENTS:
        mu20 = s20[comp].mean()
        sd20 = s20[comp].std(ddof=0)
        comp_anchor_20[comp] = (mu20, sd20)
        s20[f"za_{comp}"] = (s20[comp] - mu20) / sd20
        s24[f"za_{comp}"] = (s24[comp] - mu20) / sd20
        s24[f"z24_{comp}"] = (s24[comp] - s24[comp].mean()) / s24[comp].std(ddof=0)
    za_cols = [f"za_{c}" for c in COMPONENTS]
    s20["tci_anchor"] = s20[za_cols].sum(axis=1, min_count=3)
    s24["tci_anchor"] = s24[za_cols].sum(axis=1, min_count=3)
    s24["tci_z"] = zscore(s24["tci_anchor"])
    delta = s24.set_index("geoid_clean")["tci_anchor"] - s20.set_index("geoid_clean")["tci_anchor"]
    delta_df = delta.to_frame("delta_tci_anchor")
    delta_df["delta_tci_z"] = zscore(delta_df["delta_tci_anchor"])
    s24 = s24.set_index("geoid_clean")

    # PCA: pooled 2020 + 2024 components anchored to 2020; correlation PCA.
    pool = pd.concat([s20, s24.reset_index()], ignore_index=True)
    comp_vals = pool[za_cols].dropna()
    corr = np.corrcoef(comp_vals.values.T)
    eigval, eigvec = np.linalg.eigh(corr)
    order = np.argsort(eigval)[::-1]
    eigval, eigvec = eigval[order], eigvec[:, order]
    w_signed = eigvec[:, 0] * np.sign(eigvec[:, 0].sum())
    w_abs = np.abs(eigvec[:, 0])
    w_abs = w_abs / w_abs.sum()
    pca_info = {
        "components": COMPONENTS,
        "pc1_eigenvalue": float(eigval[0]),
        "pc1_explained_share": float(eigval[0] / eigval.sum()),
        "pc2_explained_share": float(eigval[1] / eigval.sum()),
        "pc3_explained_share": float(eigval[2] / eigval.sum()),
        "pc1_signed_loadings": dict(zip(COMPONENTS, [float(v) for v in w_signed])),
        "pc1_abs_normalized_weights": dict(zip(COMPONENTS, [float(v) for v in w_abs])),
        "correlation_matrix": {COMPONENTS[i]: {COMPONENTS[j]: float(corr[i, j]) for j in range(3)} for i in range(3)},
    }
    for nm, weights in [("pca_s", w_signed), ("pca_a", w_abs)]:
        s20[nm] = s20[za_cols].values @ weights
        s24[nm] = s24[za_cols].values @ weights
        s24[f"{nm}_z"] = zscore(s24[nm])
        delta_df[f"{nm}_delta"] = s24[nm] - s20.set_index("geoid_clean")[nm]
        delta_df[f"{nm}_delta_z"] = zscore(delta_df[f"{nm}_delta"])

    # Join outcomes, tract metadata and delta measures.
    m = s24.join(places).join(ces).join(maps).join(delta_df)
    m["intent"] = -m["lpa_crudeprev"]
    m["I_z"] = zscore(m["intent"])
    for raw, meta in OUTCOMES.items():
        m[f"Y_{raw}"] = zscore(m[raw] * meta["sign"])
    # Parse primary PLACES CI width.
    ci = pd.Series([parse_ci(v) for v in places["checkup_crude95ci"]], index=places.index)
    m["checkup_ci_low"] = ci.map(lambda t: t[0])
    m["checkup_ci_high"] = ci.map(lambda t: t[1])
    m["checkup_ci_width"] = m["checkup_ci_high"] - m["checkup_ci_low"]
    lpa_ci = pd.Series([parse_ci(v) for v in places["lpa_crude95ci"]], index=places.index)
    m["lpa_ci_low"] = lpa_ci.map(lambda t: t[0])
    m["lpa_ci_high"] = lpa_ci.map(lambda t: t[1])
    m["lpa_ci_width"] = m["lpa_ci_high"] - m["lpa_ci_low"]
    return m, s20, s24.reset_index(), delta_df, pca_info, comp_anchor_20


def cv_r2_ols(y, X, k=10, seed=SEED):
    """Deterministic k-fold cross-validated R² for an OLS design matrix."""
    y = np.asarray(y, float); X = np.asarray(X, float)
    rng = np.random.default_rng(seed)
    folds = np.array_split(rng.permutation(len(y)), k)
    pred = np.empty(len(y))
    for f in folds:
        tr = np.setdiff1d(np.arange(len(y)), f)
        fit = sm.OLS(y[tr], X[tr]).fit()
        pred[f] = fit.predict(X[f])
    return float(1.0 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2))


# ---------- location-scale model ----------
def het_fit(y, X, VX, start=None):
    """Normal location-scale model: y = X beta + eps, eps ~ N(0, exp(VX gamma))."""
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    VX = np.asarray(VX, float)
    k = X.shape[1]
    if start is None:
        ols = sm.OLS(y, X).fit()
        start = np.r_[ols.params, np.log(np.mean(ols.resid ** 2)), np.zeros(VX.shape[1] - 1)]

    def nll(p):
        b, g = p[:k], p[k:]
        mu = X @ b
        logv = VX @ g
        v = np.exp(logv)
        r = y - mu
        return 0.5 * np.sum(logv + r * r / v)

    def grad(p):
        b, g = p[:k], p[k:]
        mu = X @ b
        logv = VX @ g
        v = np.exp(logv)
        r = y - mu
        gb = -X.T @ (r / v)
        gg = 0.5 * (1.0 - r * r / v) @ VX
        return np.r_[gb, gg]

    res = opt.minimize(nll, start, jac=grad, method="BFGS", options={"maxiter": 5000, "gtol": 1e-7})
    # Numerically evaluate Hessian at solution.
    p = res.x
    n = len(p)
    H = np.zeros((n, n))
    eps = 1e-5
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = eps; ej[j] = eps
            H[i, j] = (nll(p + ei + ej) - nll(p + ei - ej) - nll(p - ei + ej) + nll(p - ei - ej)) / (4 * eps * eps)
    try:
        cov = np.linalg.inv(H)
        se = np.sqrt(np.diag(cov))
        pval = 2 * norm.sf(np.abs(p / se))
    except np.linalg.LinAlgError:
        se = np.full(n, np.nan); pval = np.full(n, np.nan)
    names = [None] * n
    return res, se, pval, names, H


def fit_mean_var(df, ycol, exposure, n_boot=0):
    df = df.dropna(subset=[ycol, "I_z", exposure]).copy()
    df["Ix"] = df["I_z"] * df[exposure]
    X = sm.add_constant(df[["I_z", exposure, "Ix"]], has_constant="add")
    y = df[ycol].astype(float)
    ols = sm.OLS(y, X).fit(cov_type="HC3")
    ols_plain = sm.OLS(y, X).fit()
    VX = sm.add_constant(df[[exposure]], has_constant="add")
    res, se, pval, _, _ = het_fit(y, X, VX)
    k = X.shape[1]
    gamma1 = float(res.x[k + 1])
    gamma1_se = float(se[k + 1])
    gamma1_p = float(pval[k + 1])
    # Residual diagnostics use the OLS (mean) residuals.
    resid = ols_plain.resid
    bp = het_breuschpagan(resid, sm.add_constant(df[[exposure]]))
    q = pd.qcut(df[exposure], 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
    groups = [resid[q == lab].values for lab in q.cat.categories]
    lev = levene(*groups, center="median")
    raw = df[ycol]  # standardized outcome; for raw IQR use the raw outcome outside
    out = {
        "n": int(len(df)),
        "ols_intercept": float(ols.params["const"]),
        "ols_intent": float(ols.params["I_z"]),
        "ols_intent_se_hc3": float(ols.bse["I_z"]),
        "ols_intent_p_hc3": float(ols.pvalues["I_z"]),
        "ols_exposure": float(ols.params[exposure]),
        "ols_exposure_se_hc3": float(ols.bse[exposure]),
        "ols_exposure_p_hc3": float(ols.pvalues[exposure]),
        "ols_interaction": float(ols.params["Ix"]),
        "ols_interaction_se_hc3": float(ols.bse["Ix"]),
        "ols_interaction_p_hc3": float(ols.pvalues["Ix"]),
        "ols_interaction_ci_lo": float(ols.params["Ix"] - 1.96 * ols.bse["Ix"]),
        "ols_interaction_ci_hi": float(ols.params["Ix"] + 1.96 * ols.bse["Ix"]),
        "ols_interaction_p_nonrobust": float(ols_plain.pvalues["Ix"]),
        "ols_r2": float(ols_plain.rsquared),
        "gamma1": gamma1,
        "gamma1_se": gamma1_se,
        "gamma1_p": gamma1_p,
        "gamma0": float(res.x[k]),
        "converged": bool(res.success),
        "grad_norm": float(np.linalg.norm(res.jac)),
        "bp_stat": float(bp[0]),
        "bp_p": float(bp[1]),
        "bp_robust_koenker": True,
        "levene_stat": float(lev.statistic),
        "levene_p": float(lev.pvalue),
        "levene_center": "median",
        "log_sq_gamma1": float(sm.OLS(np.log(np.clip(resid ** 2, 1e-12, None)), sm.add_constant(df[[exposure]], has_constant="add")).fit(cov_type="HC3").params[exposure]),
        "log_sq_gamma1_p": float(sm.OLS(np.log(np.clip(resid ** 2, 1e-12, None)), sm.add_constant(df[[exposure]], has_constant="add")).fit(cov_type="HC3").pvalues[exposure]),
        "ols_resid_sd_by_quartile": {str(k): float(resid[q == k].std(ddof=1)) for k in q.cat.categories},
        "q_cut": df[exposure].quantile([0.25, 0.5, 0.75]).to_dict(),
    }
    if n_boot:
        rng = np.random.default_rng(SEED + len(exposure))
        vals = []
        ok = 0
        for _ in range(n_boot):
            idx = rng.integers(0, len(df), len(df))
            Xb = X.values[idx]; yb = y.values[idx]; VXb = VX.values[idx]
            rb, _, _, _, _ = het_fit(yb, Xb, VXb)
            # BFGS can report precision loss at a near-zero gradient; accept tiny-gradient solutions.
            if np.linalg.norm(rb.jac) < 1e-3:
                vals.append(float(rb.x[k + 1])); ok += 1
        if vals:
            out["gamma1_boot_lo"] = float(np.quantile(vals, 0.025))
            out["gamma1_boot_hi"] = float(np.quantile(vals, 0.975))
            out["gamma1_boot_n_ok"] = ok
    return out, df



def het_fit_weighted(y, X, VX, weights):
    """Weighted normal location-scale fit; weights normalized to mean 1."""
    y = np.asarray(y, float); X = np.asarray(X, float); VX = np.asarray(VX, float)
    w = np.asarray(weights, float); w = w / np.mean(w)
    k = X.shape[1]
    wls = sm.WLS(y, X, weights=w).fit()
    start = np.r_[wls.params, np.log(np.mean(w * wls.resid ** 2)), np.zeros(VX.shape[1] - 1)]
    def nll(p):
        b, g = p[:k], p[k:]
        mu = X @ b; logv = VX @ g; v = np.exp(logv); r = y - mu
        return 0.5 * np.sum(w * (logv + r * r / v))
    def grad(p):
        b, g = p[:k], p[k:]
        mu = X @ b; logv = VX @ g; v = np.exp(logv); r = y - mu
        return np.r_[-X.T @ (w * r / v), 0.5 * ((w * (1 - r * r / v)) @ VX)]
    res = opt.minimize(nll, start, jac=grad, method="BFGS", options={"maxiter": 5000, "gtol": 1e-7})
    p = res.x; n = len(p); H = np.zeros((n, n)); eps = 1e-5
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = eps; ej[j] = eps
            H[i, j] = (nll(p + ei + ej) - nll(p + ei - ej) - nll(p - ei + ej) + nll(p - ei - ej)) / (4 * eps * eps)
    try:
        se = np.sqrt(np.diag(np.linalg.inv(H))); pval = 2 * norm.sf(np.abs(p / se))
    except np.linalg.LinAlgError:
        se = np.full(n, np.nan); pval = np.full(n, np.nan)
    return res, se, pval


def fit_mean_var_weighted(df, ycol, exposure, weight_col="totalpopulation", n_boot=0):
    d = df.dropna(subset=[ycol, "I_z", exposure, weight_col]).copy()
    d["Ix"] = d["I_z"] * d[exposure]
    X = sm.add_constant(d[["I_z", exposure, "Ix"]], has_constant="add")
    y = d[ycol].astype(float); w = d[weight_col].astype(float).values
    ols = sm.WLS(y, X, weights=w / np.mean(w)).fit(cov_type="HC3")
    VX = sm.add_constant(d[[exposure]], has_constant="add")
    res, se, pval = het_fit_weighted(y, X.values, VX.values, w)
    k = X.shape[1]
    out = {"n": int(len(d)), "ols_intent": float(ols.params["I_z"]), "ols_exposure": float(ols.params[exposure]),
           "ols_interaction": float(ols.params["Ix"]), "ols_interaction_p_hc3": float(ols.pvalues["Ix"]),
           "gamma1": float(res.x[k + 1]), "gamma1_se": float(se[k + 1]), "gamma1_p": float(pval[k + 1]),
           "converged": bool(res.success)}
    if n_boot:
        rng = np.random.default_rng(SEED + 999)
        vals = []
        for _ in range(n_boot):
            idx = rng.integers(0, len(d), len(d))
            rb, _, _ = het_fit_weighted(y.values[idx], X.values[idx], VX.values[idx], w[idx])
            if np.linalg.norm(rb.jac) < 1e-3:
                vals.append(float(rb.x[k + 1]));
        out["gamma1_boot_lo"] = float(np.quantile(vals, 0.025))
        out["gamma1_boot_hi"] = float(np.quantile(vals, 0.975))
        out["gamma1_boot_n_ok"] = len(vals)
    return out


def v1_panel_tci(panel, year):
    """Reproduce the v1 SQL: each component standardized over its nonmissing
    within-year values, then summed (NULL if any component is missing)."""
    x = panel[panel.year == year].copy()
    x["commute"] = x["mean_commute_time"]
    x["pov_rate"] = x["total_below_poverty"] / x["total_pop_poverty_status"]
    x["unins_rate"] = x["pop_uninsured"] / x["total_pop_insurance"]
    for c in ["commute", "pov_rate", "unins_rate"]:
        vals = x[c].dropna()
        x["z_" + c] = (x[c] - vals.mean()) / vals.std(ddof=0)
    x["tci_v1"] = x[["z_commute", "z_pov_rate", "z_unins_rate"]].sum(axis=1, min_count=3)
    x["tci_v1_z"] = zscore(x["tci_v1"])
    return x


def raw_iqr_by_quartile(df, raw_col, exposure):
    q = pd.qcut(df[exposure], 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
    vals = df.loc[df[raw_col].notna()].groupby(q[df[raw_col].notna()], observed=True)[raw_col]
    iqr = vals.apply(lambda x: x.quantile(0.75) - x.quantile(0.25))
    sd = vals.apply(lambda x: x.std(ddof=1))
    return {str(k): float(v) for k, v in iqr.items()}, {str(k): float(v) for k, v in sd.items()}


def ols_beta3(df, ycol, exposure):
    d = df.dropna(subset=[ycol, "I_z", exposure]).copy()
    d["Ix"] = d["I_z"] * d[exposure]
    res = sm.OLS(d[ycol], sm.add_constant(d[["I_z", exposure, "Ix"]])).fit(cov_type="HC3")
    return float(res.params["Ix"]), float(res.pvalues["Ix"])


def fmt_p(p):
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "NA"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def markdown_table(df, columns=None):
    if columns:
        df = df[columns]
    return df.to_markdown(index=False, floatfmt=".4f")


def main():
    wide, places, ces, maps, panel = load()
    m, s20, s24, delta_df, pca_info, anchor = prepare(wide, places, ces, maps, panel)

    # ACS 2023 5-year demographic composition (age/sex, race/ethnicity, education).
    dem = pd.read_csv(DATA / "acs_demographics_2023.csv", dtype={"geoid_clean": str})
    dem["geoid_clean"] = dem["geoid_clean"].str.zfill(11)
    dem = dem.set_index("geoid_clean")
    m = m.join(dem[DEMOGRAPHICS])

    # Log and square-root adverse outcomes, plus a logit checkup outcome, for scale sensitivity.
    m["Y_logit_checkup"] = pd.Series(zscore(logit(m["checkup_crudeprev"] / 100)).values, index=m.index)
    for raw in ["lbw", "asthma", "cvd"]:
        m[f"Ylog_{raw}"] = pd.Series(zscore(-np.log(m[raw])).values, index=m.index)
        m[f"Ysqrt_{raw}"] = pd.Series(zscore(-np.sqrt(m[raw])).values, index=m.index)

    # Single-component and two-component exposures (level and change).
    s20i = s20.set_index("geoid_clean")
    s24i = s24.set_index("geoid_clean")
    for comp in COMPONENTS:
        lvl = s24i[f"za_{comp}"]
        chg = lvl - s20i[f"za_{comp}"]
        m[f"exp_{comp}_level"] = pd.Series(zscore(lvl).values, index=lvl.index)
        m[f"exp_{comp}_delta"] = pd.Series(zscore(chg).values, index=chg.index)
    povunins_lvl = s24i[["za_poverty_rate", "za_uninsured_rate"]].sum(axis=1)
    povunins_chg = povunins_lvl - s20i[["za_poverty_rate", "za_uninsured_rate"]].sum(axis=1)
    m["exp_povunins_level"] = pd.Series(zscore(povunins_lvl).values, index=povunins_lvl.index)
    m["exp_povunins_delta"] = pd.Series(zscore(povunins_chg).values, index=povunins_chg.index)

    # Data checks / boundary audit.
    years = sorted(wide.year.unique())
    sets = {y: set(wide[wide.year == y].geoid_clean) for y in years}
    stable = set.intersection(*sets.values())
    missing_commute = wide.loc[wide["commute_time"].isna(), ["year", "geoid_clean"]].copy()
    missing_commute["year"] = missing_commute["year"].astype(int)
    missing_commute["geoid_clean"] = missing_commute["geoid_clean"].astype(str).str.zfill(11)
    crosswalk = pd.read_csv(OUT / "boundary_crosswalk.csv", sep="|", header=None, dtype={"geoid_10": str, "geoid_20": str}, names=["geoid_10", "geoid_20", "arealand_part", "name_10", "name_20"])
    crosswalk["geoid_10"] = crosswalk["geoid_10"].str.zfill(11)
    crosswalk["geoid_20"] = crosswalk["geoid_20"].str.zfill(11)
    audit_lines = [
        "DATA AUDIT — Fresno structural-friction v2",
        f"City tracts in map_fresno_city_tracts: {len(maps)}",
        f"ACS 5-year rows per vintage: {', '.join(f'{y}={len(wide[wide.year==y])}' for y in years)}",
        f"Tracts present in every 2020–2024 ACS vintage: {len(stable)} / {len(maps)}",
        f"PLACES 2025 city-tract join: {len(places)} rows; missing any primary outcome: {int(places[['checkup_crudeprev','lpa_crudeprev']].isna().sum().sum())}",
        f"CalEnviroScreen 5.0 join: {int(m['asthma'].notna().sum())} asthma, {int(m['lbw'].notna().sum())} LBW (of {len(m)})",
        "Missing ACS commute time: " + "; ".join(f"{r.year}:{r.geoid_clean}" for r in missing_commute.itertuples(index=False)) + ". ACS 2020 and 2021 report 'N' (no estimate) for mean travel time in tract 06019000602 (workers 16+ = 162 and 161, respectively); 2022 and 2024 report 26.4 and 21.1 minutes. The extract treats 'N' as missing. This is not a boundary change.",
        "For 06019003401, ACS B17001 (poverty universe) and B27001 (health-insurance universe) totals are both 3,354 in 2020 and 4,437 in 2024; equality here is tract-specific, not a duplicate extraction. ACS age/sex total B01001 is 3,359 (2020) and 4,483 (2024).",
        "CalEnviroScreen 5.0 population characteristics use 2020–2024 ACS 5-year estimates; the downloaded data dictionary does not list indicator-specific data years for LBW, asthma, or CVD.",
        "Complete-case ΔTCI n: " + str(int(m['delta_tci_z'].notna().sum())) + "; anchored ΔTCI positive in " + str(int((m['delta_tci_anchor'] > 0).sum())) + " / " + str(int(m['delta_tci_anchor'].notna().sum())) + " tracts (" + f"{float((m['delta_tci_anchor'] > 0).sum() / m['delta_tci_anchor'].notna().sum() * 100):.1f}%)",
        "Boundary crosswalk rows for 06019003401:",
        markdown_table(crosswalk),
        "2019 ACS has 06019003400 only; 2020–2024 ACS vintages have 06019003401 and 06019003402 only.",
        "City tract map vintage counts: 2010 = 127 tracts; 2020 = 136 tracts. The 10-to-20 relationship crosswalk has 157 rows covering the 127 2010 tracts.",
        "2010 tract 06019003400 (Census Tract 34) had land area 1,917,437 m². Its 2020 successors split that area exactly: 06019003401 = 930,298 m² and 06019003402 = 987,139 m²; the two parts sum to 1,917,437 m².",
        "All ACS vintages used for the 2020–2024 panel use 2020 census-tract geography. The 2020-vs-2024 ΔTCI for 06019003401 is therefore not a 2010-to-2020 boundary-crossing artifact; comparisons extending to 2019 or earlier require the relationship file.",
        "The 2020 tract 06019003401 has 2020 land area 930,298 m² in the Census relationship file and 0.930291 km² in the city-tract geometry, matching the 06019003400→06019003401 areal part.",
    ]
    (OUT / "data_audit.txt").write_text("\n".join(audit_lines) + "\n", encoding="utf-8")

    # Correlation between PLACES modeled LPA and routine checkup; CI widths.
    ci_audit = []
    corr_pl = float(m["lpa_crudeprev"].corr(m["checkup_crudeprev"]))
    corr_intent = float(m["I_z"].corr(m["Y_checkup_crudeprev"]))
    ci_corr = float(m["checkup_ci_width"].corr(m["tci_z"]))
    qci = pd.qcut(m["tci_z"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    ci_by_q = m.groupby(qci, observed=True).agg(
        ci_width=("checkup_ci_width", "mean"), ci_low=("checkup_ci_low", "mean"),
        ci_high=("checkup_ci_high", "mean"), checkup_mean=("checkup_crudeprev", "mean"),
        checkup_sd=("checkup_crudeprev", "std"), checkup_iqr=("checkup_crudeprev", lambda x: x.quantile(.75)-x.quantile(.25)),
        lpa_mean=("lpa_crudeprev", "mean"), lpa_sd=("lpa_crudeprev", "std"),
        lpa_iqr=("lpa_crudeprev", lambda x: x.quantile(.75)-x.quantile(.25)),
    )
    data_checks = {
        "r_lpa_checkup": corr_pl, "r_inverse_lpa_checkup_z": corr_intent,
        "r_checkup_ci_width_tci": ci_corr,
        "r_checkup_ci_width_checkup": float(m["checkup_ci_width"].corr(m["checkup_crudeprev"])),
        "r_lpa_ci_width_tci": float(m["lpa_ci_width"].corr(m["tci_z"])),
        "r_lpa_ci_width_lpa": float(m["lpa_ci_width"].corr(m["lpa_crudeprev"])),
        "r_checkup_ci_width_lpa_ci_width": float(m["checkup_ci_width"].corr(m["lpa_ci_width"])),
        "r_lpa_tci": float(m["lpa_crudeprev"].corr(m["tci_z"])),
        "r_checkup_tci": float(m["checkup_crudeprev"].corr(m["tci_z"])),
        "ci_by_tci_quartile": ci_by_q.to_dict(orient="index"),
    }

    # ---------- v1 exact replication ----------
    v1_24 = v1_panel_tci(panel, 2024)
    v1_20 = v1_panel_tci(panel, 2020)
    v1 = v1_24.merge(places.reset_index(), left_on="geoid_clean", right_on="tractfips", how="left")
    v1["Y_checkup_crudeprev"] = zscore(v1["checkup_crudeprev"])
    v1["I_z"] = zscore(-v1["lpa_crudeprev"])
    v1["exposure"] = v1["tci_v1_z"]
    v1["Ix"] = v1["I_z"] * v1["exposure"]
    v1_ols = sm.OLS(v1["Y_checkup_crudeprev"], sm.add_constant(v1[["I_z", "exposure", "Ix"]])).fit()
    v1_ols_hc3 = sm.OLS(v1["Y_checkup_crudeprev"], sm.add_constant(v1[["I_z", "exposure", "Ix"]])).fit(cov_type="HC3")
    v1_q = pd.qcut(v1["tci_v1"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    v1_iqr = v1.groupby(v1_q, observed=True)["checkup_crudeprev"].apply(lambda x: x.quantile(.75)-x.quantile(.25))
    v1_het, _ = fit_mean_var(v1.drop(columns=["tci_v1_z"]).rename(columns={"exposure": "tci_v1_z"}), "Y_checkup_crudeprev", "tci_v1_z", n_boot=500)
    # Exact v1 delta.
    v1_delta = v1_24[["geoid_clean", "tci_v1"]].merge(v1_20[["geoid_clean", "tci_v1"]], on="geoid_clean", suffixes=("_24", "_20"))
    v1_delta["delta"] = v1_delta["tci_v1_24"] - v1_delta["tci_v1_20"]
    v1_delta["delta_z"] = zscore(v1_delta["delta"])
    out_tract = v1_delta[v1_delta.geoid_clean == "06019003401"].iloc[0]
    # Correct poverty-decline overlap on complete-case delta.
    p20 = panel[panel.year == 2020].set_index("geoid_clean")
    p24 = panel[panel.year == 2024].set_index("geoid_clean")
    pov = pd.DataFrame(index=p20.index)
    pov["rate_2020"] = p20["total_below_poverty"] / p20["total_pop_poverty_status"]
    pov["rate_2024"] = p24["total_below_poverty"] / p24["total_pop_poverty_status"]
    pov["count_2020"] = p20["total_below_poverty"]
    pov["count_2024"] = p24["total_below_poverty"]
    pov = pov.join(v1_delta.set_index("geoid_clean"))
    common = pov.dropna(subset=["delta"])
    rate_decline = common["rate_2024"] < common["rate_2020"]
    count_decline = common["count_2024"] < common["count_2020"]
    overlap_rate = int((rate_decline & (common["delta"] > 0)).sum())
    overlap_count = int((count_decline & (common["delta"] > 0)).sum())
    v1_claim = {
        "v1_exact_n": int(len(v1)), "v1_beta3": float(v1_ols.params["Ix"]),
        "v1_delta_n": int(v1_delta["delta"].notna().sum()),
        "v1_delta_positive_n": int((v1_delta["delta"] > 0).sum()),
        "v1_delta_positive_pct": float((v1_delta["delta"] > 0).sum() / v1_delta["delta"].notna().sum() * 100),
        "v1_beta3_p_nonrobust": float(v1_ols.pvalues["Ix"]),
        "v1_beta3_p_hc3": float(v1_ols_hc3.pvalues["Ix"]),
        "v1_beta3_se_hc3": float(v1_ols_hc3.bse["Ix"]),
        "v1_beta1_intent": float(v1_ols.params["I_z"]),
        "v1_beta2_tci": float(v1_ols.params["exposure"]),
        "v1_r2": float(v1_ols.rsquared),
        "v1_iqr_q1": float(v1_iqr.iloc[0]), "v1_iqr_q4": float(v1_iqr.iloc[-1]),
        "v1_iqr_compression_pct": float((v1_iqr.iloc[0]-v1_iqr.iloc[-1])/v1_iqr.iloc[0]*100),
        "v1_het_gamma1": v1_het["gamma1"], "v1_het_gamma1_p": v1_het["gamma1_p"],
        "v1_het_gamma1_boot": [v1_het.get("gamma1_boot_lo"), v1_het.get("gamma1_boot_hi")],
        "v1_outlier_raw_delta": float(out_tract["delta"]),
        "v1_outlier_delta_z": float(out_tract["delta_z"]),
        "v1_outlier_delta_units_reported_in_v1": 5.06,
        "poverty_rate_decline_n": int(rate_decline.sum()),
        "poverty_rate_decline_and_positive_dtci_n": overlap_rate,
        "poverty_rate_decline_and_positive_dtci_pct": float(overlap_rate/rate_decline.sum()*100),
        "poverty_count_decline_n": int(count_decline.sum()),
        "poverty_count_decline_and_positive_dtci_n": overlap_count,
        "poverty_count_decline_and_positive_dtci_pct": float(overlap_count/count_decline.sum()*100),
        "v1_reported_overlap_pct": 18.0,
    }

    # ---------- primary v2 models ----------
    main_rows = []
    for exp, label in [("tci_z", "TCI 2024 (equal-weight, 2020-anchored)"),
                       ("delta_tci_z", "ΔTCI 2020→2024 (equal-weight, 2020-anchored)")]:
        res, df = fit_mean_var(m, "Y_checkup_crudeprev", exp, n_boot=N_BOOT)
        iqr, sd = raw_iqr_by_quartile(df, "checkup_crudeprev", exp)
        res.update({"exposure_label": label, "iqr_by_quartile": iqr, "raw_sd_by_quartile": sd})
        q1, q4 = iqr.get("Q1"), iqr.get("Q4")
        res["raw_iqr_compression_pct"] = float((q1 - q4) / q1 * 100) if q1 and q4 else None
        main_rows.append(res)
    main_df = pd.DataFrame(main_rows)
    main_df.to_csv(OUT / "table_main_primary.csv", index=False)

    # ---------- demographic composition diagnostic ----------
    # Non-redundant ACS 2023 shares: sex (ref male), age (ref 65+), race
    # (ref White non-Hispanic), education (ref bachelor+). PLACES fixes county
    # poverty and county/state random effects within Fresno County, so tract
    # variation is largely poststratification over these shares.
    demog_predictor_rows = []
    for v in DEMOGRAPHICS:
        x = pd.to_numeric(dem[v], errors="coerce")
        demog_predictor_rows.append({
            "variable": v, "label": DEMOGRAPHIC_LABELS[v],
            "mean": float(x.mean()), "sd": float(x.std(ddof=1)),
            "min": float(x.min()), "max": float(x.max()),
        })
    demog_predictor_df = pd.DataFrame(demog_predictor_rows)
    demog_predictor_df.to_csv(OUT / "table_demographic_predictors.csv", index=False)

    demog_r2_rows = []
    demog_vars = [
        ("PLACES routine checkup", "Y_checkup_crudeprev"),
        ("PLACES routine checkup (logit)", "Y_logit_checkup"),
        ("PLACES dental visit", "Y_dental_crudeprev"),
        ("PLACES colorectal screening", "Y_colon_screen_crudeprev"),
        ("PLACES leisure-time physical inactivity (LPA)", "lpa_crudeprev"),
        ("TCI 2024 (standardized)", "tci_z"),
        ("CalEnviroScreen low birth weight", "lbw"),
        ("CalEnviroScreen asthma ED rate", "asthma"),
        ("CalEnviroScreen CVD ED rate", "cvd"),
        ("ACS mean commute time", "commute_time"),
        ("ACS poverty rate", "poverty_rate"),
        ("ACS uninsured rate", "uninsured_rate"),
        ("Poverty + uninsurance composite (standardized)", "exp_povunins_level"),
    ]
    for lab, ycol in demog_vars:
        dfd = m.dropna(subset=[ycol] + DEMOGRAPHICS).copy()
        fitd = sm.OLS(dfd[ycol], sm.add_constant(dfd[DEMOGRAPHICS], has_constant="add")).fit()
        Xd = sm.add_constant(dfd[DEMOGRAPHICS], has_constant="add").values
        demog_r2_rows.append({
            "variable": lab, "n": int(fitd.nobs), "p": len(DEMOGRAPHICS),
            "df_resid": int(fitd.df_resid),
            "demographic_r2": float(fitd.rsquared),
            "demographic_adj_r2": float(fitd.rsquared_adj),
            "demographic_cv_r2": cv_r2_ols(dfd[ycol].values, Xd),
        })
    demog_r2_df = pd.DataFrame(demog_r2_rows)
    demog_r2_df.to_csv(OUT / "table_demographic_r2.csv", index=False)

    demog_adj_rows = []
    demog_outcomes = [
        ("PLACES routine checkup", "Y_checkup_crudeprev"),
        ("PLACES routine checkup (logit-scale sensitivity)", "Y_logit_checkup"),
        ("PLACES dental visit", "Y_dental_crudeprev"),
        ("PLACES colorectal screening", "Y_colon_screen_crudeprev"),
        ("CalEnviroScreen low birth weight", "Y_lbw"),
        ("CalEnviroScreen asthma ED rate", "Y_asthma"),
        ("CalEnviroScreen CVD ED rate", "Y_cvd"),
        ("CalEnviroScreen CVD ED rate (log-scale)", "Ylog_cvd"),
    ]
    for out_lab, ycol in demog_outcomes:
        for exp, label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
            d = m.dropna(subset=[ycol, "I_z", exp] + DEMOGRAPHICS).copy()
            d["Ix"] = d["I_z"] * d[exp]
            X = sm.add_constant(d[["I_z", exp, "Ix"] + DEMOGRAPHICS], has_constant="add")
            fit_plain = sm.OLS(d[ycol], X).fit()
            fit_hc3 = sm.OLS(d[ycol], X).fit(cov_type="HC3")
            resid = fit_plain.resid
            infl = fit_plain.get_influence()
            st = resid / np.sqrt(1 - infl.hat_matrix_diag)
            qd = pd.qcut(d[exp], 4, labels=["Q1", "Q2", "Q3", "Q4"])
            groups_raw = [resid[qd == lab].values for lab in qd.cat.categories]
            groups_st = [st[qd == lab].values for lab in qd.cat.categories]
            lev_raw = levene(*groups_raw, center="median")
            lev_st = levene(*groups_st, center="median")
            bp_raw = het_breuschpagan(resid, sm.add_constant(d[[exp]]))
            bp_st = het_breuschpagan(st, sm.add_constant(d[[exp]]))
            Xg = np.column_stack([d["I_z"].values, d[exp].values, d["Ix"].values, d[DEMOGRAPHICS].values])
            Xg = np.column_stack([np.ones(len(d)), Xg])
            VXg = sm.add_constant(d[[exp]], has_constant="add").values
            ls_res, ls_se, ls_p, _, ls_h = het_fit(d[ycol].values, Xg, VXg)
            gamma1_adj = float(ls_res.x[Xg.shape[1] + 1])
            gamma1_adj_p = float(ls_p[Xg.shape[1] + 1]) if np.isfinite(ls_p[Xg.shape[1] + 1]) else None
            gamma1_adj_se = float(ls_se[Xg.shape[1] + 1])
            demog_adj_rows.append({
                "outcome": out_lab, "exposure": label, "n": int(len(d)),
                "p_demographic": len(DEMOGRAPHICS),
                "df_resid_adjusted": int(fit_plain.df_resid),
                "ols_intent_adjusted": float(fit_hc3.params["I_z"]),
                "ols_intent_se_hc3": float(fit_hc3.bse["I_z"]),
                "ols_intent_adjusted_p_hc3": float(fit_hc3.pvalues["I_z"]),
                "ols_intent_ci_lo": float(fit_hc3.params["I_z"] - 1.96 * fit_hc3.bse["I_z"]),
                "ols_intent_ci_hi": float(fit_hc3.params["I_z"] + 1.96 * fit_hc3.bse["I_z"]),
                "ols_exposure_adjusted": float(fit_hc3.params[exp]),
                "ols_exposure_se_hc3": float(fit_hc3.bse[exp]),
                "ols_exposure_adjusted_p_hc3": float(fit_hc3.pvalues[exp]),
                "ols_exposure_ci_lo": float(fit_hc3.params[exp] - 1.96 * fit_hc3.bse[exp]),
                "ols_exposure_ci_hi": float(fit_hc3.params[exp] + 1.96 * fit_hc3.bse[exp]),
                "ols_interaction_adjusted": float(fit_hc3.params["Ix"]),
                "ols_interaction_se_hc3": float(fit_hc3.bse["Ix"]),
                "ols_interaction_adjusted_p_hc3": float(fit_hc3.pvalues["Ix"]),
                "ols_interaction_ci_lo": float(fit_hc3.params["Ix"] - 1.96 * fit_hc3.bse["Ix"]),
                "ols_interaction_ci_hi": float(fit_hc3.params["Ix"] + 1.96 * fit_hc3.bse["Ix"]),
                "ols_r2_adjusted": float(fit_plain.rsquared),
                "ols_adj_r2_adjusted": float(fit_plain.rsquared_adj),
                "ols_cv_r2_adjusted": cv_r2_ols(d[ycol].values, X.values),
                "resid_sd_q1": float(resid[qd == "Q1"].std(ddof=1)),
                "resid_sd_q2": float(resid[qd == "Q2"].std(ddof=1)),
                "resid_sd_q3": float(resid[qd == "Q3"].std(ddof=1)),
                "resid_sd_q4": float(resid[qd == "Q4"].std(ddof=1)),
                "leverage_adjusted_sd_q1": float(st[qd == "Q1"].std(ddof=1)),
                "leverage_adjusted_sd_q2": float(st[qd == "Q2"].std(ddof=1)),
                "leverage_adjusted_sd_q3": float(st[qd == "Q3"].std(ddof=1)),
                "leverage_adjusted_sd_q4": float(st[qd == "Q4"].std(ddof=1)),
                "bp_p_adjusted": float(bp_raw[1]), "levene_p_adjusted": float(lev_raw.pvalue),
                "bp_p_leverage_adjusted": float(bp_st[1]), "levene_p_leverage_adjusted": float(lev_st.pvalue),
                "vif_intent_adjusted": float(variance_inflation_factor(X.values, 1)),
                "vif_exposure_adjusted": float(variance_inflation_factor(X.values, 2)),
                "vif_interaction_adjusted": float(variance_inflation_factor(X.values, 3)),
                "gamma1_adjusted": gamma1_adj,
                "gamma1_adjusted_se": gamma1_adj_se,
                "gamma1_adjusted_p": gamma1_adj_p,
                "location_scale_converged": bool(ls_res.success),
                "location_scale_grad_norm": float(np.linalg.norm(ls_res.jac)),
            })
    demog_adj_df = pd.DataFrame(demog_adj_rows)
    demog_adj_df.to_csv(OUT / "table_demographic_adjusted.csv", index=False)

    # Residual correlation between checkup and TCI after demographic composition.
    fy = sm.OLS(m["Y_checkup_crudeprev"], sm.add_constant(m[DEMOGRAPHICS], has_constant="add")).fit()
    ft = sm.OLS(m["tci_z"], sm.add_constant(m[DEMOGRAPHICS], has_constant="add")).fit()
    r_checkup_tci_cond_demog = float(np.corrcoef(fy.resid, ft.resid)[0, 1])
    partial_df = 136 - (len(DEMOGRAPHICS) + 1)
    partial_t = r_checkup_tci_cond_demog * np.sqrt(partial_df / (1 - r_checkup_tci_cond_demog ** 2))
    partial_p = float(2 * tdist.sf(abs(partial_t), partial_df))
    # VIFs (with intercept) for the non-redundant demographic design.
    Xv = sm.add_constant(m[DEMOGRAPHICS], has_constant="add")
    vif = {v: float(variance_inflation_factor(Xv.values, i + 1)) for i, v in enumerate(DEMOGRAPHICS)}
    demog_info = {
        "demographic_predictors": list(DEMOGRAPHICS),
        "reference_categories": DEMOGRAPHIC_REFERENCES,
        "n_predictors": len(DEMOGRAPHICS),
        "demographic_df_resid": partial_df,
        "vif": vif,
        "vif_max": max(vif.values()),
        "demographic_r2": demog_r2_df.to_dict(orient="records"),
        "adjusted_models": demog_adj_df.to_dict(orient="records"),
        "partial_corr_checkup_tci_given_demographics": r_checkup_tci_cond_demog,
        "partial_corr_p": partial_p,
        "partial_corr_df": partial_df,
        "note": "PLACES county poverty and county/state random effects are constant within Fresno County; tract-level PLACES variation is mostly demographic poststratification composition. Demographic adjustment cannot separate MRP mechanics from genuine demographic/fundamental-cause stratification; it is a diagnostic, not a causal control.",
    }

    # ---------- TCI component decomposition ----------
    comp_rows = []
    for comp in COMPONENTS + ["povunins"]:
        for suffix, label in [("level", "level"), ("delta", "change")]:
            exp = f"exp_{comp}_{suffix}"
            res, df = fit_mean_var(m, "Y_checkup_crudeprev", exp, n_boot=N_BOOT_OUT)
            iqr, sd = raw_iqr_by_quartile(df, "checkup_crudeprev", exp)
            q1, q4 = iqr.get("Q1"), iqr.get("Q4")
            comp_rows.append({
                "component": "poverty + uninsured" if comp == "povunins" else comp,
                "exposure_type": label, "n": res["n"],
                "ols_intent": res["ols_intent"], "ols_intent_se_hc3": res["ols_intent_se_hc3"], "ols_intent_p_hc3": res["ols_intent_p_hc3"],
                "ols_exposure": res["ols_exposure"], "ols_exposure_se_hc3": res["ols_exposure_se_hc3"], "ols_exposure_p_hc3": res["ols_exposure_p_hc3"],
                "ols_interaction": res["ols_interaction"], "ols_interaction_p_hc3": res["ols_interaction_p_hc3"],
                "gamma1": res["gamma1"], "gamma1_p": res["gamma1_p"],
                "gamma1_boot_lo": res.get("gamma1_boot_lo"), "gamma1_boot_hi": res.get("gamma1_boot_hi"),
                "gamma1_boot_n_ok": res.get("gamma1_boot_n_ok"),
                "log_sq_gamma1": res.get("log_sq_gamma1"), "log_sq_gamma1_p": res.get("log_sq_gamma1_p"),
                "bp_p": res["bp_p"], "levene_p": res["levene_p"],
                "raw_iqr_q1": q1, "raw_iqr_q4": q4,
                "raw_iqr_compression_pct": float((q1 - q4) / q1 * 100) if q1 and q4 else None,
            })
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(OUT / "table_component_models.csv", index=False)

    comp_adj_rows = []
    for comp, exp in [("commute_time", "exp_commute_time_level"),
                      ("poverty_rate", "exp_poverty_rate_level"),
                      ("uninsured_rate", "exp_uninsured_rate_level"),
                      ("povunins", "exp_povunins_level")]:
        d = m.dropna(subset=["Y_checkup_crudeprev", "I_z", exp] + DEMOGRAPHICS).copy()
        d["Ix"] = d["I_z"] * d[exp]
        X = sm.add_constant(d[["I_z", exp, "Ix"] + DEMOGRAPHICS], has_constant="add")
        fit_plain = sm.OLS(d["Y_checkup_crudeprev"], X).fit()
        fit_hc3 = sm.OLS(d["Y_checkup_crudeprev"], X).fit(cov_type="HC3")
        resid = fit_plain.resid
        st = resid / np.sqrt(1 - fit_plain.get_influence().hat_matrix_diag)
        q = pd.qcut(d[exp], 4, labels=["Q1", "Q2", "Q3", "Q4"])
        bp = het_breuschpagan(st, sm.add_constant(d[[exp]]))
        lev = levene(*[st[q == x].values for x in q.cat.categories], center="median")
        comp_adj_rows.append({
            "component": "poverty + uninsured" if comp == "povunins" else comp,
            "n": int(len(d)),
            "ols_interaction_adjusted": float(fit_hc3.params["Ix"]),
            "ols_interaction_adjusted_p_hc3": float(fit_hc3.pvalues["Ix"]),
            "bp_p_leverage_adjusted": float(bp[1]), "levene_p_leverage_adjusted": float(lev.pvalue),
            "leverage_adjusted_sd_q1": float(st[q == "Q1"].std(ddof=1)),
            "leverage_adjusted_sd_q2": float(st[q == "Q2"].std(ddof=1)),
            "leverage_adjusted_sd_q3": float(st[q == "Q3"].std(ddof=1)),
            "leverage_adjusted_sd_q4": float(st[q == "Q4"].std(ddof=1)),
            "lpa_mean_q1": float(d.loc[q == "Q1", "lpa_crudeprev"].mean()),
            "lpa_mean_q4": float(d.loc[q == "Q4", "lpa_crudeprev"].mean()),
            "lpa_sd_q1": float(d.loc[q == "Q1", "lpa_crudeprev"].std(ddof=1)),
            "lpa_sd_q2": float(d.loc[q == "Q2", "lpa_crudeprev"].std(ddof=1)),
            "lpa_sd_q3": float(d.loc[q == "Q3", "lpa_crudeprev"].std(ddof=1)),
            "lpa_sd_q4": float(d.loc[q == "Q4", "lpa_crudeprev"].std(ddof=1)),
        })
    comp_adj_df = pd.DataFrame(comp_adj_rows)
    comp_adj_df.to_csv(OUT / "table_component_adjusted.csv", index=False)

    # Descriptive statistics for raw variables (unstandardized).
    desc_vars = [
        ("checkup_crudeprev", "PLACES routine checkup (%)"),
        ("lpa_crudeprev", "PLACES leisure-time physical inactivity (%)"),
        ("dental_crudeprev", "PLACES dental visit (%)"),
        ("colon_screen_crudeprev", "PLACES colorectal screening (%)"),
        ("lbw", "CalEnviroScreen low birth weight (%)"),
        ("asthma", "CalEnviroScreen asthma ED rate (per 10,000)"),
        ("cvd", "CalEnviroScreen CVD ED rate (per 10,000)"),
        ("commute_time", "ACS mean commute time (minutes)"),
        ("poverty_rate", "ACS poverty rate (%)"),
        ("uninsured_rate", "ACS uninsured rate (%)"),
        ("tci_anchor", "Anchored TCI 2024 (sum of 2020-anchored z scores)"),
        ("delta_tci_anchor", "ΔTCI 2020→2024 (anchored TCI difference)"),
        ("checkup_ci_width", "PLACES checkup 95% CI width (percentage points)"),
        ("totalpopulation", "PLACES 2020 Census tract population"),
    ]
    desc_rows = []
    for v, label in desc_vars:
        x = pd.to_numeric(m[v], errors="coerce").dropna()
        desc_rows.append({
            "variable": label, "n": int(len(x)), "mean": float(x.mean()), "sd": float(x.std(ddof=1)),
            "min": float(x.min()), "q25": float(x.quantile(.25)), "median": float(x.median()),
            "q75": float(x.quantile(.75)), "iqr": float(x.quantile(.75) - x.quantile(.25)),
        })
    desc_df = pd.DataFrame(desc_rows)
    desc_df.to_csv(OUT / "table_descriptives.csv", index=False)

    # PLACES MRP precision sensitivity (OLS mean models only; variance-function
    # variants adding CI widths were non-convergent/unstable due to collinearity
    # and are not interpreted).
    prec_rows = []
    for exp, exp_label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
        d = m.dropna(subset=["Y_checkup_crudeprev", "I_z", exp, "checkup_ci_width", "lpa_ci_width"]).copy()
        d["Ix"] = d["I_z"] * d[exp]
        specs = [
            ("Baseline (no CI widths)", ["I_z", exp, "Ix"], None),
            ("+ checkup CI width", ["I_z", exp, "Ix", "checkup_ci_width"], "checkup_ci_width"),
            ("+ checkup and LPA CI widths", ["I_z", exp, "Ix", "checkup_ci_width", "lpa_ci_width"], "checkup_ci_width"),
        ]
        for label, cols, cf in specs:
            fit = sm.OLS(d["Y_checkup_crudeprev"], sm.add_constant(d[cols], has_constant="add")).fit(cov_type="HC3")
            prec_rows.append({
                "exposure": exp_label, "model": label, "n": int(len(d)),
                "ols_interaction": float(fit.params["Ix"]),
                "ols_interaction_p_hc3": float(fit.pvalues["Ix"]),
                "ci_width_coef": float(fit.params[cf]) if cf else None,
                "ci_width_p_hc3": float(fit.pvalues[cf]) if cf else None,
            })
    prec_df = pd.DataFrame(prec_rows)
    prec_df.to_csv(OUT / "table_precision_sensitivity.csv", index=False)

    # ---------- spatial dependence diagnostics / spatial-error sensitivity ----------
    g = gpd.read_file(TRACT_SHP)
    g["GeoID"] = g["GeoID"].astype(str).str.zfill(11)
    g = g.set_index("GeoID")
    m2 = m.copy()
    m2.index = m2.index.astype(str).str.zfill(11)
    w = Queen.from_dataframe(g.reset_index(), ids="GeoID")
    w.transform = "r"
    aligned = m2.reindex(w.id_order)

    # Moran's I for primary outcome, intent proxy, exposure, and OLS residual.
    base = aligned.dropna(subset=["Y_checkup_crudeprev", "I_z", "tci_z"]).copy()
    base["Ix"] = base["I_z"] * base["tci_z"]
    base_fit = sm.OLS(base["Y_checkup_crudeprev"], sm.add_constant(base[["I_z", "tci_z", "Ix"]], has_constant="add")).fit()
    g2 = g.join(m2)
    g2["resid_main"] = base_fit.resid.reindex(g2.index)
    g2["resid_sq_main"] = base_fit.resid.reindex(g2.index) ** 2
    adj_base = aligned.dropna(subset=["Y_checkup_crudeprev", "I_z", "tci_z"] + DEMOGRAPHICS).copy()
    adj_base["Ix"] = adj_base["I_z"] * adj_base["tci_z"]
    adj_fit = sm.OLS(adj_base["Y_checkup_crudeprev"], sm.add_constant(adj_base[["I_z", "tci_z", "Ix"] + DEMOGRAPHICS], has_constant="add")).fit()
    g2["resid_adjusted"] = adj_fit.resid.reindex(g2.index)
    np.random.seed(SEED)
    moran_rows = []
    for var, label in [("checkup_crudeprev", "PLACES routine checkup"),
                       ("lpa_crudeprev", "PLACES leisure-time physical inactivity"),
                       ("tci_z", "TCI 2024"),
                       ("resid_main", "main OLS residual"),
                       ("resid_sq_main", "main OLS squared residual"),
                       ("resid_adjusted", "demographic-adjusted checkup OLS residual")]:
        mi = Moran(g2[var].values, w, permutations=999)
        moran_rows.append({"variable": label, "moran_I": float(mi.I), "permutation_p": float(mi.p_sim), "z_rand": float(mi.z_rand)})
    moran_df = pd.DataFrame(moran_rows)

    spatial_rows = []
    for exp, label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
        d = aligned.dropna(subset=["Y_checkup_crudeprev", "I_z", exp]).copy()
        d["Ix"] = d["I_z"] * d[exp]
        if len(d) == len(w.id_order):
            wm = w.sparse
        else:
            keep = [i for i, gid in enumerate(w.id_order) if gid in d.index]
            wm = w.sparse[keep][:, keep]
        X = np.column_stack([d["I_z"].values, d[exp].values, d["Ix"].values])
        se_fit = spreg.ML_Error(d["Y_checkup_crudeprev"].values, X, wm)
        spatial_rows.append({
            "exposure": label, "n": int(len(d)),
            "spatial_error_interaction": float(np.asarray(se_fit.betas[3]).item()),
            "spatial_error_interaction_se": float(se_fit.std_err[3]),
            "spatial_error_interaction_p": float(se_fit.z_stat[3][1]),
            "lambda": float(np.asarray(se_fit.betas[4]).item()),
            "lambda_se": float(se_fit.std_err[4]),
            "lambda_p": float(se_fit.z_stat[4][1]),
            "spatial_error_intent": float(np.asarray(se_fit.betas[1]).item()),
            "spatial_error_exposure": float(np.asarray(se_fit.betas[2]).item()),
        })
    # Spatial-error mean model after adding demographic shares.
    da = aligned.dropna(subset=["Y_checkup_crudeprev", "I_z", "tci_z"] + DEMOGRAPHICS).copy()
    da["Ix"] = da["I_z"] * da["tci_z"]
    Xa = np.column_stack([da["I_z"].values, da["tci_z"].values, da["Ix"].values, da[DEMOGRAPHICS].values])
    se_adj = spreg.ML_Error(da["Y_checkup_crudeprev"].values, Xa, w.sparse)
    spatial_rows.append({
        "exposure": "Checkup + demographics", "n": int(len(da)),
        "spatial_error_interaction": float(np.asarray(se_adj.betas[3]).item()),
        "spatial_error_interaction_se": float(se_adj.std_err[3]),
        "spatial_error_interaction_p": float(se_adj.z_stat[3][1]),
        "lambda": float(np.asarray(se_adj.betas[4 + len(DEMOGRAPHICS)]).item()),
        "lambda_se": float(se_adj.std_err[4 + len(DEMOGRAPHICS)]),
        "lambda_p": float(se_adj.z_stat[4 + len(DEMOGRAPHICS)][1]),
        "spatial_error_intent": float(np.asarray(se_adj.betas[1]).item()),
        "spatial_error_exposure": float(np.asarray(se_adj.betas[2]).item()),
    })
    spatial_df = pd.DataFrame(spatial_rows)
    spatial_df.to_csv(OUT / "table_spatial_error.csv", index=False)
    moran_df.to_csv(OUT / "table_spatial_moran.csv", index=False)

    # ---------- PCA sensitivity ----------
    pca_rows = []
    for exp, label in [("pca_a_z", "PCA (abs loadings), TCI 2024"),
                       ("pca_s_z", "PCA (signed PC1), TCI 2024"),
                       ("pca_a_delta_z", "PCA (abs loadings), ΔTCI"),
                       ("pca_s_delta_z", "PCA (signed PC1), ΔTCI")]:
        res, df = fit_mean_var(m, "Y_checkup_crudeprev", exp, n_boot=N_BOOT_OUT)
        res.update({"exposure_label": label})
        pca_rows.append(res)
    pca_df = pd.DataFrame(pca_rows)
    pca_df.to_csv(OUT / "table_pca_models.csv", index=False)
    pca_long = pd.DataFrame([{"component": k, "signed_pc1_loading": pca_info["pc1_signed_loadings"][k],
                              "abs_normalized_weight": pca_info["pc1_abs_normalized_weights"][k]} for k in COMPONENTS])
    pca_long.to_csv(OUT / "table_pca_loadings.csv", index=False)
    (OUT / "pca_summary.json").write_text(json.dumps(pca_info, indent=2), encoding="utf-8")

    # 2020-baseline-only PCA (avoids pooling non-independent 2020 and 2024 rows).
    za_cols = [f"za_{c}" for c in COMPONENTS]
    corr20 = np.corrcoef(s20i[za_cols].dropna().values.T)
    eigval20, eigvec20 = np.linalg.eigh(corr20)
    order20 = np.argsort(eigval20)[::-1]
    eigval20, eigvec20 = eigval20[order20], eigvec20[:, order20]
    signed20 = eigvec20[:, 0] * np.sign(eigvec20[:, 0].sum())
    abs20 = np.abs(eigvec20[:, 0]); abs20 = abs20 / abs20.sum()
    pca20_info = {
        "components": COMPONENTS,
        "pc1_explained_share": float(eigval20[0] / eigval20.sum()),
        "pc2_explained_share": float(eigval20[1] / eigval20.sum()),
        "pc3_explained_share": float(eigval20[2] / eigval20.sum()),
        "signed_loadings": dict(zip(COMPONENTS, [float(x) for x in signed20])),
        "abs_normalized_weights": dict(zip(COMPONENTS, [float(x) for x in abs20])),
        "correlation_matrix": {COMPONENTS[i]: {COMPONENTS[j]: float(corr20[i, j]) for j in range(len(COMPONENTS))} for i in range(len(COMPONENTS))},
    }
    for nm, weights in [("pca20_s", signed20), ("pca20_a", abs20)]:
        score20 = pd.Series(s20i[za_cols].values @ weights, index=s20i.index)
        score24 = pd.Series(s24i[za_cols].values @ weights, index=s24i.index)
        m[f"{nm}_level"] = zscore(score24)
        m[f"{nm}_delta"] = zscore(score24 - score20)
    pca20_rows = []
    mapping20 = [("pca20_s_level", "2020 PCA signed, TCI 2024"),
                 ("pca20_a_level", "2020 PCA abs, TCI 2024"),
                 ("pca20_s_delta", "2020 PCA signed, ΔTCI"),
                 ("pca20_a_delta", "2020 PCA abs, ΔTCI")]
    for exp, label in mapping20:
        res, df = fit_mean_var(m, "Y_checkup_crudeprev", exp, n_boot=N_BOOT_OUT)
        res.update({"exposure_label": label})
        pca20_rows.append(res)
    pca20_df = pd.DataFrame(pca20_rows)
    pca20_df.to_csv(OUT / "table_pca_2020_models.csv", index=False)
    pca20_long = pd.DataFrame([{"component": k, "signed_pc1_loading": pca20_info["signed_loadings"][k],
                                "abs_normalized_weight": pca20_info["abs_normalized_weights"][k]} for k in COMPONENTS])
    pca20_long.to_csv(OUT / "table_pca_2020_loadings.csv", index=False)
    (OUT / "pca_2020_summary.json").write_text(json.dumps(pca20_info, indent=2), encoding="utf-8")

    # ---------- outcome table (PLACES + non-PLACES) ----------
    out_rows = []
    for raw, meta in OUTCOMES.items():
        for exp, exp_label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
            df = m.dropna(subset=[f"Y_{raw}", "I_z", exp]).copy()
            if len(df) < 50:
                continue
            res, _ = fit_mean_var(df, f"Y_{raw}", exp, n_boot=N_BOOT_OUT)
            iqr, sd = raw_iqr_by_quartile(df, raw, exp)
            q1, q4 = iqr.get("Q1"), iqr.get("Q4")
            row = {
                "outcome": meta["label"], "family": meta["family"], "exposure": exp_label,
                "n": res["n"], "ols_intent": res["ols_intent"], "ols_exposure": res["ols_exposure"],
                "ols_interaction": res["ols_interaction"],
                "ols_interaction_se_hc3": res["ols_interaction_se_hc3"],
                "ols_interaction_p_hc3": res["ols_interaction_p_hc3"],
                "gamma1": res["gamma1"], "gamma1_se": res["gamma1_se"], "gamma1_p": res["gamma1_p"],
                "gamma1_boot_lo": res.get("gamma1_boot_lo"), "gamma1_boot_hi": res.get("gamma1_boot_hi"),
                "gamma1_boot_n_ok": res.get("gamma1_boot_n_ok"),
                "log_sq_gamma1": res.get("log_sq_gamma1"), "log_sq_gamma1_p": res.get("log_sq_gamma1_p"),
                "bp_stat": res["bp_stat"], "bp_p": res["bp_p"],
                "levene_stat": res["levene_stat"], "levene_p": res["levene_p"],
                "raw_iqr_q1": iqr.get("Q1"), "raw_iqr_q4": iqr.get("Q4"),
                "raw_iqr_compression_pct": float((q1 - q4)/q1*100) if q1 and q4 else None,
            }
            out_rows.append(row)
    out_df = pd.DataFrame(out_rows)
    out_df.to_csv(OUT / "table_outcomes.csv", index=False)

    # Log/square-root scale sensitivity for adverse non-PLACES indicators.
    scale_rows = []
    for raw in ["lbw", "asthma", "cvd"]:
        for scale, ycol in [("log", f"Ylog_{raw}"), ("sqrt", f"Ysqrt_{raw}")]:
            for exp, exp_label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
                d = m.dropna(subset=[ycol, "I_z", exp]).copy()
                res, _ = fit_mean_var(d, ycol, exp, n_boot=N_BOOT_OUT)
                scale_rows.append({
                    "outcome": raw, "scale": scale, "exposure": exp_label, "n": res["n"],
                    "ols_interaction": res["ols_interaction"],
                    "ols_interaction_p_hc3": res["ols_interaction_p_hc3"],
                    "gamma1": res["gamma1"], "gamma1_p": res["gamma1_p"],
                    "gamma1_boot_lo": res.get("gamma1_boot_lo"), "gamma1_boot_hi": res.get("gamma1_boot_hi"),
                    "gamma1_boot_n_ok": res.get("gamma1_boot_n_ok"),
                    "bp_p": res["bp_p"], "levene_p": res["levene_p"],
                })
    scale_df = pd.DataFrame(scale_rows)
    scale_df.to_csv(OUT / "table_outcomes_scaled.csv", index=False)

    # CVD high-rate outlier sensitivity.
    cvd_raw = m["cvd"]
    high_threshold = float(cvd_raw.quantile(.95))
    high_ids = set(m.index[cvd_raw > high_threshold])
    subset_high = m.drop(index=list(high_ids | {"06019003401"}), errors="ignore")
    subset_out = m.drop(index="06019003401", errors="ignore")
    cvd_drop_rows = []
    for label, d in [("Drop top 5% CVD + 06019003401", subset_high),
                     ("Drop 06019003401 only", subset_out)]:
        for exp, exp_label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
            res, _ = fit_mean_var(d, "Y_cvd", exp, n_boot=N_BOOT_OUT)
            cvd_drop_rows.append({
                "subset": label, "exposure": exp_label, "n": res["n"],
                "ols_interaction": res["ols_interaction"],
                "ols_interaction_p_hc3": res["ols_interaction_p_hc3"],
                "gamma1": res["gamma1"], "gamma1_p": res["gamma1_p"],
                "gamma1_boot_lo": res.get("gamma1_boot_lo"), "gamma1_boot_hi": res.get("gamma1_boot_hi"),
                "gamma1_boot_n_ok": res.get("gamma1_boot_n_ok"),
                "bp_p": res["bp_p"], "levene_p": res["levene_p"],
            })
    cvd_drop_df = pd.DataFrame(cvd_drop_rows)
    cvd_drop_df.to_csv(OUT / "table_cvd_drop.csv", index=False)

    # Logit-scale checkup sensitivity (addresses bounded-link mean-variance scaling).
    logit_rows = []
    for exp, exp_label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
        res, _ = fit_mean_var(m, "Y_logit_checkup", exp, n_boot=N_BOOT_OUT)
        logit_rows.append({
            "exposure": exp_label, "n": res["n"],
            "ols_interaction": res["ols_interaction"], "ols_interaction_p_hc3": res["ols_interaction_p_hc3"],
            "gamma1": res["gamma1"], "gamma1_p": res["gamma1_p"],
            "gamma1_boot_lo": res.get("gamma1_boot_lo"), "gamma1_boot_hi": res.get("gamma1_boot_hi"),
            "gamma1_boot_n_ok": res.get("gamma1_boot_n_ok"),
            "bp_p": res["bp_p"], "levene_p": res["levene_p"],
        })
    logit_df = pd.DataFrame(logit_rows)
    logit_df.to_csv(OUT / "table_logit_checkup.csv", index=False)

    # ---------- outlier / measurement-error ----------
    out_wide = wide[(wide.year.isin([2020, 2024])) & (wide.geoid_clean == "06019003401")].set_index("year")
    moe_rows = []
    for comp in COMPONENTS:
        e20 = float(out_wide.loc[2020, comp]); m20 = float(out_wide.loc[2020, comp + "_moe"])
        e24 = float(out_wide.loc[2024, comp]); m24 = float(out_wide.loc[2024, comp + "_moe"])
        change = e24 - e20
        diff90 = float(np.sqrt(m20**2 + m24**2))
        moe_rows.append({
            "component": comp, "estimate_2020": e20, "moe_2020_90": m20,
            "estimate_2024": e24, "moe_2024_90": m24, "change": change,
            "change_90ci_halfwidth": diff90, "change_90ci_low": change-diff90, "change_90ci_high": change+diff90,
        })
    moe_df = pd.DataFrame(moe_rows)
    moe_df.to_csv(OUT / "table_outlier_moe.csv", index=False)

    # Contextual ACS counts/rates for the outlier tract (2020 vs 2024).
    p_out = panel[(panel.geoid_clean == "06019003401") & (panel.year.isin([2020, 2024]))].set_index("year")
    out_context = pd.DataFrame({
        "year": [2020, 2024],
        "total_pop_poverty_status": [p_out.loc[2020, "total_pop_poverty_status"], p_out.loc[2024, "total_pop_poverty_status"]],
        "total_below_poverty": [p_out.loc[2020, "total_below_poverty"], p_out.loc[2024, "total_below_poverty"]],
        "poverty_rate": [p_out.loc[2020, "total_below_poverty"] / p_out.loc[2020, "total_pop_poverty_status"], p_out.loc[2024, "total_below_poverty"] / p_out.loc[2024, "total_pop_poverty_status"]],
        "no_vehicle_households": [p_out.loc[2020, "no_vehicle"], p_out.loc[2024, "no_vehicle"]],
        "uninsured_count": [p_out.loc[2020, "pop_uninsured"], p_out.loc[2024, "pop_uninsured"]],
        "total_pop_insurance": [p_out.loc[2020, "total_pop_insurance"], p_out.loc[2024, "total_pop_insurance"]],
    })
    out_context["uninsured_rate"] = out_context["uninsured_count"] / out_context["total_pop_insurance"]
    out_context["poverty_count_change_pct"] = (out_context.loc[1, "total_below_poverty"] / out_context.loc[0, "total_below_poverty"] - 1) * 100
    out_context["no_vehicle_change_pct"] = (out_context.loc[1, "no_vehicle_households"] / out_context.loc[0, "no_vehicle_households"] - 1) * 100
    out_context["poverty_rate_change_pp"] = out_context.loc[1, "poverty_rate"] - out_context.loc[0, "poverty_rate"]
    out_context["year"] = out_context["year"].astype(int)
    out_context.to_csv(OUT / "table_outlier_context.csv", index=False)

    # Monte Carlo measurement-error propagation.
    comp20 = wide[wide.year == 2020].set_index("geoid_clean")
    comp24 = wide[wide.year == 2024].set_index("geoid_clean")
    common_ids = comp20.dropna(subset=COMPONENTS).index.intersection(comp24.index)
    common_ids = sorted(common_ids)
    rng = np.random.default_rng(SEED)
    def draw_components(df, ids):
        out = {}
        for comp in COMPONENTS:
            est = df.loc[ids, comp].astype(float).values
            moe = df.loc[ids, comp + "_moe"].astype(float).values
            se = np.where(np.isfinite(moe), moe / 1.645, 0.0)
            v = rng.normal(est, se)
            if comp == "commute_time":
                v = np.maximum(v, 0.0)
            else:
                v = np.clip(v, 0, 100)
            out[comp] = v
        return out
    def anchored_tci_from_draw(d20, d24):
        mu = {c: np.mean(d20[c]) for c in COMPONENTS}
        sd = {c: np.std(d20[c], ddof=0) for c in COMPONENTS}
        z20 = {c: (d20[c] - mu[c]) / sd[c] for c in COMPONENTS}
        z24 = {c: (d24[c] - mu[c]) / sd[c] for c in COMPONENTS}
        t20 = sum(z20[c] for c in COMPONENTS)
        t24 = sum(z24[c] for c in COMPONENTS)
        return t20, t24
    sim_delta_z = []
    sim_delta_raw = []
    sim_tci_z = []
    sim_topq = []
    sim_theta_level = []
    sim_theta_delta = []
    sim_gamma_level = []
    sim_gamma_delta = []
    # Use common_case ids for both years in MC.
    for _ in range(N_MC):
        d20 = draw_components(comp20, common_ids)
        d24 = draw_components(comp24, common_ids)
        t20, t24 = anchored_tci_from_draw(d20, d24)
        delta = t24 - t20
        dz = zscore(pd.Series(delta)).values
        tz = zscore(pd.Series(t24)).values
        idx_out = common_ids.index("06019003401")
        sim_delta_raw.append(float(delta[idx_out]))
        sim_delta_z.append(float(dz[idx_out]))
        sim_tci_z.append(float(tz[idx_out]))
        sim_topq.append(bool(dz[idx_out] > np.quantile(dz, 0.75)))
        if _ < N_MC_OLS:
            # outcome fixed; exposures standardized across these 135 tracts
            d = pd.DataFrame({"Y": m["Y_checkup_crudeprev"].loc[common_ids].values,
                              "I": m["I_z"].loc[common_ids].values,
                              "I_z": m["I_z"].loc[common_ids].values,
                              "tci": tz, "delta": dz})
            d["It"] = d["I"] * d["tci"]; d["Id"] = d["I"] * d["delta"]
            rt = sm.OLS(d["Y"], sm.add_constant(d[["I", "tci", "It"]])).fit(cov_type="HC3")
            rd = sm.OLS(d["Y"], sm.add_constant(d[["I", "delta", "Id"]])).fit(cov_type="HC3")
            sim_theta_level.append(float(rt.params["It"]))
            sim_theta_delta.append(float(rd.params["Id"]))
            gt, _ = fit_mean_var(d, "Y", "tci", n_boot=0)
            gd, _ = fit_mean_var(d, "Y", "delta", n_boot=0)
            sim_gamma_level.append(float(gt["gamma1"]))
            sim_gamma_delta.append(float(gd["gamma1"]))
    obs_anchor = m.loc["06019003401"]
    mc_summary = {
        "n_sim": N_MC, "n_ols_draws": N_MC_OLS, "n_gamma_draws": N_MC_OLS, "n_common_tracts": len(common_ids),
        "observed_anchored_delta_raw": float(obs_anchor["delta_tci_anchor"]),
        "observed_anchored_delta_z": float(obs_anchor["delta_tci_z"]),
        "observed_anchored_tci_raw": float(obs_anchor["tci_anchor"]),
        "observed_anchored_tci_z": float(obs_anchor["tci_z"]),
        "observed_v1_raw_delta": float(v1_claim["v1_outlier_raw_delta"]),
        "delta_z_median": float(np.median(sim_delta_z)),
        "delta_z_95ci": [float(np.quantile(sim_delta_z, 0.025)), float(np.quantile(sim_delta_z, 0.975))],
        "delta_raw_median": float(np.median(sim_delta_raw)),
        "delta_raw_95ci": [float(np.quantile(sim_delta_raw, 0.025)), float(np.quantile(sim_delta_raw, 0.975))],
        "proportion_delta_z_gt_2": float(np.mean(np.array(sim_delta_z) > 2)),
        "proportion_delta_z_gt_3": float(np.mean(np.array(sim_delta_z) > 3)),
        "proportion_top_quartile": float(np.mean(sim_topq)),
        "mc_ols_interaction_level_median": float(np.median(sim_theta_level)),
        "mc_ols_interaction_level_95ci": [float(np.quantile(sim_theta_level, 0.025)), float(np.quantile(sim_theta_level, 0.975))],
        "mc_ols_interaction_delta_median": float(np.median(sim_theta_delta)),
        "mc_ols_interaction_delta_95ci": [float(np.quantile(sim_theta_delta, 0.025)), float(np.quantile(sim_theta_delta, 0.975))],
        "n_ols_gamma_draws": N_MC_OLS,
        "mc_gamma_level_median": float(np.median(sim_gamma_level)),
        "mc_gamma_level_95ci": [float(np.quantile(sim_gamma_level, 0.025)), float(np.quantile(sim_gamma_level, 0.975))],
        "mc_gamma_delta_median": float(np.median(sim_gamma_delta)),
        "mc_gamma_delta_95ci": [float(np.quantile(sim_gamma_delta, 0.025)), float(np.quantile(sim_gamma_delta, 0.975))],
    }
    (OUT / "moe_mc_summary.json").write_text(json.dumps(mc_summary, indent=2), encoding="utf-8")

    # Drop-outlier sensitivity.
    no_out = m.drop(index="06019003401", errors="ignore")
    drop_rows = []
    for exp, label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
        res, df = fit_mean_var(no_out, "Y_checkup_crudeprev", exp, n_boot=0)
        iqr, sd = raw_iqr_by_quartile(df, "checkup_crudeprev", exp)
        q1, q4 = iqr.get("Q1"), iqr.get("Q4")
        drop_rows.append({"exposure": label, "n": res["n"], "ols_interaction": res["ols_interaction"],
                          "ols_interaction_p_hc3": res["ols_interaction_p_hc3"],
                          "gamma1": res["gamma1"], "gamma1_p": res["gamma1_p"],
                          "raw_iqr_q1": q1, "raw_iqr_q4": q4,
                          "raw_iqr_compression_pct": float((q1-q4)/q1*100) if q1 and q4 else None})
    drop_df = pd.DataFrame(drop_rows)
    drop_df.to_csv(OUT / "table_drop_outlier.csv", index=False)

    # Population-weighted sensitivity (PLACES 2020 Census tract population).
    w_rows = []
    for exp, label in [("tci_z", "TCI 2024"), ("delta_tci_z", "ΔTCI")]:
        r = fit_mean_var_weighted(m, "Y_checkup_crudeprev", exp, n_boot=N_BOOT)
        r["exposure"] = label
        w_rows.append(r)
    w_df = pd.DataFrame(w_rows)
    w_df.to_csv(OUT / "table_population_weighted.csv", index=False)

    # ---------- archetypes ----------
    # Baseline primary model (anchored TCI, checkup), predicted in percentage points.
    base_df = m.dropna(subset=["Y_checkup_crudeprev", "I_z", "tci_z"]).copy()
    base_df["Ix"] = base_df["I_z"] * base_df["tci_z"]
    base_fit = sm.OLS(base_df["Y_checkup_crudeprev"], sm.add_constant(base_df[["I_z", "tci_z", "Ix"]], has_constant="add")).fit()
    sd_check = float(m["checkup_crudeprev"].std(ddof=1)); mean_check = float(m["checkup_crudeprev"].mean())
    base_df["pred_pp"] = base_fit.predict(sm.add_constant(base_df[["I_z", "tci_z", "Ix"]], has_constant="add")) * sd_check + mean_check
    base_df["resid_pp"] = base_df["checkup_crudeprev"] - base_df["pred_pp"]
    q_tci = pd.qcut(base_df["tci_z"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    base_df["tci_quartile"] = q_tci
    iqr_by_q = base_df.groupby("tci_quartile", observed=True)["checkup_crudeprev"].apply(lambda x: x.quantile(.75)-x.quantile(.25)).to_dict()
    archetype_ids = ["06019004301", "06019000400", "06019003401", "06019002903"]
    roles = [
        "a. Low friction / wide dispersion",
        "b. High friction / compressed outcomes",
        "c. Falling poverty + rising ΔTCI",
        "d. High friction + candidate positive deviant",
    ]
    arch_rows = []
    for gid, role in zip(archetype_ids, roles):
        r = base_df.loc[gid]
        arch_rows.append({
            "role": role, "geoid": gid, "name": r["namelsad"],
            "tci_z_2024": float(r["tci_z"]), "tci_quartile": str(r["tci_quartile"]),
            "delta_tci_z": float(r["delta_tci_z"]) if pd.notna(r["delta_tci_z"]) else None,
            "poverty_2020": np.nan,
            "checkup": float(r["checkup_crudeprev"]),
            "checkup_ci_low": float(r["checkup_ci_low"]), "checkup_ci_high": float(r["checkup_ci_high"]),
            "pred_pp": float(r["pred_pp"]), "resid_pp": float(r["resid_pp"]),
            "predicted_inside_places_ci": bool(r["checkup_ci_low"] <= r["pred_pp"] <= r["checkup_ci_high"]),
            "uninsured_2024": float(r["uninsured_rate"]), "commute_2024": float(r["commute_time"]),
            "edu_lt_hs_pct": float(r["edu"]), "lpa_2024": float(r["lpa_crudeprev"]),
            "stratum_iqr": float(iqr_by_q[str(r["tci_quartile"])]),
        })
    arch = pd.DataFrame(arch_rows)
    # Add poverty 2020/2024 and change using wide anchored values.
    for i in range(len(arch)):
        gid = arch.loc[i, "geoid"]
        p20 = float(wide[(wide.year == 2020) & (wide.geoid_clean == gid)]["poverty_rate"].iloc[0])
        p24 = float(wide[(wide.year == 2024) & (wide.geoid_clean == gid)]["poverty_rate"].iloc[0])
        arch.loc[i, "poverty_2020"] = p20
        arch.loc[i, "poverty_2024"] = p24
        arch.loc[i, "poverty_change_pp"] = p24 - p20
        c20 = float(panel[(panel.year == 2020) & (panel.geoid_clean == gid)]["total_below_poverty"].iloc[0])
        c24 = float(panel[(panel.year == 2024) & (panel.geoid_clean == gid)]["total_below_poverty"].iloc[0])
        arch.loc[i, "poverty_count_2020"] = c20
        arch.loc[i, "poverty_count_2024"] = c24
        arch.loc[i, "poverty_count_change_pct"] = (c24 / c20 - 1) * 100
    arch.to_csv(OUT / "table_archetypes.csv", index=False)

    # ---------- CDPH county-level non-modeled prenatal series ----------
    cdph = pd.read_csv(DATA / "cdph_prenatal_county_fresno.csv")
    cdph_county = cdph[(cdph["Location Type"] == "County") & (cdph["Location"] == "Fresno")].copy()
    # Overall county rates repeat across breakout rows; keep one row per period.
    cdph_rate = cdph_county.drop_duplicates(subset=["Period of Measure"]).copy()
    cdph_rate = cdph_rate[["Indicator Rate Value", "Rate Lower Confidence Interval", "Rate Upper Confidence Interval", "Period of Measure", "Data Source"]].reset_index(drop=True)
    cdph_rate.to_csv(OUT / "cdph_county_prenatal_series.csv", index=False)
    cdph_edu = cdph[(cdph["Location"] == "Fresno") & (cdph["Breakout Category"] == "Education Level") & (cdph["Period of Measure"] == "2020-2022")].copy()
    cdph_edu = cdph_edu[["Breakout Subcategory", "Breakout Rate Value", "Breakout Rate Lower Confidence Interval", "Breakout Rate Upper Confidence Interval"]]
    cdph_edu.to_csv(OUT / "cdph_county_prenatal_education.csv", index=False)

    # ---------- JSON bundle ----------
    all_json = {
        "v1_claims_and_corrections": v1_claim,
        "data_checks": data_checks,
        "data_audit": audit_lines,
        "primary_models": main_df.to_dict(orient="records"),
        "component_models": comp_df.to_dict(orient="records"),
        "component_adjusted_models": comp_adj_df.to_dict(orient="records"),
        "demographic_predictors": demog_predictor_df.to_dict(orient="records"),
        "demographic_diagnostics": demog_info,
        "precision_sensitivity": prec_df.to_dict(orient="records"),
        "descriptives": desc_df.to_dict(orient="records"),
        "spatial_diagnostics": {"weights": {"type": "queen contiguity, row-standardized", "n_tracts": int(w.n), "mean_neighbors": float(w.mean_neighbors), "min_neighbors": int(w.min_neighbors), "max_neighbors": int(w.max_neighbors), "islands": list(w.islands)},
                                "moran": moran_df.to_dict(orient="records")},
        "spatial_error_models": spatial_df.to_dict(orient="records"),
        "pca": {"summary": pca_info, "models": pca_df.to_dict(orient="records"), "summary_2020_baseline": pca20_info, "models_2020_baseline": pca20_df.to_dict(orient="records")},
        "outcomes": out_df.to_dict(orient="records"),
        "outcomes_scaled": scale_df.to_dict(orient="records"),
        "cvd_outlier_drop": cvd_drop_df.to_dict(orient="records"),
        "logit_checkup": logit_df.to_dict(orient="records"),
        "outlier_moe": moe_df.to_dict(orient="records"),
        "outlier_context": out_context.to_dict(orient="records"),
        "moe_monte_carlo": mc_summary,
        "drop_outlier": drop_df.to_dict(orient="records"),
        "population_weighted": w_df.to_dict(orient="records"),
        "archetypes": arch.to_dict(orient="records"),
        "cdph_county_prenatal_series": cdph_rate.to_dict(orient="records"),
        "cdph_county_prenatal_education": cdph_edu.to_dict(orient="records"),
    }
    (OUT / "regression_outputs.json").write_text(json.dumps(all_json, indent=2, default=str), encoding="utf-8")

    # ---------- human-readable regression_outputs.md ----------
    lines = []
    lines.append("# Regression Outputs — Structural Friction v2 (Fresno pilot)\n")
    lines.append("All models use tract-level aggregates, not individual data. Outcome Y is standardized within each outcome, oriented so higher Y is better for every outcome (LBW, asthma, and CVD raw adverse indicators are sign-reversed before standardization); intent proxy I is standardized inverse PLACES leisure-time physical inactivity; exposure E is standardized TCI or ΔTCI. HC3 = heteroskedasticity-robust SE. Location-scale model: ε_i ~ N(0, exp(γ0 + γ1 E_i)). γ1<0 means conditional variance falls with exposure (compression); γ1>0 means it rises. BP is the Koenker (studentized) version; Levene is the Brown–Forsythe version centered at the median. BP tests residual variance against E only; Levene uses OLS residual quartiles of E. Adjusted residual tests use leverage-adjusted residuals e_i / sqrt(1 - h_ii), not residuals divided by the residual SD s; their SDs remain in outcome-standardized units. IQR is raw outcome dispersion across exposure quartiles. Bootstrap intervals are percentile case-bootstrap intervals (B = 2,000 for all models). Estimates are retained when the BFGS gradient norm is below 1e-3, even if the optimizer reports precision loss. P-values for γ1 use the normal Hessian approximation. No multiplicity correction is applied. ACS 5-year vintages overlap; for a difference ΔX, treating the two estimates as independent overstate Var(ΔX) because Cov(X_2024, X_2020) > 0. The pooled 2020+2024 PCA treats overlapping vintage rows as independent and therefore overstates precision; the 2020-baseline-only PCA avoids that.\n")
    lines.append("## Data audit\n")
    lines.extend(audit_lines)
    lines.append("\nCorrelations and CI diagnostics:\n")
    lines.append(markdown_table(pd.DataFrame([
        {"check": "LPA vs routine checkup (raw)", "value": corr_pl},
        {"check": "standardized intent proxy vs standardized checkup", "value": corr_intent},
        {"check": "LPA vs TCI 2024", "value": data_checks["r_lpa_tci"]},
        {"check": "checkup vs TCI 2024", "value": data_checks["r_checkup_tci"]},
        {"check": "PLACES checkup CI width vs TCI 2024", "value": ci_corr},
        {"check": "PLACES checkup CI width vs checkup", "value": data_checks["r_checkup_ci_width_checkup"]},
        {"check": "PLACES LPA CI width vs LPA", "value": data_checks["r_lpa_ci_width_lpa"]},
        {"check": "PLACES checkup CI width vs LPA CI width", "value": data_checks["r_checkup_ci_width_lpa_ci_width"]},
        {"check": "PLACES checkup CI width vs 2020 population", "value": float(m["checkup_ci_width"].corr(m["totalpopulation"]))},
    ], columns=["check", "value"])))
    lines.append("\nPLACES checkup 95% CI width and LPA dispersion by TCI quartile:\n")
    lines.append(markdown_table(ci_by_q.reset_index().rename(columns={"index": "TCI quartile"})))
    lines.append("\nLPA dispersion also changes with TCI: mean LPA rises from 25.28% (Q1) to 40.52% (Q4); SD falls from 7.68 to 6.39, while the IQR is nonmonotonic (7.78, 11.50, 9.37, 8.00). Thus the intent proxy itself is strongly associated with exposure (r = .687) and is not an independent fixed regressor.\n")
    lines.append("\n## v1 reproduction and corrections\n")
    lines.append(markdown_table(pd.DataFrame([v1_claim])))
    lines.append("\n## Primary v2 models (routine checkup)\n")
    cols = ["n", "converged", "ols_intent", "ols_intent_se_hc3", "ols_intent_p_hc3", "ols_exposure", "ols_exposure_se_hc3", "ols_exposure_p_hc3", "ols_interaction", "ols_interaction_se_hc3", "ols_interaction_p_hc3", "ols_interaction_ci_lo", "ols_interaction_ci_hi", "ols_interaction_p_nonrobust", "gamma1", "gamma1_se", "gamma1_p", "gamma1_boot_lo", "gamma1_boot_hi", "gamma1_boot_n_ok", "log_sq_gamma1", "log_sq_gamma1_p", "bp_stat", "bp_p", "levene_stat", "levene_p", "raw_iqr_compression_pct"]
    lines.append(markdown_table(main_df[["exposure_label"] + cols]))
    lines.append("\nRaw IQR and residual SD by exposure quartile:\n")
    for i, r in main_df.iterrows():
        lines.append(f"- {r['exposure_label']}: IQR={r['iqr_by_quartile']}; raw SD={r['raw_sd_by_quartile']}")
    lines.append("\n## Component decomposition (single components and poverty+uninsured)\n")
    comp_cols = ["component", "exposure_type", "n", "ols_intent", "ols_intent_se_hc3", "ols_intent_p_hc3", "ols_exposure", "ols_exposure_se_hc3", "ols_exposure_p_hc3", "ols_interaction", "ols_interaction_p_hc3", "gamma1", "gamma1_p", "gamma1_boot_lo", "gamma1_boot_hi", "gamma1_boot_n_ok", "log_sq_gamma1", "log_sq_gamma1_p", "bp_p", "levene_p", "raw_iqr_q1", "raw_iqr_q4", "raw_iqr_compression_pct"]
    lines.append(markdown_table(comp_df[comp_cols]))
    lines.append("\nUnder the primary MLE location-scale specification, commute time has no intent interaction but the largest negative variance slope (γ1 = -.684, p < .001; bootstrap [-1.149, -.416]) and strong BP/Levene evidence. Uninsurance level also has a negative MLE variance slope (γ1 = -.304, p = .026; bootstrap [-.706, -.070]), though BP and Levene do not reject. The auxiliary log-squared residual check reverses the component ranking: commute is not significant (log_sq_gamma1 = -.231, p = .313), whereas poverty (-.385, p = .016) and uninsurance (-.526, p = .050) are significant. Poverty produces a negative interaction but no robust primary variance slope; the poverty+uninsured composite produces the interaction but not a robust variance slope. Single-component results are therefore not interchangeable with the equal-weight TCI, and the ranking depends on the variance estimator.\n")
    lines.append("\nDemographic-adjusted component models (mean model plus ACS 2023 shares; leverage-adjusted residual variance tests):\n")
    lines.append(markdown_table(comp_adj_df))
    lines.append("\nAfter demographic adjustment, every component interaction and residual-variance test is null. Commute BP p = .171 and Levene p = .268; poverty BP .678/Levene .756; uninsurance .730/.903; poverty+uninsurance .674/.283. LPA SD in poverty+uninsurance quartiles does not narrow (Q1 4.24 to Q4 5.40), so the composite's 50.5% raw IQR drop is not explained by a narrower intent distribution.\n")
    lines.append("\n## Demographic composition (PLACES poststratification) diagnostic\n")
    lines.append("PLACES 2025 uses county-level poverty and county/state random effects, which are constant within Fresno County; tract-level PLACES variation comes primarily from poststratification over individual age, sex, race/ethnicity, and education. ACS 2023 5-year demographic shares (2019–2023) approximate that composition. The 12 non-redundant predictors use one reference category per additive share: sex male; age 65+; race White non-Hispanic; education bachelor+. VIF max = 7.55. In the adjusted PLACES mean models VIF(I) = 17.58 for TCI 2024 and 16.10 for ΔTCI; VIF(E) = 2.35 and 1.07; VIF(I×E) = 1.55 and 1.08. LPA's demographic R² of .937 implies VIF(I) >= 15.9 before E and the interaction are added.\n")
    lines.append(markdown_table(demog_predictor_df))
    lines.append("\nDemographic-only models and cross-validated R² (10-fold; LBW n = 135):\n")
    lines.append(markdown_table(demog_r2_df))
    lines.append("\nAdjusted models add the 12 demographic shares to the mean model (HC3 SEs; residual-variance tests use leverage-adjusted residuals; location-scale adjusted slopes are reported but not interpreted when the optimizer reports precision loss):\n")
    demog_cols = ["outcome", "exposure", "n", "p_demographic", "df_resid_adjusted", "ols_intent_adjusted", "ols_intent_se_hc3", "ols_intent_adjusted_p_hc3", "ols_exposure_adjusted", "ols_exposure_se_hc3", "ols_exposure_adjusted_p_hc3", "vif_intent_adjusted", "vif_exposure_adjusted", "vif_interaction_adjusted", "ols_interaction_adjusted", "ols_interaction_se_hc3", "ols_interaction_adjusted_p_hc3", "ols_r2_adjusted", "ols_adj_r2_adjusted", "ols_cv_r2_adjusted", "leverage_adjusted_sd_q1", "leverage_adjusted_sd_q2", "leverage_adjusted_sd_q3", "leverage_adjusted_sd_q4", "bp_p_leverage_adjusted", "levene_p_leverage_adjusted", "gamma1_adjusted", "gamma1_adjusted_p", "location_scale_converged"]
    lines.append(markdown_table(demog_adj_df[demog_cols]))
    lines.append(f"\nPartial correlation between checkup and TCI after demographic composition: {r_checkup_tci_cond_demog:.3f} (p = {partial_p:.3f}, df = {partial_df}). Demographic adjustment cannot separate pure MRP poststratification mechanics from genuine demographic/fundamental-cause stratification; it is a diagnostic, not a causal control.\n")
    lines.append("\n## Descriptive statistics (raw variables)\n")
    lines.append(markdown_table(desc_df))
    lines.append("\n## PLACES MRP precision diagnostics and sensitivity\n")
    lines.append("PLACES CI widths are themselves outputs of the MRP model. They correlate strongly with modeled prevalence and with TCI:\n")
    lines.append(markdown_table(pd.DataFrame([
        {"diagnostic": "checkup CI width vs checkup", "r": float(m["checkup_ci_width"].corr(m["checkup_crudeprev"]))},
        {"diagnostic": "checkup CI width vs TCI 2024", "r": float(m["checkup_ci_width"].corr(m["tci_z"]))},
        {"diagnostic": "LPA CI width vs LPA", "r": float(m["lpa_ci_width"].corr(m["lpa_crudeprev"]))},
        {"diagnostic": "LPA CI width vs TCI 2024", "r": float(m["lpa_ci_width"].corr(m["tci_z"]))},
        {"diagnostic": "checkup CI width vs LPA CI width", "r": float(m["checkup_ci_width"].corr(m["lpa_ci_width"]))},
        {"diagnostic": "checkup CI width vs 2020 Census tract population (PLACES)", "r": float(m["checkup_ci_width"].corr(m["totalpopulation"]))},
    ])))
    lines.append("\nSensitivity adding CI widths to the OLS mean model:\n")
    lines.append(markdown_table(prec_df))
    lines.append("\nInterpretation: CI width is not independent precision. Checkup prevalence is above 50% and LPA below 50%, so p(1-p) decreases with prevalence for checkup and increases for LPA; that mechanical link explains the opposite correlations of CI width with the two outcomes. The Q4 checkup CI width of 7.76 pp implies an SE of about 1.98 pp (width / 3.92), which exceeds the observed Q4 checkup SD of 1.67 pp. Adding the outcome CI width to the mean model is conditioning on a post-outcome MRP quantity, so the adjusted θ3 is a diagnostic stress test, not robustness or causal adjustment. Variance-function models adding both CI widths were non-convergent/unstable under collinearity and are not interpreted.\n")
    lines.append("\n## Spatial dependence diagnostics and spatial-error sensitivity\n")
    lines.append(f"Queen contiguity weights on 136 city tracts (row-standardized): {int(w.n)} tracts, one connected component, no islands, mean {w.mean_neighbors:.2f} neighbors (range {int(w.min_neighbors)}-{int(w.max_neighbors)}).\n")
    lines.append(markdown_table(moran_df))
    lines.append("\nSpatial-error (ML) models treat residual spatial dependence via a spatial error term; weights row-standardized. Values are standardized outcome and standardized exposures.\n")
    lines.append(markdown_table(spatial_df[["exposure", "n", "spatial_error_interaction", "spatial_error_interaction_se", "spatial_error_interaction_p", "lambda", "lambda_se", "lambda_p"]]))
    lines.append("\nThe OLS interaction remains negative and significant in the spatial-error model for TCI 2024; the ΔTCI interaction remains null. The main OLS residual Moran’s I = .160 (p = .003) and squared-residual Moran’s I = -.018 (p = .495) refer to the unadjusted TCI 2024 checkup model; the squared-residual Moran test was not run on the demographic-adjusted model. Adding the ACS 2023 demographics to the spatial-error model reduces the interaction to .012 (p = .704). The demographic-adjusted checkup residual still has Moran’s I = .102 (p = .019). Spatial dependence is nontrivial (λ≈0.40–0.45), so conventional HC3 p-values are not spatially adjusted; the spatial-error model is the more appropriate mean-model sensitivity. The variance model is not spatially adjusted, and the squared-residual Moran test does not detect spatial clustering of residual variance in the unadjusted model.\n")
    lines.append("\n## PCA sensitivity: pooled 2020+2024\n")
    lines.append("Pooling 2020 and 2024 rows treats overlapping ACS vintage estimates as independent observations, so these models overstate precision; the 2020-baseline-only models below avoid that.\n")
    lines.append(markdown_table(pca_long))
    lines.append(f"\nPC1 explained share = {pca_info['pc1_explained_share']:.3f}; PC2 = {pca_info['pc2_explained_share']:.3f}; PC3 = {pca_info['pc3_explained_share']:.3f}. Signed PC1 gives a negative commute loading; absolute-loading weights preserve component directions.\n")
    corrm = pca_info["correlation_matrix"]
    lines.append("Component correlation matrix (pooled): commute–poverty = %.3f, commute–uninsured = %.3f, poverty–uninsured = %.3f.\n" % (corrm["commute_time"]["poverty_rate"], corrm["commute_time"]["uninsured_rate"], corrm["poverty_rate"]["uninsured_rate"]))
    lines.append(markdown_table(pca_df[["exposure_label", "n", "ols_interaction", "ols_interaction_p_hc3", "gamma1", "gamma1_p", "gamma1_boot_lo", "gamma1_boot_hi", "gamma1_boot_n_ok", "log_sq_gamma1", "log_sq_gamma1_p", "bp_p", "levene_p"]]))
    lines.append("\n## PCA sensitivity: 2020 baseline only\n")
    lines.append(markdown_table(pca20_long))
    lines.append(f"\n2020 PC1 explained share = {pca20_info['pc1_explained_share']:.3f}; PC2 = {pca20_info['pc2_explained_share']:.3f}; PC3 = {pca20_info['pc3_explained_share']:.3f}.\n")
    corrm20 = pca20_info["correlation_matrix"]
    lines.append("Component correlation matrix (2020): commute–poverty = %.3f, commute–uninsured = %.3f, poverty–uninsured = %.3f.\n" % (corrm20["commute_time"]["poverty_rate"], corrm20["commute_time"]["uninsured_rate"], corrm20["poverty_rate"]["uninsured_rate"]))
    lines.append(markdown_table(pca20_df[["exposure_label", "n", "ols_interaction", "ols_interaction_p_hc3", "gamma1", "gamma1_p", "gamma1_boot_lo", "gamma1_boot_hi", "gamma1_boot_n_ok", "log_sq_gamma1", "log_sq_gamma1_p", "bp_p", "levene_p"]]))
    lines.append("\n## Outcomes (PLACES MRP and non-PLACES checks)\n")
    lines.append(markdown_table(out_df[["family", "outcome", "exposure", "n", "ols_intent", "ols_exposure", "ols_interaction", "ols_interaction_p_hc3", "gamma1", "gamma1_p", "gamma1_boot_lo", "gamma1_boot_hi", "gamma1_boot_n_ok", "log_sq_gamma1", "log_sq_gamma1_p", "bp_p", "levene_p", "raw_iqr_q1", "raw_iqr_q4", "raw_iqr_compression_pct"]]))
    lines.append("\nNote: dental and colorectal screening in PLACES 2025 are based on 2022 BRFSS; checkup and LPA are based on 2023 BRFSS. PLACES estimates are MRP-modeled. LBW is birth-record-derived; asthma and CVD ED rates are administrative ED measures distributed by CalEnviroScreen 5.0; some ED measures draw on Tracking California spatial data, so the ED indicators are not fully model-free. CalEnviroScreen 5.0 population characteristics use 2020–2024 ACS 5-year estimates, but the downloaded dictionary does not list indicator-specific health data years.\n")
    lines.append("\nLog and square-root scale sensitivity for adverse non-PLACES indicators (sign-reversed so higher Y is better):\n")
    lines.append(markdown_table(scale_df))
    lines.append("\nCVD high-rate and outlier sensitivity:\n")
    lines.append(markdown_table(cvd_drop_df))
    lines.append("\nLogit-scale routine-checkup sensitivity:\n")
    lines.append(markdown_table(logit_df))
    lines.append("\nAfter demographic adjustment, the logit-scale checkup residual-variance tests are null (BP p = .529, Levene p = .404 for TCI; adjusted interaction p = .967). CVD’s adjusted raw-scale interaction is null (+.078, p = .337), with leverage-adjusted BP .0045 and Levene .057; its leverage-adjusted residual SD jumps from .550-.595 in Q1-Q3 to .888 in Q4. The adjusted log-scale CVD model, which converged, gives interaction +.040 (p = .608), BP .294, Levene .524, and non-significant γ1 .155 (p = .205). The .210 log-scale BP quoted above is the unadjusted CVD value. The raw-scale CVD widening is not robust to log scale (γ1 .120, p = .274; BP .210, Levene .330) or to dropping the top 5% CVD tracts plus 06019003401 (n = 128; γ1 .206, p = .110; BP .235; Levene .987). The paired ΔTCI row for the same trim (n = 127) gives γ1 -.534 (p = .0017; bootstrap [-.937, -.033]; BP .077; Levene .008); that post-hoc exploratory slope is inconsistent with the untrimmed, null ΔTCI and with BP .077 and should not be read as coherent compression. Asthma is scale-dependent (log γ1 -.309, p = .008; interaction -.131, p = .008; BP .016; Levene .115; sqrt γ1 -.089, p = .447), and LBW is null on log/sqrt scales. CVD sqrt-scale γ1 is .263 (p = .020; BP .016; bootstrap [.036, .465]). The ΔTCI CVD Levene test is .029 while BP is .361 and γ1 is -.115 (p = .288), so it is not a coherent compression signal.\n")
    lines.append("\n## Outlier 06019003401 ACS MOEs and measurement-error propagation\n")
    lines.append(markdown_table(moe_df))
    lines.append("\nPoverty, vehicle, and insurance context for 06019003401:\n")
    lines.append(markdown_table(out_context))
    lines.append("\nThis tract is the 2020 tract formed from 2010 tract 06019003400 (0.930 km² areal part); 2020–2024 ACS vintages use 2020 boundaries, so the 2020→2024 ΔTCI is not a 2010-boundary switch artifact. The 2019 ACS vintage still uses the old tract 06019003400.\n")
    lines.append("\nMonte Carlo: 5,000 draws of ACS component estimates with SE=MOE/1.645, percent components clipped to [0, 100] and commute time clipped to >= 0. The interaction and variance models are refitted in the first 200 draws, leaving only about five observations in each tail of the 2.5%-97.5% interval; interval endpoints are coarse Monte Carlo summaries. The observed anchored ΔTCI for 06019003401 is +4.80 raw units (z = +3.17), while the v1 within-year raw value is +5.08. The MC median raw delta is 4.00 (z = 2.35), lower because adding zero-mean noise to already-noisy ACS point estimates inflates the simulated cross-tract SDs and mechanically shrinks z-scores; the same double-noising attenuates the interaction (unadjusted θ3 -.206 to MC median -.185) and variance slope (unadjusted γ1 -.577 to MC median -.499) rather than de-attenuating them toward a true parameter. Clipping also biases components near the boundary, especially the 2020 uninsured rate. The 30.1% figure is not a posterior probability that the true delta exceeds or falls below 3 SD. These intervals propagate ACS component MOEs only; they do not include regression sampling error, ACS MOE dependence across overlapping vintages, or model-specification uncertainty. For a difference, independent-error propagation is conservative because overlapping 5-year years induce positive covariance. The main interaction HC3 CI is in the primary-model table.\n")
    lines.append(markdown_table(pd.DataFrame([mc_summary])))
    lines.append("\n## Drop-outlier sensitivity\n")
    lines.append(markdown_table(drop_df))
    lines.append("\nDropping 06019003401 makes the TCI interaction less negative (|θ3| smaller) but makes γ1 more negative. The outlier contributes to the interaction but does not create the variance-compression signal. The ΔTCI interaction remains null.\n")
    lines.append("\n## Population-weighted sensitivity\n")
    lines.append("WLS weights are PLACES 2020 Census tract population, normalized to mean 1; the location-scale likelihood uses the same analytic weights.\n")
    lines.append(markdown_table(w_df[["exposure", "n", "converged", "ols_interaction", "ols_interaction_p_hc3", "gamma1", "gamma1_se", "gamma1_p", "gamma1_boot_lo", "gamma1_boot_hi", "gamma1_boot_n_ok"]]))
    lines.append("\nPopulation weighting strengthens the level-TCI interaction and leaves the ΔTCI interaction null; ΔTCI variance-bootstrap interval still crosses zero.\n")
    lines.append("\n## Four tract archetypes\n")
    lines.append(markdown_table(arch[["role", "geoid", "name", "tci_z_2024", "tci_quartile", "delta_tci_z", "poverty_2020", "poverty_2024", "poverty_change_pp", "poverty_count_change_pct", "checkup", "checkup_ci_low", "checkup_ci_high", "pred_pp", "resid_pp", "predicted_inside_places_ci", "uninsured_2024", "commute_2024", "edu_lt_hs_pct", "lpa_2024", "stratum_iqr"]]))
    lines.append("\nArchetype (a) stratum IQR = Q1 TCI IQR; (b)–(d) stratum IQR = Q4 TCI IQR. Tracts c and d overlap the high-friction stratum and show positive residuals, but the mean-model predictions for b, c, and d lie inside the PLACES observed-checkup 95% CIs. Residual-to-SE ratios (SE approximated as CI width / 3.92) are +2.94 for a, −.50 for b, +1.37 for c, and +1.05 for d. The residuals are therefore small relative to the observed-estimate uncertainty and are only candidate positive deviants, not case-selection evidence. The PLACES CI is not a prediction interval for the mean model.\n")
    lines.append("\n## CDPH county-level non-modeled prenatal care check\n")
    lines.append(markdown_table(cdph_rate.rename(columns={"Indicator Rate Value": "early prenatal care %", "Period of Measure": "period"})))
    lines.append("\nCDPH education gradient, 2020-2022 (county):\n")
    lines.append(markdown_table(cdph_edu))
    lines.append("\nThe CDPH series is county-level (not tract-level) and therefore cannot test tract variance compression; it is reported as a non-modeled administrative benchmark and a data-availability limitation.\n")
    (OUT / "regression_outputs.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("Wrote:", ", ".join(sorted(p.name for p in OUT.glob("*"))))
    print("main rows", len(main_df))
    print("primary checkup TCI gamma1", main_df.iloc[0]["gamma1"], "p", main_df.iloc[0]["gamma1_p"], "boot", main_df.iloc[0].get("gamma1_boot_lo"), main_df.iloc[0].get("gamma1_boot_hi"))
    print("primary checkup delta gamma1", main_df.iloc[1]["gamma1"], "p", main_df.iloc[1]["gamma1_p"], "boot", main_df.iloc[1].get("gamma1_boot_lo"), main_df.iloc[1].get("gamma1_boot_hi"))


if __name__ == "__main__":
    main()
