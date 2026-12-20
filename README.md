# The Structural Friction Model — Working Paper v3.0

This repository contains **Version 3.0** of:

**Mendoza, G. A. (2026).** *Structural Friction and the Appearance of Variance Compression: MRP Precision, Low Birth Weight, and a Central Valley Test.* Central California Health Foundation.

The paper is a theoretical and methods contribution for *SSM – Population Health* (alternate: *Health & Place*). It builds on the completed Version 2.0 revision and leads with the two findings that v2 treated as caveats: an MRP interval-width-to-dispersion diagnostic in PLACES small-area estimates, and low birth weight as a non-MRP *outcome* test of MRP-proxy attenuation versus variance compression (the intent proxy remains PLACES MRP; a residualized-intent sensitivity is an imprecise null whose CIs include baseline estimates). It does not claim that variance compression is proven, it does not claim to coin “structural friction,” and its empirical design remains ecological and illustrative rather than causal.

Version 2.0 is preserved separately: `v2_manuscript.md`, `analysis/01_analysis.py`, `analysis/02_figures.py`, `outputs/regression_outputs.*`, and the v2 `table_*.csv` files are not overwritten by the v3 analysis.

## What v3 adds

1. **MRP interval-width-to-dispersion diagnostic.** PLACES 95% interval widths are converted to an interval-derived implied SE (width / 3.92) and compared with observed cross-tract SD. In Fresno city Q4 the implied SE (1.98 pp) exceeds the observed SD (1.67 pp); interval width grows 12.9% from Q1 to Q4 while `sqrt[p(1−p)]` grows only 4.9%. After demographic adjustment the residual checkup SD (1.05 pp overall; 0.88–1.22 pp by quartile) is smaller than the implied SE. This ratio is a heuristic screen, not a formal resolution floor: shared county/state uncertainty cancels in cross-tract contrasts, empirical-Bayes shrinkage lowers observed dispersion, and the post-composition residual SD is being compared with a marginal interval scale. In the Central Valley no checkup quartile reaches SE > SD. Five county point flags appear (Colusa, Glenn, Merced, Sutter, Tehama), but they are exploratory and finite-sample sensitive: four have 21 or fewer tracts, all five chi-square SD intervals contain the implied SE, and Tehama's ratio is essentially parity (1.004). Merced (63 tracts) is only a descriptive candidate for follow-up and remains finite-sample sensitive. City Q4 is also finite-sample sensitive (chi-square 95% interval for SD 1.345–2.195 contains implied SE; one-sided p = .108).
2. **Central Valley expansion.** Twenty counties, 1,583 census tracts (1,582 in the PLACES–CalEnviroScreen–ACS–demographic intersection), with county-poverty and county fixed-effect models. Demographic composition plus county fixed effects explain 88.6% of checkup variance and 89.4% of LPA variance. The city checkup compression signal does not replicate: the adjusted interaction changes sign (+.047, p < .001 with demographics; +.028, p = .016 with county fixed effects), and residual variance is flat. In the unadjusted CV OLS model, residual variance narrows sharply (BP and Levene p < .001) while the interaction is null (θ3 = −.006, p = .770); a spatial-error mean sensitivity yields a negative interaction (−.049, p = .005; λ = .721), so the unadjusted mean sign is spatially dependent. The compression disappears after demographics. Filtered CV checkup residuals show residual dependence in the unadjusted and demographics-only spatial-error models, but not in the county-FE model; those coefficients are sensitivities with classical ML SEs.
3. **Non-MRP outcome test: low birth weight.** Only the LBW outcome is non-MRP; the intent proxy remains PLACES MRP, with VIF(I) = 18.03 in city LBW and 11.82 in CV county-FE. LBW retains a negative intent × exposure interaction in the MRP intent proxy after demographic adjustment in Fresno city (θ3 = −.269, p = .012) and in the Central Valley (−.062, p = .012 with demographics; −.083, p < .001 with demographics plus county fixed effects), while residual variance tests do not reject equality (city BP p = .377, Levene p = .275; CV county-FE BP p = .468, Levene p = .727). The city and CV county-FE mean models also survive spatial-error adjustment, with non-spatial filtered residuals. However, residualizing I on the 12 ACS demographic shares yields imprecise null interactions (city −.093, p = .789; CV −.034, p = .590), and demographic-by-exposure interactions are imprecise nulls (CV −.044, p = .503); their CIs include the baseline point estimates. This is MRP-proxy attenuation without variance compression, not a clean test of residual-intent attenuation. LBW is a perinatal birth-record measure, CalEnviroScreen suppresses estimates below 50 births per tract, exact indicator years are not documented in the extract, and birth-count binomial variance is not modeled.
4. **Physical-access sensitivity.** ACS commute time is supplemented by a Fresno Area Express (FAX) GTFS schedule for a weekday in December 2026: stop-level weekday departures, median headway friction, and a physical-access TCI. The schedule is a 2026 snapshot and exists only for Fresno city, so it is a construct-validity sensitivity, not a longitudinal exposure. All adjusted transit/headway/physical-access models are null.
5. **Campus outlier sensitivity.** Excluding tract 06019005408 (Fresno State; 83.0% ages 18–24) changes no substantive estimate. CV county-FE checkup remains +.028 (p = .016) with BP p = .315 and Levene p = .147; city checkup remains +.008 (p = .843).
6. **Spatial-error and finite-sample checks.** Central Valley and Fresno city Queen-weight spatial-error mean models are reported for LBW and checkup (Table A3), with classical ML SEs and residual Moran's I computed on the spatially whitened innovation (`e_filtered`). CV county-FE LBW attenuation persists; the adjusted checkup interaction remains positive, while the unadjusted checkup mean sign is spatially dependent. Filtered residuals show residual dependence in the unadjusted and demographics-only CV checkup spatial-error models, but not in the county-FE model; those coefficients are sensitivities rather than spatially robust inference. Alternative k-NN(6/10) ML_Error and Queen ML_Lag checks preserve the county-FE signs for LBW and checkup (numeric record); the Queen lag checkup residual retains weak directional dependence. A finite-sample audit (Table A4) shows the city Q4 and five county SE > SD flags are exploratory screens whose chi-square SD intervals contain the implied SE; Glenn's percentile bootstrap interval is biased downward at n = 8.

## Primary files

- **[v3_manuscript.md](v3_manuscript.md)** — full v3 manuscript: theory, measurement argument, Fresno city baseline, Central Valley test, physical access, campus sensitivity, discussion, limitations, references, figures, and Appendices A–D.
- **[outputs/v3_regression_outputs.md](outputs/v3_regression_outputs.md)** and **[outputs/v3_regression_outputs.json](outputs/v3_regression_outputs.json)** — full numeric record for v3, including [v3_table_spatial_error.csv](outputs/v3_table_spatial_error.csv), [v3_table_spatial_alternatives.csv](outputs/v3_table_spatial_alternatives.csv), [v3_table_lbw_proxy_sensitivity.csv](outputs/v3_table_lbw_proxy_sensitivity.csv), [v3_table_county_precision_uncertainty.csv](outputs/v3_table_county_precision_uncertainty.csv), [v3_table_city_q4_precision_uncertainty.csv](outputs/v3_table_city_q4_precision_uncertainty.csv), and [v3_table_unadjusted.csv](outputs/v3_table_unadjusted.csv).
- **[outputs/figures/](outputs/figures/)** — five v3 figures (`fig_v3_1_icam_concept.png` through `fig_v3_5_physical_access.png`), alongside the retained v2 figures.
- **[analysis/03_v3_analysis.py](analysis/03_v3_analysis.py)** — v3 city/CV analysis, interval-width diagnostics, spatial-error and finite-sample checks, campus and physical-access models.
- **[analysis/04_v3_figures.py](analysis/04_v3_figures.py)** — v3 figures.
- **[analysis/00_prepare_central_valley.py](analysis/00_prepare_central_valley.py)** and **[analysis/00_prepare_fresno_transit.py](analysis/00_prepare_fresno_transit.py)** — extraction/build scripts for the Central Valley and FAX GTFS extracts. They document provenance; the Census API key is read from a local path outside the repository and is never stored in derived files.
- **[analysis/01_analysis.py](analysis/01_analysis.py)** and **[analysis/02_figures.py](analysis/02_figures.py)** — retained v2 city pipeline.
- **[outputs/regression_outputs.md](outputs/regression_outputs.md)** and **[outputs/regression_outputs.json](outputs/regression_outputs.json)** — retained v2 city baseline and robustness outputs (component/PCA models, MOE propagation, outlier and logit-scale checks) referenced in Section 4.8 and Appendix C.
- **[v2_manuscript.md](v2_manuscript.md)** — completed Version 2.0, retained for provenance and comparison.
- **[CITATION.cff](CITATION.cff)** — citation metadata.
- **[LICENSE](LICENSE)** — CC BY 4.0.

## Data

Derived, credential-free extracts live in `data/`:

- `data/central_valley/` — ACS 2020–2024 wide and S2701 extracts, ACS 2023 demographics, PLACES 2025, CalEnviroScreen 5.0, and county poverty.
- `data/central_valley_tracts_2020.gpkg` — Central Valley 2020 census-tract boundaries.
- `data/fresno_gtfs/fax_gtfs.zip` — FAX GTFS feed used for the schedule sensitivity.
- `data/fresno_transit/fresno_city_transit.csv` — tract-level derived transit measures.
- `data/places2025_fresno.csv`, `data/ces5_fresno.csv`, `data/acs_panel_raw.csv`, `data/acs_wide_2020.csv`–`data/acs_wide_2024.csv`, `data/acs_demographics_2023.csv` — v2 city inputs.

Census S2701 sentinel values (`-666666666`, `-222222222` and similar) are recoded to missing before TCI construction. Seven Central Valley tracts had such sentinel codes in each 2020–2024 S2701 vintage and lacked commute, poverty, and uninsured values in both 2020 and 2024. Tract 06107004000 is present in CalEnviroScreen and ACS but absent from PLACES, so the analysis intersection is 1,582 tracts. The 2020 anchor frame uses that same 1,582-tract intersection; tract 06107004000 is excluded, leaving anchor n = 1,573 for commute and 1,575 for poverty/uninsured.

## Summary of findings

- **The strongest result is a measurement-architecture finding.** In Fresno city the Q4 checkup interval-implied scale is 1.19 times the observed SD, and demographic composition explains 90.2% of checkup variance. This is a heuristic interval-width diagnostic, not a formal resolution floor: shared county/state uncertainty cancels in contrasts, shrinkage lowers observed dispersion, and city Q4 is finite-sample sensitive (chi-square SD interval 1.345–2.195 contains the implied SE; p = .108). The signal cannot separate localized friction from poststratification architecture and marginal interval width.
- **The city pattern does not replicate in the Central Valley after composition.** The adjusted interaction sign reverses and residual dispersion is flat. CV demographic-only residual SDs are 1.43–1.48 pp; county-FE residual SDs are 1.05–1.22 pp, below implied SEs of 1.85–2.05 pp.
- **The LBW outcome shows MRP-proxy attenuation without compression, but not residual-intent attenuation.** Only the outcome is non-MRP; negative interactions persist after demographic, county, and spatial-error adjustment, but BP and Levene tests do not show narrowing. Residualizing the intent proxy on demographic shares yields imprecise null interactions whose CIs include baseline estimates. Proxy attenuation ≠ variance compression; it is not a clean test of residual intent.
- **Physical friction and the campus outlier do not rescue the checkup pattern.** The GTFS sensitivity is weak (transit measures correlate only modestly with ACS commute time) and adjusted models are null; excluding the campus tract leaves estimates unchanged.
- **The pilot cannot adjudicate between a structural ceiling and a sorting wedge** at the individual level, and it does not attempt to. It reports what tract-level data can support. Policy implications remain conditional; measurement implications are direct: single-county PLACES variance claims need interval-width-to-dispersion diagnostics and separation of poststratification composition from local friction.

## Reproducing the analysis

From the repository root, using the `spatialml` conda environment (or an equivalent environment with pandas, NumPy, SciPy, statsmodels, GeoPandas, libpysal, esda, spreg, and matplotlib):

```bash
python analysis/03_v3_analysis.py
python analysis/04_v3_figures.py
```

The analysis scripts read the derived extracts in `data/` and write results to `outputs/`; no API credentials are needed for this step. The two `00_prepare_*.py` scripts rebuild the Central Valley and FAX extracts from public sources; they require a locally configured Census API key and a local checkout of the public source files, neither of which is included in the repository. Original sources are CDC PLACES 2025, U.S. Census Bureau ACS five-year estimates (2020–2024 vintages), 2020 census-tract relationship files, OEHHA CalEnviroScreen 5.0, Fresno Area Express GTFS, and county poverty estimates. No individual-level data or credentials are included.

## How to cite

> Mendoza, G. A. (2026). *Structural Friction and the Appearance of Variance Compression: MRP Precision, Low Birth Weight, and a Central Valley Test* (Version 3.0). Central California Health Foundation. https://github.com/Central-California-Health-Foundation/The-Structural-Friction-Model

## License

Released under CC BY 4.0. Attribution is required when using the framework, specification, or results.
