# Regression Outputs — Structural Friction v2 (Fresno pilot)

All models use tract-level aggregates, not individual data. Outcome Y is standardized within each outcome, oriented so higher Y is better for every outcome (LBW, asthma, and CVD raw adverse indicators are sign-reversed before standardization); intent proxy I is standardized inverse PLACES leisure-time physical inactivity; exposure E is standardized TCI or ΔTCI. HC3 = heteroskedasticity-robust SE. Location-scale model: ε_i ~ N(0, exp(γ0 + γ1 E_i)). γ1<0 means conditional variance falls with exposure (compression); γ1>0 means it rises. BP is the Koenker (studentized) version; Levene is the Brown–Forsythe version centered at the median. BP tests residual variance against E only; Levene uses OLS residual quartiles of E. Adjusted residual tests use leverage-adjusted residuals e_i / sqrt(1 - h_ii), not residuals divided by the residual SD s; their SDs remain in outcome-standardized units. IQR is raw outcome dispersion across exposure quartiles. Bootstrap intervals are percentile case-bootstrap intervals (B = 2,000 for all models). Estimates are retained when the BFGS gradient norm is below 1e-3, even if the optimizer reports precision loss. P-values for γ1 use the normal Hessian approximation. No multiplicity correction is applied. ACS 5-year vintages overlap; for a difference ΔX, treating the two estimates as independent overstate Var(ΔX) because Cov(X_2024, X_2020) > 0. The pooled 2020+2024 PCA treats overlapping vintage rows as independent and therefore overstates precision; the 2020-baseline-only PCA avoids that.

## Data audit

DATA AUDIT — Fresno structural-friction v2
City tracts in map_fresno_city_tracts: 136
ACS 5-year rows per vintage: 2020=136, 2021=136, 2022=136, 2023=136, 2024=136
Tracts present in every 2020–2024 ACS vintage: 136 / 136
PLACES 2025 city-tract join: 136 rows; missing any primary outcome: 0
CalEnviroScreen 5.0 join: 136 asthma, 135 LBW (of 136)
Missing ACS commute time: 2020:06019000602; 2021:06019000602. ACS 2020 and 2021 report 'N' (no estimate) for mean travel time in tract 06019000602 (workers 16+ = 162 and 161, respectively); 2022 and 2024 report 26.4 and 21.1 minutes. The extract treats 'N' as missing. This is not a boundary change.
For 06019003401, ACS B17001 (poverty universe) and B27001 (health-insurance universe) totals are both 3,354 in 2020 and 4,437 in 2024; equality here is tract-specific, not a duplicate extraction. ACS age/sex total B01001 is 3,359 (2020) and 4,483 (2024).
CalEnviroScreen 5.0 population characteristics use 2020–2024 ACS 5-year estimates; the downloaded data dictionary does not list indicator-specific data years for LBW, asthma, or CVD.
Complete-case ΔTCI n: 135; anchored ΔTCI positive in 54 / 135 tracts (40.0%)
Boundary crosswalk rows for 06019003401:
|    geoid_10 |    geoid_20 |   arealand_part | name_10         | name_20            |
|------------:|------------:|----------------:|:----------------|:-------------------|
| 06019003400 | 06019003401 |          930298 | Census Tract 34 | Census Tract 34.01 |
| 06019003400 | 06019003402 |          987139 | Census Tract 34 | Census Tract 34.02 |
2019 ACS has 06019003400 only; 2020–2024 ACS vintages have 06019003401 and 06019003402 only.
City tract map vintage counts: 2010 = 127 tracts; 2020 = 136 tracts. The 10-to-20 relationship crosswalk has 157 rows covering the 127 2010 tracts.
2010 tract 06019003400 (Census Tract 34) had land area 1,917,437 m². Its 2020 successors split that area exactly: 06019003401 = 930,298 m² and 06019003402 = 987,139 m²; the two parts sum to 1,917,437 m².
All ACS vintages used for the 2020–2024 panel use 2020 census-tract geography. The 2020-vs-2024 ΔTCI for 06019003401 is therefore not a 2010-to-2020 boundary-crossing artifact; comparisons extending to 2019 or earlier require the relationship file.
The 2020 tract 06019003401 has 2020 land area 930,298 m² in the Census relationship file and 0.930291 km² in the city-tract geometry, matching the 06019003400→06019003401 areal part.

Correlations and CI diagnostics:

| check                                             |   value |
|:--------------------------------------------------|--------:|
| LPA vs routine checkup (raw)                      | -0.6672 |
| standardized intent proxy vs standardized checkup |  0.6672 |
| LPA vs TCI 2024                                   |  0.6872 |
| checkup vs TCI 2024                               | -0.5612 |
| PLACES checkup CI width vs TCI 2024               |  0.5496 |
| PLACES checkup CI width vs checkup                | -0.9739 |
| PLACES LPA CI width vs LPA                        |  0.9218 |
| PLACES checkup CI width vs LPA CI width           |  0.6930 |
| PLACES checkup CI width vs 2020 population        |  0.1233 |

PLACES checkup 95% CI width and LPA dispersion by TCI quartile:

| tci_z   |   ci_width |   ci_low |   ci_high |   checkup_mean |   checkup_sd |   checkup_iqr |   lpa_mean |   lpa_sd |   lpa_iqr |
|:--------|-----------:|---------:|----------:|---------------:|-------------:|--------------:|-----------:|---------:|----------:|
| Q1      |     6.8794 |  70.2265 |   77.1059 |        73.6353 |       3.4401 |        5.4750 |    25.2824 |   7.6752 |    7.7750 |
| Q2      |     7.3853 |  67.4176 |   74.8029 |        71.0794 |       2.3453 |        2.9500 |    28.3912 |   6.4819 |   11.5000 |
| Q3      |     7.5765 |  66.2735 |   73.8500 |        70.0324 |       2.5528 |        2.3750 |    34.4735 |   7.3373 |    9.3750 |
| Q4      |     7.7647 |  65.2176 |   72.9824 |        69.0647 |       1.6675 |        1.9750 |    40.5176 |   6.3932 |    8.0000 |

LPA dispersion also changes with TCI: mean LPA rises from 25.28% (Q1) to 40.52% (Q4); SD falls from 7.68 to 6.39, while the IQR is nonmonotonic (7.78, 11.50, 9.37, 8.00). Thus the intent proxy itself is strongly associated with exposure (r = .687) and is not an independent fixed regressor.


## v1 reproduction and corrections

|   v1_exact_n |   v1_beta3 |   v1_delta_n |   v1_delta_positive_n |   v1_delta_positive_pct |   v1_beta3_p_nonrobust |   v1_beta3_p_hc3 |   v1_beta3_se_hc3 |   v1_beta1_intent |   v1_beta2_tci |   v1_r2 |   v1_iqr_q1 |   v1_iqr_q4 |   v1_iqr_compression_pct |   v1_het_gamma1 |   v1_het_gamma1_p | v1_het_gamma1_boot                          |   v1_outlier_raw_delta |   v1_outlier_delta_z |   v1_outlier_delta_units_reported_in_v1 |   poverty_rate_decline_n |   poverty_rate_decline_and_positive_dtci_n |   poverty_rate_decline_and_positive_dtci_pct |   poverty_count_decline_n |   poverty_count_decline_and_positive_dtci_n |   poverty_count_decline_and_positive_dtci_pct |   v1_reported_overlap_pct |
|-------------:|-----------:|-------------:|----------------------:|------------------------:|-----------------------:|-----------------:|------------------:|------------------:|---------------:|--------:|------------:|------------:|-------------------------:|----------------:|------------------:|:--------------------------------------------|-----------------------:|---------------------:|----------------------------------------:|-------------------------:|-------------------------------------------:|---------------------------------------------:|--------------------------:|--------------------------------------------:|----------------------------------------------:|--------------------------:|
|          136 |    -0.2210 |          135 |                    68 |                 50.3704 |                 0.0007 |           0.0036 |            0.0760 |            0.4850 |        -0.2714 |  0.5124 |      5.0500 |      2.2250 |                  55.9406 |         -0.5252 |            0.0000 | [-0.9113664187316209, -0.27365968711898414] |                 5.0832 |               3.1706 |                                  5.0600 |                       89 |                                         39 |                                      43.8202 |                        83 |                                          35 |                                       42.1687 |                   18.0000 |

## Primary v2 models (routine checkup)

| exposure_label                               |   n | converged   |   ols_intent |   ols_intent_se_hc3 |   ols_intent_p_hc3 |   ols_exposure |   ols_exposure_se_hc3 |   ols_exposure_p_hc3 |   ols_interaction |   ols_interaction_se_hc3 |   ols_interaction_p_hc3 |   ols_interaction_ci_lo |   ols_interaction_ci_hi |   ols_interaction_p_nonrobust |   gamma1 |   gamma1_se |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   log_sq_gamma1 |   log_sq_gamma1_p |   bp_stat |   bp_p |   levene_stat |   levene_p |   raw_iqr_compression_pct |
|:---------------------------------------------|----:|:------------|-------------:|--------------------:|-------------------:|---------------:|----------------------:|---------------------:|------------------:|-------------------------:|------------------------:|------------------------:|------------------------:|------------------------------:|---------:|------------:|-----------:|-----------------:|-----------------:|-------------------:|----------------:|------------------:|----------:|-------:|--------------:|-----------:|--------------------------:|
| TCI 2024 (equal-weight, 2020-anchored)       | 136 | True        |       0.5117 |              0.1130 |             0.0000 |        -0.2437 |                0.1243 |               0.0498 |           -0.2064 |                   0.0769 |                  0.0072 |                 -0.3571 |                 -0.0558 |                        0.0016 |  -0.5771 |      0.1214 |     0.0000 |          -0.9979 |          -0.2615 |               2000 |         -0.1359 |            0.5833 |    4.9419 | 0.0262 |        2.6944 |     0.0487 |                   63.9269 |
| ΔTCI 2020→2024 (equal-weight, 2020-anchored) | 135 | True        |       0.6751 |              0.0672 |             0.0000 |         0.0507 |                0.0709 |               0.4746 |            0.0546 |                   0.0730 |                  0.4548 |                 -0.0885 |                  0.1977 |                        0.4259 |  -0.3759 |      0.1204 |     0.0018 |          -0.8935 |           0.0582 |               2000 |         -0.2187 |            0.2945 |    3.0604 | 0.0802 |        1.5945 |     0.1938 |                   20.5479 |

Raw IQR and residual SD by exposure quartile:

- TCI 2024 (equal-weight, 2020-anchored): IQR={'Q1': 5.4750000000000085, 'Q2': 2.950000000000003, 'Q3': 2.375, 'Q4': 1.9749999999999943}; raw SD={'Q1': 3.4401270548190057, 'Q2': 2.345308587535228, 'Q3': 2.5528024515238616, 'Q4': 1.6674935560170208}
- ΔTCI 2020→2024 (equal-weight, 2020-anchored): IQR={'Q1': 3.6500000000000057, 'Q2': 3.9749999999999943, 'Q3': 3.9000000000000057, 'Q4': 2.8999999999999915}; raw SD={'Q1': 3.2448340953884474, 'Q2': 3.243279078345811, 'Q3': 2.9687418261450476, 'Q4': 2.920070079495046}

## Component decomposition (single components and poverty+uninsured)

| component           | exposure_type   |   n |   ols_intent |   ols_intent_se_hc3 |   ols_intent_p_hc3 |   ols_exposure |   ols_exposure_se_hc3 |   ols_exposure_p_hc3 |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   log_sq_gamma1 |   log_sq_gamma1_p |   bp_p |   levene_p |   raw_iqr_q1 |   raw_iqr_q4 |   raw_iqr_compression_pct |
|:--------------------|:----------------|----:|-------------:|--------------------:|-------------------:|---------------:|----------------------:|---------------------:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|----------------:|------------------:|-------:|-----------:|-------------:|-------------:|--------------------------:|
| commute_time        | level           | 136 |       0.6667 |              0.0685 |             0.0000 |        -0.0371 |                0.1033 |               0.7191 |           -0.0043 |                  0.9648 |  -0.6835 |     0.0000 |          -1.1495 |          -0.4158 |               2000 |         -0.2309 |            0.3127 | 0.0000 |     0.0013 |       4.5250 |       2.2250 |                   50.8287 |
| commute_time        | change          | 135 |       0.6639 |              0.0658 |             0.0000 |        -0.0825 |                0.0694 |               0.2347 |           -0.0469 |                  0.4848 |  -0.4719 |     0.0006 |          -0.9650 |           0.0053 |               2000 |         -0.3018 |            0.1319 | 0.0706 |     0.0009 |       6.4500 |       2.9750 |                   53.8760 |
| poverty_rate        | level           | 136 |       0.3958 |              0.1527 |             0.0095 |        -0.3871 |                0.1670 |               0.0204 |           -0.3101 |                  0.0000 |  -0.1805 |     0.1447 |          -0.6146 |           0.1078 |               2000 |         -0.3848 |            0.0159 | 0.4158 |     0.0323 |       4.4750 |       2.4000 |                   46.3687 |
| poverty_rate        | change          | 136 |       0.6230 |              0.0731 |             0.0000 |         0.2143 |                0.1010 |               0.0339 |            0.1616 |                  0.1620 |  -0.1012 |     0.4183 |          -0.3947 |           0.5899 |               2000 |          0.1973 |            0.3859 | 0.6420 |     0.6006 |       2.4250 |       3.5750 |                  -47.4227 |
| uninsured_rate      | level           | 136 |       0.5636 |              0.0800 |             0.0000 |        -0.1638 |                0.0746 |               0.0280 |           -0.1576 |                  0.0237 |  -0.3043 |     0.0263 |          -0.7064 |          -0.0702 |               2000 |         -0.5255 |            0.0497 | 0.3239 |     0.2848 |       4.7000 |       2.2000 |                   53.1915 |
| uninsured_rate      | change          | 136 |       0.6671 |              0.0659 |             0.0000 |         0.1039 |                0.0607 |               0.0867 |            0.1135 |                  0.1070 |   0.2717 |     0.0662 |          -0.2309 |           0.8487 |               2000 |          0.1168 |            0.5140 | 0.4098 |     0.3821 |       2.6250 |       5.0750 |                  -93.3333 |
| poverty + uninsured | level           | 136 |       0.4271 |              0.1358 |             0.0017 |        -0.3118 |                0.1399 |               0.0258 |           -0.2461 |                  0.0007 |  -0.1545 |     0.2089 |          -0.5051 |           0.1241 |               2000 |         -0.2816 |            0.0866 | 0.4672 |     0.0917 |       4.7000 |       2.3250 |                   50.5319 |
| poverty + uninsured | change          | 136 |       0.6443 |              0.0670 |             0.0000 |         0.1938 |                0.0814 |               0.0173 |            0.1715 |                  0.0678 |   0.0180 |     0.8678 |          -0.3418 |           0.6834 |               2000 |          0.2109 |            0.2981 | 0.9132 |     0.4241 |       2.8500 |       4.2750 |                  -50.0000 |

Under the primary MLE location-scale specification, commute time has no intent interaction but the largest negative variance slope (γ1 = -.684, p < .001; bootstrap [-1.149, -.416]) and strong BP/Levene evidence. Uninsurance level also has a negative MLE variance slope (γ1 = -.304, p = .026; bootstrap [-.706, -.070]), though BP and Levene do not reject. The auxiliary log-squared residual check reverses the component ranking: commute is not significant (log_sq_gamma1 = -.231, p = .313), whereas poverty (-.385, p = .016) and uninsurance (-.526, p = .050) are significant. Poverty produces a negative interaction but no robust primary variance slope; the poverty+uninsured composite produces the interaction but not a robust variance slope. Single-component results are therefore not interchangeable with the equal-weight TCI, and the ranking depends on the variance estimator.


Demographic-adjusted component models (mean model plus ACS 2023 shares; leverage-adjusted residual variance tests):

| component           |   n |   ols_interaction_adjusted |   ols_interaction_adjusted_p_hc3 |   bp_p_leverage_adjusted |   levene_p_leverage_adjusted |   leverage_adjusted_sd_q1 |   leverage_adjusted_sd_q2 |   leverage_adjusted_sd_q3 |   leverage_adjusted_sd_q4 |   lpa_mean_q1 |   lpa_mean_q4 |   lpa_sd_q1 |   lpa_sd_q2 |   lpa_sd_q3 |   lpa_sd_q4 |
|:--------------------|----:|---------------------------:|---------------------------------:|-------------------------:|-----------------------------:|--------------------------:|--------------------------:|--------------------------:|--------------------------:|--------------:|--------------:|------------:|------------:|------------:|------------:|
| commute_time        | 136 |                     0.0317 |                           0.4151 |                   0.1715 |                       0.2680 |                    0.4104 |                    0.2804 |                    0.3743 |                    0.2920 |       31.6417 |       31.9941 |      8.7637 |      9.6577 |      9.0893 |      9.1511 |
| poverty_rate        | 136 |                    -0.0435 |                           0.2099 |                   0.6781 |                       0.7564 |                    0.2961 |                    0.3566 |                    0.3061 |                    0.3652 |       22.5382 |       42.6235 |      4.2445 |      6.4010 |      5.2439 |      5.1630 |
| uninsured_rate      | 136 |                    -0.0057 |                           0.8966 |                   0.7300 |                       0.9029 |                    0.3233 |                    0.3522 |                    0.3604 |                    0.3234 |       23.7353 |       39.2029 |      5.8372 |      7.8711 |      8.0548 |      6.5048 |
| poverty + uninsured | 136 |                    -0.0192 |                           0.6381 |                   0.6735 |                       0.2831 |                    0.3303 |                    0.2940 |                    0.3018 |                    0.3941 |       22.2382 |       41.7382 |      4.2408 |      5.8558 |      6.1769 |      5.4010 |

After demographic adjustment, every component interaction and residual-variance test is null. Commute BP p = .171 and Levene p = .268; poverty BP .678/Levene .756; uninsurance .730/.903; poverty+uninsurance .674/.283. LPA SD in poverty+uninsurance quartiles does not narrow (Q1 4.24 to Q4 5.40), so the composite's 50.5% raw IQR drop is not explained by a narrower intent distribution.


## Demographic composition (PLACES poststratification) diagnostic

PLACES 2025 uses county-level poverty and county/state random effects, which are constant within Fresno County; tract-level PLACES variation comes primarily from poststratification over individual age, sex, race/ethnicity, and education. ACS 2023 5-year demographic shares (2019–2023) approximate that composition. The 12 non-redundant predictors use one reference category per additive share: sex male; age 65+; race White non-Hispanic; education bachelor+. VIF max = 7.55. In the adjusted PLACES mean models VIF(I) = 17.58 for TCI 2024 and 16.10 for ΔTCI; VIF(E) = 2.35 and 1.07; VIF(I×E) = 1.55 and 1.08. LPA's demographic R² of .937 implies VIF(I) >= 15.9 before E and the interaction are added.

| variable                  | label                                                     |    mean |      sd |     min |     max |
|:--------------------------|:----------------------------------------------------------|--------:|--------:|--------:|--------:|
| pct_female                | % female (reference: male)                                | 50.0492 |  4.3181 | 22.3097 | 60.1121 |
| pct_under18               | % under 18 (reference: 65+)                               | 27.1242 |  6.7263 |  0.4083 | 40.5264 |
| pct_age18_24              | % ages 18–24 (reference: 65+)                             | 10.1642 |  7.4725 |  3.1944 | 83.0306 |
| pct_age25_44              | % ages 25–44 (reference: 65+)                             | 28.7912 |  6.0847 | 12.3156 | 52.4059 |
| pct_age45_64              | % ages 45–64 (reference: 65+)                             | 20.5819 |  4.5604 |  2.8377 | 33.8524 |
| pct_black                 | % Black (reference: White non-Hispanic)                   |  5.9581 |  5.2567 |  0.0000 | 29.5578 |
| pct_asian                 | % Asian (reference: White non-Hispanic)                   | 12.2875 |  9.1447 |  0.0625 | 42.5898 |
| pct_hispanic              | % Hispanic (reference: White non-Hispanic)                | 51.8184 | 17.1681 | 14.1836 | 88.1240 |
| pct_other_race            | % other race (reference: White non-Hispanic)              |  4.2590 |  2.8755 |  0.0000 | 14.3166 |
| pct_less_hs               | % less than high school (reference: bachelor+)            | 21.3843 | 13.9492 |  0.0000 | 53.7575 |
| pct_hs_or_ged             | % high school or GED (reference: bachelor+)               | 23.2721 |  7.4991 |  3.4884 | 43.3393 |
| pct_some_college_or_assoc | % some college or associate degree (reference: bachelor+) | 31.7662 |  6.5334 | 16.8178 | 47.1162 |

Demographic-only models and cross-validated R² (10-fold; LBW n = 135):

| variable                                       |   n |   p |   df_resid |   demographic_r2 |   demographic_adj_r2 |   demographic_cv_r2 |
|:-----------------------------------------------|----:|----:|-----------:|-----------------:|---------------------:|--------------------:|
| PLACES routine checkup                         | 136 |  12 |        123 |           0.9016 |               0.8920 |              0.8635 |
| PLACES routine checkup (logit)                 | 136 |  12 |        123 |           0.9024 |               0.8928 |              0.8674 |
| PLACES dental visit                            | 136 |  12 |        123 |           0.9006 |               0.8909 |              0.8668 |
| PLACES colorectal screening                    | 136 |  12 |        123 |           0.9007 |               0.8910 |              0.8748 |
| PLACES leisure-time physical inactivity (LPA)  | 136 |  12 |        123 |           0.9371 |               0.9309 |              0.9145 |
| TCI 2024 (standardized)                        | 136 |  12 |        123 |           0.5139 |               0.4665 |              0.3859 |
| CalEnviroScreen low birth weight               | 135 |  12 |        122 |           0.3689 |               0.3068 |              0.1036 |
| CalEnviroScreen asthma ED rate                 | 136 |  12 |        123 |           0.7014 |               0.6722 |              0.5924 |
| CalEnviroScreen CVD ED rate                    | 136 |  12 |        123 |           0.6170 |               0.5797 |              0.5322 |
| ACS mean commute time                          | 136 |  12 |        123 |           0.2418 |               0.1678 |             -0.0022 |
| ACS poverty rate                               | 136 |  12 |        123 |           0.6606 |               0.6274 |              0.5612 |
| ACS uninsured rate                             | 136 |  12 |        123 |           0.3737 |               0.3126 |              0.2030 |
| Poverty + uninsurance composite (standardized) | 136 |  12 |        123 |           0.6486 |               0.6144 |              0.5544 |

Adjusted models add the 12 demographic shares to the mean model (HC3 SEs; residual-variance tests use leverage-adjusted residuals; location-scale adjusted slopes are reported but not interpreted when the optimizer reports precision loss):

| outcome                                          | exposure   |   n |   p_demographic |   df_resid_adjusted |   ols_intent_adjusted |   ols_intent_se_hc3 |   ols_intent_adjusted_p_hc3 |   ols_exposure_adjusted |   ols_exposure_se_hc3 |   ols_exposure_adjusted_p_hc3 |   vif_intent_adjusted |   vif_exposure_adjusted |   vif_interaction_adjusted |   ols_interaction_adjusted |   ols_interaction_se_hc3 |   ols_interaction_adjusted_p_hc3 |   ols_r2_adjusted |   ols_adj_r2_adjusted |   ols_cv_r2_adjusted |   leverage_adjusted_sd_q1 |   leverage_adjusted_sd_q2 |   leverage_adjusted_sd_q3 |   leverage_adjusted_sd_q4 |   bp_p_leverage_adjusted |   levene_p_leverage_adjusted |   gamma1_adjusted |   gamma1_adjusted_p | location_scale_converged   |
|:-------------------------------------------------|:-----------|----:|----------------:|--------------------:|----------------------:|--------------------:|----------------------------:|------------------------:|----------------------:|------------------------------:|----------------------:|------------------------:|---------------------------:|---------------------------:|-------------------------:|---------------------------------:|------------------:|----------------------:|---------------------:|--------------------------:|--------------------------:|--------------------------:|--------------------------:|-------------------------:|-----------------------------:|------------------:|--------------------:|:---------------------------|
| PLACES routine checkup                           | TCI 2024   | 136 |              12 |                 120 |               -0.0808 |              0.1511 |                      0.5926 |                 -0.0691 |                0.0513 |                        0.1785 |               17.5801 |                  2.3477 |                     1.5529 |                     0.0081 |                   0.0386 |                           0.8330 |            0.9040 |                0.8920 |               0.8554 |                    0.3542 |                    0.2866 |                    0.3958 |                    0.3286 |                   0.9403 |                       0.6774 |            0.0515 |              0.7688 | False                      |
| PLACES routine checkup                           | ΔTCI       | 135 |              12 |                 119 |               -0.0316 |              0.1349 |                      0.8150 |                  0.0043 |                0.0388 |                        0.9124 |               16.1020 |                  1.0748 |                     1.0846 |                     0.0311 |                   0.0329 |                           0.3441 |            0.9027 |                0.8905 |               0.8468 |                    0.3771 |                    0.3244 |                    0.3098 |                    0.3641 |                   0.5528 |                       0.5330 |           -0.1854 |              0.2336 | False                      |
| PLACES routine checkup (logit-scale sensitivity) | TCI 2024   | 136 |              12 |                 120 |               -0.0893 |              0.1467 |                      0.5427 |                 -0.0758 |                0.0510 |                        0.1367 |               17.5801 |                  2.3477 |                     1.5529 |                     0.0016 |                   0.0388 |                           0.9668 |            0.9051 |                0.8932 |               0.8598 |                    0.3815 |                    0.2805 |                    0.3667 |                    0.3216 |                   0.5285 |                       0.4037 |           -0.1362 |              0.4431 | False                      |
| PLACES routine checkup (logit-scale sensitivity) | ΔTCI       | 135 |              12 |                 119 |               -0.0411 |              0.1293 |                      0.7509 |                  0.0029 |                0.0368 |                        0.9362 |               16.1020 |                  1.0748 |                     1.0846 |                     0.0278 |                   0.0324 |                           0.3918 |            0.9034 |                0.8912 |               0.8521 |                    0.3771 |                    0.3364 |                    0.3113 |                    0.3379 |                   0.3146 |                       0.4649 |           -0.2452 |              0.1210 | False                      |
| PLACES dental visit                              | TCI 2024   | 136 |              12 |                 120 |                0.9232 |              0.1068 |                      0.0000 |                 -0.0314 |                0.0289 |                        0.2777 |               17.5801 |                  2.3477 |                     1.5529 |                    -0.0487 |                   0.0253 |                           0.0540 |            0.9543 |                0.9486 |               0.9400 |                    0.1753 |                    0.2552 |                    0.2429 |                    0.2363 |                   0.3523 |                       0.1938 |            0.3321 |              0.0807 | False                      |
| PLACES dental visit                              | ΔTCI       | 135 |              12 |                 119 |                0.9093 |              0.1042 |                      0.0000 |                  0.0190 |                0.0267 |                        0.4757 |               16.1020 |                  1.0748 |                     1.0846 |                    -0.0226 |                   0.0257 |                           0.3804 |            0.9530 |                0.9471 |               0.9346 |                    0.2560 |                    0.2265 |                    0.2064 |                    0.2466 |                   0.5269 |                       0.4068 |           -0.1197 |              0.3821 | False                      |
| PLACES colorectal screening                      | TCI 2024   | 136 |              12 |                 120 |                0.6164 |              0.1285 |                      0.0000 |                 -0.0718 |                0.0342 |                        0.0358 |               17.5801 |                  2.3477 |                     1.5529 |                     0.0172 |                   0.0277 |                           0.5349 |            0.9329 |                0.9245 |               0.9099 |                    0.2028 |                    0.3130 |                    0.2944 |                    0.2970 |                   0.3480 |                       0.1123 |            0.2869 |              0.0953 | False                      |
| PLACES colorectal screening                      | ΔTCI       | 135 |              12 |                 119 |                0.6830 |              0.1229 |                      0.0000 |                 -0.0038 |                0.0319 |                        0.9058 |               16.1020 |                  1.0748 |                     1.0846 |                     0.0394 |                   0.0279 |                           0.1578 |            0.9309 |                0.9222 |               0.9073 |                    0.3367 |                    0.2485 |                    0.2676 |                    0.2777 |                   0.0756 |                       0.4367 |           -0.2812 |              0.0388 | False                      |
| CalEnviroScreen low birth weight                 | TCI 2024   | 135 |              12 |                 119 |                0.9082 |              0.3611 |                      0.0119 |                  0.0317 |                0.1062 |                        0.7651 |               18.0290 |                  2.3606 |                     1.5537 |                    -0.2690 |                   0.1074 |                           0.0122 |            0.4470 |                0.3773 |               0.1691 |                    0.8719 |                    0.8670 |                    0.7246 |                    0.7728 |                   0.3771 |                       0.2749 |           -0.0987 |              0.4091 | False                      |
| CalEnviroScreen low birth weight                 | ΔTCI       | 134 |              12 |                 118 |                0.5881 |              0.3276 |                      0.0726 |                  0.0339 |                0.0805 |                        0.6736 |               16.4446 |                  1.0455 |                     1.0767 |                    -0.1274 |                   0.0738 |                           0.0842 |            0.4117 |                0.3369 |               0.0962 |                    0.7934 |                    0.7782 |                    0.8912 |                    0.8172 |                   0.8351 |                       0.7149 |           -0.0364 |              0.8464 | False                      |
| CalEnviroScreen asthma ED rate                   | TCI 2024   | 136 |              12 |                 120 |                0.3384 |              0.2641 |                      0.2001 |                 -0.0079 |                0.0819 |                        0.9230 |               17.5801 |                  2.3477 |                     1.5529 |                    -0.0271 |                   0.0677 |                           0.6888 |            0.7084 |                0.6720 |               0.5663 |                    0.6275 |                    0.6079 |                    0.4954 |                    0.6331 |                   0.8332 |                       0.4984 |            0.0739 |              0.6089 | True                       |
| CalEnviroScreen asthma ED rate                   | ΔTCI       | 135 |              12 |                 119 |                0.2745 |              0.2549 |                      0.2816 |                  0.0377 |                0.0622 |                        0.5438 |               16.1020 |                  1.0748 |                     1.0846 |                    -0.0346 |                   0.0635 |                           0.5852 |            0.7098 |                0.6732 |               0.5519 |                    0.6533 |                    0.5069 |                    0.5156 |                    0.6264 |                   0.9081 |                       0.3298 |            0.0914 |              0.5353 | True                       |
| CalEnviroScreen CVD ED rate                      | TCI 2024   | 136 |              12 |                 120 |               -0.0552 |              0.2637 |                      0.8343 |                  0.0046 |                0.0824 |                        0.9553 |               17.5801 |                  2.3477 |                     1.5529 |                     0.0779 |                   0.0811 |                           0.3368 |            0.6209 |                0.5735 |               0.5129 |                    0.5495 |                    0.5949 |                    0.5593 |                    0.8881 |                   0.0045 |                       0.0567 |            0.4527 |              0.0005 | False                      |
| CalEnviroScreen CVD ED rate                      | ΔTCI       | 135 |              12 |                 119 |               -0.1214 |              0.2359 |                      0.6069 |                  0.0167 |                0.0592 |                        0.7783 |               16.1020 |                  1.0748 |                     1.0846 |                    -0.0227 |                   0.0636 |                           0.7216 |            0.6414 |                0.5962 |               0.5118 |                    0.6811 |                    0.6049 |                    0.7553 |                    0.4734 |                   0.4930 |                       0.1115 |           -0.1193 |              0.4262 | True                       |
| CalEnviroScreen CVD ED rate (log-scale)          | TCI 2024   | 136 |              12 |                 120 |               -0.0936 |              0.2477 |                      0.7054 |                  0.0001 |                0.0788 |                        0.9994 |               17.5801 |                  2.3477 |                     1.5529 |                     0.0397 |                   0.0774 |                           0.6079 |            0.6498 |                0.6060 |               0.5566 |                    0.6259 |                    0.6222 |                    0.5207 |                    0.7595 |                   0.2939 |                       0.5238 |            0.1549 |              0.2051 | True                       |
| CalEnviroScreen CVD ED rate (log-scale)          | ΔTCI       | 135 |              12 |                 119 |               -0.1750 |              0.2235 |                      0.4336 |                  0.0089 |                0.0511 |                        0.8621 |               16.1020 |                  1.0748 |                     1.0846 |                    -0.0380 |                   0.0561 |                           0.4981 |            0.6702 |                0.6286 |               0.5625 |                    0.6253 |                    0.6350 |                    0.7318 |                    0.4055 |                   0.2850 |                       0.0218 |           -0.2240 |              0.1711 | False                      |

Partial correlation between checkup and TCI after demographic composition: -0.142 (p = 0.113, df = 123). Demographic adjustment cannot separate pure MRP poststratification mechanics from genuine demographic/fundamental-cause stratification; it is a diagnostic, not a causal control.


## Descriptive statistics (raw variables)

| variable                                          |   n |      mean |        sd |       min |       q25 |    median |       q75 |       iqr |
|:--------------------------------------------------|----:|----------:|----------:|----------:|----------:|----------:|----------:|----------:|
| PLACES routine checkup (%)                        | 136 |   70.9529 |    3.0721 |   62.1000 |   69.0000 |   70.5000 |   72.7250 |    3.7250 |
| PLACES leisure-time physical inactivity (%)       | 136 |   32.1662 |    9.0693 |   15.5000 |   24.6500 |   32.0500 |   39.1000 |   14.4500 |
| PLACES dental visit (%)                           | 136 |   53.1316 |   12.1687 |   30.2000 |   42.7750 |   52.5500 |   63.4500 |   20.6750 |
| PLACES colorectal screening (%)                   | 136 |   55.7897 |    8.5871 |   38.7000 |   48.6500 |   56.2000 |   63.2500 |   14.6000 |
| CalEnviroScreen low birth weight (%)              | 135 |    6.6590 |    1.8086 |    2.0800 |    5.5800 |    6.6700 |    7.8000 |    2.2200 |
| CalEnviroScreen asthma ED rate (per 10,000)       | 136 |   56.1797 |   17.8441 |   18.4500 |   48.2325 |   51.9300 |   68.1925 |   19.9600 |
| CalEnviroScreen CVD ED rate (per 10,000)          | 136 |   15.2238 |    3.1093 |    8.7500 |   13.8200 |   15.0200 |   15.9775 |    2.1575 |
| ACS mean commute time (minutes)                   | 136 |   22.3618 |    3.9367 |   12.5000 |   19.6000 |   22.3500 |   24.9250 |    5.3250 |
| ACS poverty rate (%)                              | 136 |   20.7382 |   12.9938 |    1.7000 |    9.5500 |   17.9500 |   31.1250 |   21.5750 |
| ACS uninsured rate (%)                            | 136 |    6.4588 |    3.8803 |    0.2000 |    3.5750 |    5.9500 |    9.0750 |    5.5000 |
| Anchored TCI 2024 (sum of 2020-anchored z scores) | 136 |   -0.3571 |    1.9128 |   -4.4532 |   -1.6083 |   -0.4848 |    0.9971 |    2.6054 |
| ΔTCI 2020→2024 (anchored TCI difference)          | 135 |   -0.3505 |    1.6299 |   -6.8493 |   -1.3015 |   -0.3210 |    0.5578 |    1.8594 |
| PLACES checkup 95% CI width (percentage points)   | 136 |    7.4015 |    0.6068 |    5.7000 |    7.0000 |    7.5000 |    7.8000 |    0.8000 |
| PLACES 2020 Census tract population               | 136 | 4515.3971 | 1722.1041 | 1439.0000 | 3385.5000 | 4385.0000 | 5476.0000 | 2090.5000 |

## PLACES MRP precision diagnostics and sensitivity

PLACES CI widths are themselves outputs of the MRP model. They correlate strongly with modeled prevalence and with TCI:

| diagnostic                                                |       r |
|:----------------------------------------------------------|--------:|
| checkup CI width vs checkup                               | -0.9739 |
| checkup CI width vs TCI 2024                              |  0.5496 |
| LPA CI width vs LPA                                       |  0.9218 |
| LPA CI width vs TCI 2024                                  |  0.6434 |
| checkup CI width vs LPA CI width                          |  0.6930 |
| checkup CI width vs 2020 Census tract population (PLACES) |  0.1233 |

Sensitivity adding CI widths to the OLS mean model:

| exposure   | model                       |   n |   ols_interaction |   ols_interaction_p_hc3 |   ci_width_coef |   ci_width_p_hc3 |
|:-----------|:----------------------------|----:|------------------:|------------------------:|----------------:|-----------------:|
| TCI 2024   | Baseline (no CI widths)     | 136 |           -0.2064 |                  0.0072 |        nan      |         nan      |
| TCI 2024   | + checkup CI width          | 136 |           -0.0517 |                  0.0168 |         -1.5350 |           0.0000 |
| TCI 2024   | + checkup and LPA CI widths | 136 |           -0.0460 |                  0.0357 |         -1.5190 |           0.0000 |
| ΔTCI       | Baseline (no CI widths)     | 135 |            0.0546 |                  0.4548 |        nan      |         nan      |
| ΔTCI       | + checkup CI width          | 135 |            0.0177 |                  0.4505 |         -1.5650 |           0.0000 |
| ΔTCI       | + checkup and LPA CI widths | 135 |            0.0208 |                  0.3612 |         -1.5406 |           0.0000 |

Interpretation: CI width is not independent precision. Checkup prevalence is above 50% and LPA below 50%, so p(1-p) decreases with prevalence for checkup and increases for LPA; that mechanical link explains the opposite correlations of CI width with the two outcomes. The Q4 checkup CI width of 7.76 pp implies an SE of about 1.98 pp (width / 3.92), which exceeds the observed Q4 checkup SD of 1.67 pp. Adding the outcome CI width to the mean model is conditioning on a post-outcome MRP quantity, so the adjusted θ3 is a diagnostic stress test, not robustness or causal adjustment. Variance-function models adding both CI widths were non-convergent/unstable under collinearity and are not interpreted.


## Spatial dependence diagnostics and spatial-error sensitivity

Queen contiguity weights on 136 city tracts (row-standardized): 136 tracts, one connected component, no islands, mean 6.26 neighbors (range 2-12).

| variable                                  |   moran_I |   permutation_p |   z_rand |
|:------------------------------------------|----------:|----------------:|---------:|
| PLACES routine checkup                    |    0.4798 |          0.0010 |  10.0753 |
| PLACES leisure-time physical inactivity   |    0.7296 |          0.0010 |  15.1349 |
| TCI 2024                                  |    0.3279 |          0.0010 |   6.9251 |
| main OLS residual                         |    0.1604 |          0.0030 |   3.5222 |
| main OLS squared residual                 |   -0.0180 |          0.4950 |  -0.2526 |
| demographic-adjusted checkup OLS residual |    0.1018 |          0.0190 |   2.2514 |

Spatial-error (ML) models treat residual spatial dependence via a spatial error term; weights row-standardized. Values are standardized outcome and standardized exposures.

| exposure               |   n |   spatial_error_interaction |   spatial_error_interaction_se |   spatial_error_interaction_p |   lambda |   lambda_se |   lambda_p |
|:-----------------------|----:|----------------------------:|-------------------------------:|------------------------------:|---------:|------------:|-----------:|
| TCI 2024               | 136 |                     -0.1805 |                         0.0637 |                        0.0046 |   0.3955 |      0.1178 |     0.0008 |
| ΔTCI                   | 135 |                      0.0538 |                         0.0606 |                        0.3747 |   0.4487 |      0.1131 |     0.0001 |
| Checkup + demographics | 136 |                      0.0123 |                         0.0325 |                        0.7039 |   0.3809 |      0.1193 |     0.0014 |

The OLS interaction remains negative and significant in the spatial-error model for TCI 2024; the ΔTCI interaction remains null. The main OLS residual Moran’s I = .160 (p = .003) and squared-residual Moran’s I = -.018 (p = .495) refer to the unadjusted TCI 2024 checkup model; the squared-residual Moran test was not run on the demographic-adjusted model. Adding the ACS 2023 demographics to the spatial-error model reduces the interaction to .012 (p = .704). The demographic-adjusted checkup residual still has Moran’s I = .102 (p = .019). Spatial dependence is nontrivial (λ≈0.40–0.45), so conventional HC3 p-values are not spatially adjusted; the spatial-error model is the more appropriate mean-model sensitivity. The variance model is not spatially adjusted, and the squared-residual Moran test does not detect spatial clustering of residual variance in the unadjusted model.


## PCA sensitivity: pooled 2020+2024

Pooling 2020 and 2024 rows treats overlapping ACS vintage estimates as independent observations, so these models overstate precision; the 2020-baseline-only models below avoid that.

| component      |   signed_pc1_loading |   abs_normalized_weight |
|:---------------|---------------------:|------------------------:|
| commute_time   |              -0.1801 |                  0.1146 |
| poverty_rate   |               0.7051 |                  0.4488 |
| uninsured_rate |               0.6859 |                  0.4366 |

PC1 explained share = 0.503; PC2 = 0.332; PC3 = 0.166. Signed PC1 gives a negative commute loading; absolute-loading weights preserve component directions.

Component correlation matrix (pooled): commute–poverty = -0.118, commute–uninsured = -0.012, poverty–uninsured = 0.492.

| exposure_label               |   n |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   log_sq_gamma1 |   log_sq_gamma1_p |   bp_p |   levene_p |
|:-----------------------------|----:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|----------------:|------------------:|-------:|-----------:|
| PCA (abs loadings), TCI 2024 | 136 |           -0.2477 |                  0.0008 |  -0.2638 |     0.0383 |          -0.5793 |           0.0257 |               2000 |         -0.1813 |            0.3300 | 0.2530 |     0.1660 |
| PCA (signed PC1), TCI 2024   | 136 |           -0.2405 |                  0.0008 |  -0.0504 |     0.6752 |          -0.4045 |           0.2400 |               2000 |         -0.4366 |            0.0116 | 0.8052 |     0.1341 |
| PCA (abs loadings), ΔTCI     | 135 |            0.1299 |                  0.1570 |  -0.1247 |     0.2845 |          -0.4712 |           0.5324 |               2000 |         -0.0536 |            0.8079 | 0.4933 |     0.6448 |
| PCA (signed PC1), ΔTCI       | 135 |            0.1973 |                  0.0292 |   0.1038 |     0.3306 |          -0.3139 |           0.7388 |               2000 |          0.2918 |            0.2063 | 0.5192 |     0.5911 |

## PCA sensitivity: 2020 baseline only

| component      |   signed_pc1_loading |   abs_normalized_weight |
|:---------------|---------------------:|------------------------:|
| commute_time   |              -0.2684 |                  0.1646 |
| poverty_rate   |               0.6983 |                  0.4283 |
| uninsured_rate |               0.6636 |                  0.4071 |

2020 PC1 explained share = 0.513; PC2 = 0.326; PC3 = 0.162.

Component correlation matrix (2020): commute–poverty = -0.171, commute–uninsured = -0.037, poverty–uninsured = 0.497.

| exposure_label            |   n |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   log_sq_gamma1 |   log_sq_gamma1_p |   bp_p |   levene_p |
|:--------------------------|----:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|----------------:|------------------:|-------:|-----------:|
| 2020 PCA signed, TCI 2024 | 136 |           -0.2362 |                  0.0010 |   0.0073 |     0.9517 |          -0.3979 |           0.3309 |               2000 |         -0.4982 |            0.0108 | 0.9715 |     0.2362 |
| 2020 PCA abs, TCI 2024    | 136 |           -0.2456 |                  0.0009 |  -0.3254 |     0.0114 |          -0.6556 |          -0.0407 |               2000 |         -0.0249 |            0.9134 | 0.1779 |     0.1709 |
| 2020 PCA signed, ΔTCI     | 135 |            0.2024 |                  0.0209 |   0.1354 |     0.2087 |          -0.3129 |           0.7500 |               2000 |          0.2250 |            0.3030 | 0.4028 |     0.7213 |
| 2020 PCA abs, ΔTCI        | 135 |            0.1115 |                  0.2072 |  -0.1994 |     0.0933 |          -0.5598 |           0.3465 |               2000 |         -0.1282 |            0.5270 | 0.2900 |     0.8794 |

## Outcomes (PLACES MRP and non-PLACES checks)

| family            | outcome                          | exposure   |   n |   ols_intent |   ols_exposure |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   log_sq_gamma1 |   log_sq_gamma1_p |   bp_p |   levene_p |   raw_iqr_q1 |   raw_iqr_q4 |   raw_iqr_compression_pct |
|:------------------|:---------------------------------|:-----------|----:|-------------:|---------------:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|----------------:|------------------:|-------:|-----------:|-------------:|-------------:|--------------------------:|
| PLACES MRP        | PLACES routine checkup           | TCI 2024   | 136 |       0.5117 |        -0.2437 |           -0.2064 |                  0.0072 |  -0.5771 |     0.0000 |          -0.9979 |          -0.2615 |               2000 |         -0.1359 |            0.5833 | 0.0262 |     0.0487 |       5.4750 |       1.9750 |                   63.9269 |
| PLACES MRP        | PLACES routine checkup           | ΔTCI       | 135 |       0.6751 |         0.0507 |            0.0546 |                  0.4548 |  -0.3759 |     0.0018 |          -0.8935 |           0.0582 |               2000 |         -0.2187 |            0.2945 | 0.0802 |     0.1938 |       3.6500 |       2.9000 |                   20.5479 |
| PLACES MRP        | PLACES dental visit              | TCI 2024   | 136 |       0.9265 |        -0.0502 |           -0.0636 |                  0.0025 |  -0.2030 |     0.1811 |          -0.5949 |           0.2282 |               2000 |          0.0664 |            0.7557 | 0.5138 |     0.4524 |      15.1000 |       8.8250 |                   41.5563 |
| PLACES MRP        | PLACES dental visit              | ΔTCI       | 135 |       0.9593 |         0.0432 |           -0.0090 |                  0.7465 |  -0.2973 |     0.0115 |          -0.7228 |           0.1468 |               2000 |         -0.3258 |            0.0600 | 0.0938 |     0.0918 |      20.2250 |      17.9250 |                   11.3721 |
| PLACES MRP        | PLACES colorectal screening      | TCI 2024   | 136 |       0.7892 |        -0.1546 |           -0.0520 |                  0.1674 |  -0.6503 |     0.0000 |          -1.0361 |          -0.1950 |               2000 |         -0.3712 |            0.0481 | 0.0535 |     0.0679 |      10.1500 |       7.5000 |                   26.1084 |
| PLACES MRP        | PLACES colorectal screening      | ΔTCI       | 135 |       0.8963 |         0.0209 |            0.0288 |                  0.4896 |  -0.4489 |     0.0009 |          -0.8186 |           0.0916 |               2000 |          0.0714 |            0.8206 | 0.0767 |     0.6843 |      14.9250 |      12.6500 |                   15.2429 |
| birth records     | CalEnviroScreen low birth weight | TCI 2024   | 135 |       0.5818 |         0.0745 |           -0.2262 |                  0.0119 |   0.0723 |     0.5556 |          -0.2807 |           0.3016 |               2000 |          0.0050 |            0.9754 | 0.7030 |     0.7337 |       2.0675 |       2.2650 |                   -9.5526 |
| birth records     | CalEnviroScreen low birth weight | ΔTCI       | 134 |       0.5053 |         0.0562 |           -0.0909 |                  0.2026 |   0.2461 |     0.0839 |          -0.2261 |           0.7667 |               2000 |          0.4134 |            0.0854 | 0.4102 |     0.7860 |       2.2250 |       1.9125 |                   14.0449 |
| ED administrative | CalEnviroScreen asthma ED rate   | TCI 2024   | 136 |       0.8023 |         0.0045 |           -0.0430 |                  0.3797 |   0.1074 |     0.3555 |          -0.1598 |           0.3646 |               2000 |          0.1715 |            0.3150 | 0.2902 |     0.8512 |      20.0150 |      22.4350 |                  -12.0909 |
| ED administrative | CalEnviroScreen asthma ED rate   | ΔTCI       | 135 |       0.7900 |         0.0475 |           -0.0150 |                  0.8225 |   0.1967 |     0.1166 |          -0.1276 |           0.4662 |               2000 |         -0.0351 |            0.8839 | 0.1019 |     0.8857 |      18.5800 |      19.1650 |                   -3.1485 |
| ED administrative | CalEnviroScreen CVD ED rate      | TCI 2024   | 136 |       0.6329 |        -0.0602 |           -0.0519 |                  0.4994 |   0.4028 |     0.0006 |           0.1822 |           0.6130 |               2000 |          0.5111 |            0.0086 | 0.0017 |     0.0263 |       3.2275 |       5.8975 |                  -82.7266 |
| ED administrative | CalEnviroScreen CVD ED rate      | ΔTCI       | 135 |       0.6582 |         0.0485 |           -0.0377 |                  0.6270 |  -0.1150 |     0.2882 |          -1.0207 |           0.1774 |               2000 |         -0.2683 |            0.1849 | 0.3613 |     0.0286 |       2.7625 |       2.0200 |                   26.8778 |

Note: dental and colorectal screening in PLACES 2025 are based on 2022 BRFSS; checkup and LPA are based on 2023 BRFSS. PLACES estimates are MRP-modeled. LBW is birth-record-derived; asthma and CVD ED rates are administrative ED measures distributed by CalEnviroScreen 5.0; some ED measures draw on Tracking California spatial data, so the ED indicators are not fully model-free. CalEnviroScreen 5.0 population characteristics use 2020–2024 ACS 5-year estimates, but the downloaded dictionary does not list indicator-specific health data years.


Log and square-root scale sensitivity for adverse non-PLACES indicators (sign-reversed so higher Y is better):

| outcome   | scale   | exposure   |   n |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   bp_p |   levene_p |
|:----------|:--------|:-----------|----:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|-------:|-----------:|
| lbw       | log     | TCI 2024   | 135 |           -0.2655 |                  0.0067 |  -0.0555 |     0.6104 |          -0.5591 |           0.1953 |               2000 | 0.6702 |     0.2122 |
| lbw       | log     | ΔTCI       | 134 |           -0.0962 |                  0.1857 |   0.2355 |     0.1501 |          -0.2133 |           0.6983 |               2000 | 0.4834 |     0.5227 |
| lbw       | sqrt    | TCI 2024   | 135 |           -0.2474 |                  0.0086 |   0.0143 |     0.9004 |          -0.3970 |           0.2462 |               2000 | 0.9159 |     0.4685 |
| lbw       | sqrt    | ΔTCI       | 134 |           -0.0954 |                  0.1878 |   0.2271 |     0.1342 |          -0.2039 |           0.6803 |               2000 | 0.4195 |     0.6801 |
| asthma    | log     | TCI 2024   | 136 |           -0.1309 |                  0.0078 |  -0.3093 |     0.0083 |          -0.6039 |          -0.0936 |               2000 | 0.0163 |     0.1152 |
| asthma    | log     | ΔTCI       | 135 |            0.0013 |                  0.9851 |   0.1594 |     0.2258 |          -0.1353 |           0.4834 |               2000 | 0.2524 |     0.8806 |
| asthma    | sqrt    | TCI 2024   | 136 |           -0.0880 |                  0.0691 |  -0.0886 |     0.4469 |          -0.3592 |           0.1404 |               2000 | 0.3935 |     0.8248 |
| asthma    | sqrt    | ΔTCI       | 135 |           -0.0074 |                  0.9120 |   0.1787 |     0.1643 |          -0.1115 |           0.4492 |               2000 | 0.1354 |     0.8785 |
| cvd       | log     | TCI 2024   | 136 |           -0.1197 |                  0.1005 |   0.1202 |     0.2737 |          -0.1151 |           0.3170 |               2000 | 0.2104 |     0.3296 |
| cvd       | log     | ΔTCI       | 135 |           -0.0390 |                  0.5786 |  -0.1579 |     0.1737 |          -0.9165 |           0.1028 |               2000 | 0.2027 |     0.0117 |
| cvd       | sqrt    | TCI 2024   | 136 |           -0.0856 |                  0.2513 |   0.2634 |     0.0204 |           0.0362 |           0.4651 |               2000 | 0.0158 |     0.1142 |
| cvd       | sqrt    | ΔTCI       | 135 |           -0.0384 |                  0.6030 |  -0.1347 |     0.2269 |          -0.9640 |           0.1377 |               2000 | 0.2681 |     0.0180 |

CVD high-rate and outlier sensitivity:

| subset                        | exposure   |   n |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   bp_p |   levene_p |
|:------------------------------|:-----------|----:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|-------:|-----------:|
| Drop top 5% CVD + 06019003401 | TCI 2024   | 128 |           -0.1106 |                  0.1509 |   0.2065 |     0.1102 |          -0.2971 |           0.4738 |               2000 | 0.2352 |     0.9868 |
| Drop top 5% CVD + 06019003401 | ΔTCI       | 127 |           -0.0199 |                  0.7220 |  -0.5341 |     0.0017 |          -0.9372 |          -0.0334 |               2000 | 0.0772 |     0.0080 |
| Drop 06019003401 only         | TCI 2024   | 135 |           -0.0245 |                  0.7621 |   0.4126 |     0.0007 |           0.2053 |           0.6501 |               2000 | 0.0026 |     0.0467 |
| Drop 06019003401 only         | ΔTCI       | 134 |           -0.0089 |                  0.9191 |  -0.1550 |     0.2042 |          -0.9643 |           0.1495 |               2000 | 0.2913 |     0.0417 |

Logit-scale routine-checkup sensitivity:

| exposure   |   n |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |   bp_p |   levene_p |
|:-----------|----:|------------------:|------------------------:|---------:|-----------:|-----------------:|-----------------:|-------------------:|-------:|-----------:|
| TCI 2024   | 136 |           -0.2184 |                  0.0062 |  -0.6486 |     0.0000 |          -1.0684 |          -0.3436 |               2000 | 0.0091 |     0.0146 |
| ΔTCI       | 135 |            0.0505 |                  0.4787 |  -0.4073 |     0.0010 |          -0.9103 |          -0.0027 |               2000 | 0.0797 |     0.2002 |

After demographic adjustment, the logit-scale checkup residual-variance tests are null (BP p = .529, Levene p = .404 for TCI; adjusted interaction p = .967). CVD’s adjusted raw-scale interaction is null (+.078, p = .337), with leverage-adjusted BP .0045 and Levene .057; its leverage-adjusted residual SD jumps from .550-.595 in Q1-Q3 to .888 in Q4. The adjusted log-scale CVD model, which converged, gives interaction +.040 (p = .608), BP .294, Levene .524, and non-significant γ1 .155 (p = .205). The .210 log-scale BP quoted above is the unadjusted CVD value. The raw-scale CVD widening is not robust to log scale (γ1 .120, p = .274; BP .210, Levene .330) or to dropping the top 5% CVD tracts plus 06019003401 (n = 128; γ1 .206, p = .110; BP .235; Levene .987). The paired ΔTCI row for the same trim (n = 127) gives γ1 -.534 (p = .0017; bootstrap [-.937, -.033]; BP .077; Levene .008); that post-hoc exploratory slope is inconsistent with the untrimmed, null ΔTCI and with BP .077 and should not be read as coherent compression. Asthma is scale-dependent (log γ1 -.309, p = .008; interaction -.131, p = .008; BP .016; Levene .115; sqrt γ1 -.089, p = .447), and LBW is null on log/sqrt scales. CVD sqrt-scale γ1 is .263 (p = .020; BP .016; bootstrap [.036, .465]). The ΔTCI CVD Levene test is .029 while BP is .361 and γ1 is -.115 (p = .288), so it is not a coherent compression signal.


## Outlier 06019003401 ACS MOEs and measurement-error propagation

| component      |   estimate_2020 |   moe_2020_90 |   estimate_2024 |   moe_2024_90 |   change |   change_90ci_halfwidth |   change_90ci_low |   change_90ci_high |
|:---------------|----------------:|--------------:|----------------:|--------------:|---------:|------------------------:|------------------:|-------------------:|
| commute_time   |         26.6000 |        9.1000 |         35.4000 |        8.6000 |   8.8000 |                 12.5208 |           -3.7208 |            21.3208 |
| poverty_rate   |         38.4000 |       15.0000 |         29.6000 |       13.7000 |  -8.8000 |                 20.3148 |          -29.1148 |            11.5148 |
| uninsured_rate |          5.2000 |        4.7000 |         17.2000 |       10.7000 |  12.0000 |                 11.6867 |            0.3133 |            23.6867 |

Poverty, vehicle, and insurance context for 06019003401:

|      year |   total_pop_poverty_status |   total_below_poverty |   poverty_rate |   no_vehicle_households |   uninsured_count |   total_pop_insurance |   uninsured_rate |   poverty_count_change_pct |   no_vehicle_change_pct |   poverty_rate_change_pp |
|----------:|---------------------------:|----------------------:|---------------:|------------------------:|------------------:|----------------------:|-----------------:|---------------------------:|------------------------:|-------------------------:|
| 2020.0000 |                  3354.0000 |             1289.0000 |         0.3843 |                636.0000 |          174.0000 |             3354.0000 |           0.0519 |                     2.0171 |                 26.5723 |                  -0.0879 |
| 2024.0000 |                  4437.0000 |             1315.0000 |         0.2964 |                805.0000 |          764.0000 |             4437.0000 |           0.1722 |                     2.0171 |                 26.5723 |                  -0.0879 |

This tract is the 2020 tract formed from 2010 tract 06019003400 (0.930 km² areal part); 2020–2024 ACS vintages use 2020 boundaries, so the 2020→2024 ΔTCI is not a 2010-boundary switch artifact. The 2019 ACS vintage still uses the old tract 06019003400.


Monte Carlo: 5,000 draws of ACS component estimates with SE=MOE/1.645, percent components clipped to [0, 100] and commute time clipped to >= 0. The interaction and variance models are refitted in the first 200 draws, leaving only about five observations in each tail of the 2.5%-97.5% interval; interval endpoints are coarse Monte Carlo summaries. The observed anchored ΔTCI for 06019003401 is +4.80 raw units (z = +3.17), while the v1 within-year raw value is +5.08. The MC median raw delta is 4.00 (z = 2.35), lower because adding zero-mean noise to already-noisy ACS point estimates inflates the simulated cross-tract SDs and mechanically shrinks z-scores; the same double-noising attenuates the interaction (unadjusted θ3 -.206 to MC median -.185) and variance slope (unadjusted γ1 -.577 to MC median -.499) rather than de-attenuating them toward a true parameter. Clipping also biases components near the boundary, especially the 2020 uninsured rate. The 30.1% figure is not a posterior probability that the true delta exceeds or falls below 3 SD. These intervals propagate ACS component MOEs only; they do not include regression sampling error, ACS MOE dependence across overlapping vintages, or model-specification uncertainty. For a difference, independent-error propagation is conservative because overlapping 5-year years induce positive covariance. The main interaction HC3 CI is in the primary-model table.

|   n_sim |   n_ols_draws |   n_gamma_draws |   n_common_tracts |   observed_anchored_delta_raw |   observed_anchored_delta_z |   observed_anchored_tci_raw |   observed_anchored_tci_z |   observed_v1_raw_delta |   delta_z_median | delta_z_95ci                              |   delta_raw_median | delta_raw_95ci                           |   proportion_delta_z_gt_2 |   proportion_delta_z_gt_3 |   proportion_top_quartile |   mc_ols_interaction_level_median | mc_ols_interaction_level_95ci               |   mc_ols_interaction_delta_median | mc_ols_interaction_delta_95ci              |   n_ols_gamma_draws |   mc_gamma_level_median | mc_gamma_level_95ci                         |   mc_gamma_delta_median | mc_gamma_delta_95ci                        |
|--------:|--------------:|----------------:|------------------:|------------------------------:|----------------------------:|----------------------------:|--------------------------:|------------------------:|-----------------:|:------------------------------------------|-------------------:|:-----------------------------------------|--------------------------:|--------------------------:|--------------------------:|----------------------------------:|:--------------------------------------------|----------------------------------:|:-------------------------------------------|--------------------:|------------------------:|:--------------------------------------------|------------------------:|:-------------------------------------------|
|    5000 |           200 |             200 |               135 |                        4.8020 |                      3.1730 |                      6.5165 |                    3.6068 |                  5.0832 |           2.3524 | [-0.25711551936037397, 4.662724288181926] |             3.9966 | [-0.8069183990544643, 8.952517762902808] |                    0.6166 |                    0.3008 |                    0.9124 |                           -0.1848 | [-0.2431328119775921, -0.12933196090566632] |                            0.0493 | [-0.03251150052574963, 0.1304570184623185] |                 200 |                 -0.4985 | [-0.6980813126964832, -0.32606178300452704] |                 -0.3003 | [-0.5854456518224183, -0.0820906185795273] |

## Drop-outlier sensitivity

| exposure   |   n |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_p |   raw_iqr_q1 |   raw_iqr_q4 |   raw_iqr_compression_pct |
|:-----------|----:|------------------:|------------------------:|---------:|-----------:|-------------:|-------------:|--------------------------:|
| TCI 2024   | 135 |           -0.1849 |                  0.0192 |  -0.6037 |     0.0000 |       5.4750 |       1.9000 |                   65.2968 |
| ΔTCI       | 134 |            0.0879 |                  0.2133 |  -0.4689 |     0.0005 |       3.6500 |       3.2250 |                   11.6438 |

Dropping 06019003401 makes the TCI interaction less negative (|θ3| smaller) but makes γ1 more negative. The outlier contributes to the interaction but does not create the variance-compression signal. The ΔTCI interaction remains null.


## Population-weighted sensitivity

WLS weights are PLACES 2020 Census tract population, normalized to mean 1; the location-scale likelihood uses the same analytic weights.

| exposure   |   n | converged   |   ols_interaction |   ols_interaction_p_hc3 |   gamma1 |   gamma1_se |   gamma1_p |   gamma1_boot_lo |   gamma1_boot_hi |   gamma1_boot_n_ok |
|:-----------|----:|:------------|------------------:|------------------------:|---------:|------------:|-----------:|-----------------:|-----------------:|-------------------:|
| TCI 2024   | 136 | True        |           -0.2578 |                  0.0002 |  -0.4649 |      0.1159 |     0.0001 |          -0.8650 |          -0.2413 |               2000 |
| ΔTCI       | 135 | True        |           -0.0137 |                  0.8236 |  -0.2662 |      0.1276 |     0.0369 |          -0.7639 |           0.1174 |               2000 |

Population weighting strengthens the level-TCI interaction and leaves the ΔTCI interaction null; ΔTCI variance-bootstrap interval still crosses zero.


## Four tract archetypes

| role                                          |       geoid | name               |   tci_z_2024 | tci_quartile   |   delta_tci_z |   poverty_2020 |   poverty_2024 |   poverty_change_pp |   poverty_count_change_pct |   checkup |   checkup_ci_low |   checkup_ci_high |   pred_pp |   resid_pp | predicted_inside_places_ci   |   uninsured_2024 |   commute_2024 |   edu_lt_hs_pct |   lpa_2024 |   stratum_iqr |
|:----------------------------------------------|------------:|:-------------------|-------------:|:---------------|--------------:|---------------:|---------------:|--------------------:|---------------------------:|----------:|-----------------:|------------------:|----------:|-----------:|:-----------------------------|-----------------:|---------------:|----------------:|-----------:|--------------:|
| a. Low friction / wide dispersion             | 06019004301 | Census Tract 43.01 |      -1.5191 | Q1             |        0.1119 |         1.9000 |         5.9000 |              4.0000 |                   207.2289 |   79.7000 |          76.8000 |           82.6000 |   75.3490 |     4.3510 | False                        |           2.3000 |        19.3000 |          4.4118 |    19.0000 |        5.4750 |
| b. High friction / compressed outcomes        | 06019000400 | Census Tract 4     |       2.1345 | Q4             |        0.2830 |        49.5000 |        41.4000 |             -8.1000 |                   -18.5490 |   67.5000 |          63.5000 |           71.7000 |   68.5530 |    -1.0530 | True                         |          14.1000 |        25.1000 |         40.6284 |    47.3000 |        1.9750 |
| c. Falling poverty + rising ΔTCI              | 06019003401 | Census Tract 34.01 |       3.6068 | Q4             |        3.1730 |        38.4000 |        29.6000 |             -8.8000 |                     2.0171 |   71.2000 |          67.6000 |           75.0000 |   68.6186 |     2.5814 | True                         |          17.2000 |        35.4000 |         28.8585 |    42.3000 |        1.9750 |
| d. High friction + candidate positive deviant | 06019002903 | Census Tract 29.03 |       2.5062 | Q4             |        1.6649 |        46.5000 |        31.4000 |            -15.1000 |                   -35.2064 |   70.6000 |          66.9000 |           74.2000 |   68.6529 |     1.9471 | True                         |           5.0000 |        38.3000 |         24.6303 |    38.6000 |        1.9750 |

Archetype (a) stratum IQR = Q1 TCI IQR; (b)–(d) stratum IQR = Q4 TCI IQR. Tracts c and d overlap the high-friction stratum and show positive residuals, but the mean-model predictions for b, c, and d lie inside the PLACES observed-checkup 95% CIs. Residual-to-SE ratios (SE approximated as CI width / 3.92) are +2.94 for a, −.50 for b, +1.37 for c, and +1.05 for d. The residuals are therefore small relative to the observed-estimate uncertainty and are only candidate positive deviants, not case-selection evidence. The PLACES CI is not a prediction interval for the mean model.


## CDPH county-level non-modeled prenatal care check

|   early prenatal care % |   Rate Lower Confidence Interval |   Rate Upper Confidence Interval | period    | Data Source                            |
|------------------------:|---------------------------------:|---------------------------------:|:----------|:---------------------------------------|
|                 84.3000 |                          83.4000 |                          85.2000 | 2021-2023 | California Department of Public Health |
|                 86.1000 |                          85.2000 |                          87.0000 | 2020-2022 | California Department of Public Health |
|                 86.5000 |                          85.6000 |                          87.4000 | 2019-2021 | California Department of Public Health |
|                 85.9000 |                          85.0000 |                          86.8000 | 2018-2020 | California Department of Public Health |
|                 88.0000 |                          86.5000 |                          89.5000 | 2015-2017 | California Department of Public Health |
|                 87.9000 |                          86.4000 |                          89.4000 | 2014-2016 | California Department of Public Health |
|                 88.0000 |                          86.5000 |                          89.4000 | 2013-2015 | California Department of Public Health |
|                 84.0000 |                         nan      |                         nan      | 2012      | California Department of Public Health |

CDPH education gradient, 2020-2022 (county):

| Breakout Subcategory   |   Breakout Rate Value |   Breakout Rate Lower Confidence Interval |   Breakout Rate Upper Confidence Interval |
|:-----------------------|----------------------:|------------------------------------------:|------------------------------------------:|
| College Graduate       |               93.4000 |                                   92.8000 |                                   93.9000 |
| High School Graduate   |               84.3000 |                                   83.7000 |                                   85.0000 |
| Less than High School  |               78.7000 |                                   77.7000 |                                   79.7000 |
| Some College           |               87.6000 |                                   87.0000 |                                   88.2000 |

The CDPH series is county-level (not tract-level) and therefore cannot test tract variance compression; it is reported as a non-modeled administrative benchmark and a data-availability limitation.

