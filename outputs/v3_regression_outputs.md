# Version 3 regression and diagnostic outputs

Date: 2026-12-19. Unit: census tract (2020 boundaries). Outcomes are 
standardized within each analysis scope and oriented so higher is better; 
the intent proxy I is standardized inverse PLACES leisure-time physical inactivity. 
`SE = mean PLACES 95% CI width / 3.92` is a diagnostic approximation, not a formal 
posterior variance. BP and Levene tests after adjustment use leverage-adjusted 
residuals e_i / sqrt(1 - h_ii). County FE models drop Sierra County (one tract) 
because its single tract has leverage 1. BFGS precision-loss solutions with gradient 
norm < 1e-3 are marked with a dagger and are not interpreted as variance-compression evidence.

## 1. Analysis scope

| Scope | n tracts | Counties | Implied SE |
|---|---|---|---|
| Fresno city | 136 | 1 | 1.888 |
| Central Valley | 1582 | 20 | 1.945 |

### Descriptive statistics
| Scope | Measure | n | Mean (SD) |
|---|---|---|---|
| Fresno city | PLACES routine checkup (%) | 136 | 70.95 (3.07) |
| Fresno city | PLACES leisure-time physical inactivity (%) | 136 | 32.17 (9.07) |
| Fresno city | CalEnviroScreen low birth weight (%) | 135 | 6.66 (1.81) |
| Fresno city | ACS mean commute time (minutes) | 136 | 22.36 (3.94) |
| Fresno city | ACS poverty rate (%) | 136 | 20.74 (12.99) |
| Fresno city | ACS uninsured rate (%) | 136 | 6.46 (3.88) |
| Fresno city | 2020-anchored TCI 2024 (z-sum) | 136 | -0.36 (1.91) |
| Fresno city | ΔTCI 2020→2024 (anchored z-sum) | 135 | -0.35 (1.63) |
| Fresno city | PLACES checkup 95% CI width (pp) | 136 | 7.40 (0.61) |
| Central Valley | PLACES routine checkup (%) | 1582 | 70.63 (3.32) |
| Central Valley | PLACES leisure-time physical inactivity (%) | 1582 | 28.04 (8.54) |
| Central Valley | CalEnviroScreen low birth weight (%) | 1568 | 5.72 (1.67) |
| Central Valley | ACS mean commute time (minutes) | 1573 | 26.52 (7.00) |
| Central Valley | ACS poverty rate (%) | 1575 | 16.13 (10.79) |
| Central Valley | ACS uninsured rate (%) | 1575 | 6.52 (4.33) |
| Central Valley | 2020-anchored TCI 2024 (z-sum) | 1573 | -0.16 (1.78) |
| Central Valley | ΔTCI 2020→2024 (anchored z-sum) | 1572 | -0.16 (1.36) |
| Central Valley | PLACES checkup 95% CI width (pp) | 1582 | 7.62 (0.81) |

### 2020 anchor means (SD) used to standardize components
| Scope | Component | n | Mean | SD (ddof=0) |
|---|---|---|---|---|
| Fresno city | commute_time | 135 | 21.97 | 3.62 |
| Fresno city | poverty_rate | 136 | 23.65 | 14.57 |
| Fresno city | uninsured_rate | 136 | 7.53 | 4.04 |
| Central Valley | commute_time | 1573 | 26.65 | 7.44 |
| Central Valley | poverty_rate | 1575 | 17.40 | 12.06 |
| Central Valley | uninsured_rate | 1575 | 6.70 | 4.32 |

## 2. PLACES MRP interval-width-to-dispersion diagnostic

| Scope | Quartile | n | Mean checkup (%) | Observed SD | Mean CI width | Implied SE | SE/SD | SE > SD | Adjusted residual SD (pp) |
|---|---|---|---|---|---|---|---|---|---|
| Fresno city | All | 136 | 70.95 | 3.072 | 7.40 | 1.888 | 0.61 | No | — |
| Fresno city | Q1 | 34 | 73.64 | 3.440 | 6.88 | 1.755 | 0.51 | No | 1.088 |
| Fresno city | Q2 | 34 | 71.08 | 2.345 | 7.39 | 1.884 | 0.80 | No | 0.880 |
| Fresno city | Q3 | 34 | 70.03 | 2.553 | 7.58 | 1.933 | 0.76 | No | 1.216 |
| Fresno city | Q4 | 34 | 69.06 | 1.667 | 7.76 | 1.981 | 1.19 | Yes | 1.010 |
| Central Valley | All | 1582 | 70.63 | 3.322 | 7.62 | 1.945 | 0.59 | No | — |
| Central Valley | Q1 | 394 | 72.40 | 3.340 | 7.24 | 1.848 | 0.55 | No | 1.222 |
| Central Valley | Q2 | 393 | 71.39 | 2.723 | 7.43 | 1.896 | 0.70 | No | 1.048 |
| Central Valley | Q3 | 393 | 70.11 | 2.859 | 7.74 | 1.974 | 0.69 | No | 1.068 |
| Central Valley | Q4 | 393 | 68.84 | 2.841 | 8.04 | 2.051 | 0.72 | No | 1.102 |

Adjusted residual SD is the leverage-adjusted residual SD after ACS demographics (Fresno city) or demographics + county FE (Central Valley), converted to raw checkup percentage points by multiplying by the scope's raw checkup SD (Fresno city 3.072; Central Valley 3.322). The All rows omit this statistic because the CV adjusted model has fewer complete tracts than the raw checkup distribution (n = 1,572 versus 1,582); the city adjusted and raw samples both have n = 136. The overall adjusted residual SD is 1.047 pp in Fresno city and 1.111 pp in the Central Valley. This compares a post-composition residual dispersion with a marginal interval-derived scale and is descriptive, not a formal variance decomposition.

### County-level precision (appendix table)

| County | n | County poverty (%) | Checkup SD | Implied SE | SE/SD | SE > SD |
|---|---|---|---|---|---|---|
| Butte | 54 | 18.3 | 3.583 | 1.942 | 0.542 | No |
| Colusa | 6 | 10.8 | 1.858 | 2.177 | 1.172 | Yes |
| Fresno | 225 | 18.7 | 3.244 | 1.894 | 0.584 | No |
| Glenn | 8 | 12.4 | 1.284 | 2.092 | 1.629 | Yes |
| Kern | 236 | 19.0 | 3.687 | 1.922 | 0.521 | No |
| Kings | 31 | 16.8 | 3.182 | 2.257 | 0.709 | No |
| Lassen | 9 | 13.7 | 5.270 | 2.126 | 0.403 | No |
| Madera | 34 | 19.9 | 4.336 | 2.162 | 0.499 | No |
| Merced | 63 | 18.4 | 1.937 | 2.194 | 1.133 | Yes |
| Plumas | 7 | 10.7 | 2.986 | 1.789 | 0.599 | No |
| Sacramento | 363 | 12.6 | 3.001 | 1.789 | 0.596 | No |
| San Joaquin | 174 | 12.6 | 2.780 | 1.908 | 0.686 | No |
| Shasta | 50 | 13.0 | 2.209 | 1.827 | 0.827 | No |
| Sierra | 1 | 12.3 | — | 1.837 | — | No |
| Stanislaus | 112 | 13.1 | 2.484 | 2.008 | 0.808 | No |
| Sutter | 21 | 14.8 | 1.948 | 2.183 | 1.121 | Yes |
| Tehama | 14 | 15.4 | 2.033 | 2.041 | 1.004 | Yes |
| Tulare | 102 | 17.8 | 2.753 | 2.219 | 0.806 | No |
| Yolo | 53 | 16.3 | 2.625 | 2.053 | 0.782 | No |
| Yuba | 19 | 15.3 | 3.773 | 2.072 | 0.549 | No |

### County precision finite-sample audit

| County | n | Checkup SD | Implied SE | SE/SD | Chi-square 95% CI for SD | One-sided p (SD < SE) | Bootstrap 95% CI for SD | SE in chi CI |
|---|---|---|---|---|---|---|---|---|
| Butte | 54 | 3.583 | 1.942 | 0.542 | 3.012 to 4.423 | 1.000 | 2.840 to 4.192 | No |
| Colusa | 6 | 1.858 | 2.177 | 1.172 | 1.160 to 4.557 | 0.398 | 0.653 to 2.348 | Yes |
| Fresno | 225 | 3.244 | 1.894 | 0.584 | 2.970 to 3.575 | 1.000 | 2.931 to 3.537 | No |
| Glenn | 8 | 1.284 | 2.092 | 1.629 | 0.849 to 2.613 | 0.084 | 0.622 to 1.669 | Yes |
| Kern | 236 | 3.687 | 1.922 | 0.521 | 3.382 to 4.054 | 1.000 | 3.260 to 4.084 | No |
| Kings | 31 | 3.182 | 2.257 | 0.709 | 2.543 to 4.254 | 0.999 | 2.039 to 3.976 | No |
| Lassen | 9 | 5.270 | 2.126 | 0.403 | 3.559 to 10.095 | 1.000 | 1.546 to 7.663 | No |
| Madera | 34 | 4.336 | 2.162 | 0.499 | 3.497 to 5.708 | 1.000 | 3.385 to 5.009 | No |
| Merced | 63 | 1.937 | 2.194 | 1.133 | 1.648 to 2.350 | 0.102 | 1.583 to 2.233 | Yes |
| Plumas | 7 | 2.986 | 1.789 | 0.599 | 1.924 to 6.575 | 0.990 | 1.107 to 3.735 | No |
| Sacramento | 363 | 3.001 | 1.789 | 0.596 | 2.797 to 3.236 | 1.000 | 2.724 to 3.280 | No |
| San Joaquin | 174 | 2.780 | 1.908 | 0.686 | 2.515 to 3.107 | 1.000 | 2.366 to 3.216 | No |
| Shasta | 50 | 2.209 | 1.827 | 0.827 | 1.845 to 2.753 | 0.981 | 1.879 to 2.483 | No |
| Stanislaus | 112 | 2.484 | 2.008 | 0.808 | 2.195 to 2.860 | 1.000 | 2.148 to 2.781 | No |
| Sutter | 21 | 1.948 | 2.183 | 1.121 | 1.490 to 2.813 | 0.279 | 1.173 to 2.533 | Yes |
| Tehama | 14 | 2.033 | 2.041 | 1.004 | 1.474 to 3.276 | 0.545 | 1.145 to 2.701 | Yes |
| Tulare | 102 | 2.753 | 2.219 | 0.806 | 2.420 to 3.193 | 1.000 | 2.303 to 3.190 | No |
| Yolo | 53 | 2.625 | 2.053 | 0.782 | 2.203 to 3.248 | 0.997 | 1.952 to 3.284 | No |
| Yuba | 19 | 3.773 | 2.072 | 0.549 | 2.851 to 5.580 | 1.000 | 2.047 to 5.124 | No |

Flagged counties: Colusa, Glenn, Merced, Sutter, Tehama. The chi-square 95% CI for SD contains the implied SE in 5 of 5 flagged counties; one-sided p ranges 0.084 to 0.545. Flagged counties average 22.4 tracts (median 14) versus 104.9 (median 53.5) in the other 14 multi-tract counties. Mean population per tract is 4233 in flagged counties and 4191 in unflagged counties. Spearman tract-count vs SE/SD ratio rho = -0.29 (p = 0.232).

The logit association of the SE>SD flag with log tract count is coef = -1.135 (p = 0.064). These checks treat the across-tract outcome as approximately normal and quantify finite-sample uncertainty in the observed SD; they are a diagnostic screen, not a formal MRP variance test.

### City Q4 finite-sample audit
| Scope | Quartile | n | Checkup SD | Implied SE | SE/SD | Chi-square 95% CI for SD | One-sided p (SD < SE) | Bootstrap 95% CI for SD |
|---|---|---|---|---|---|---|---|---|
| Fresno city | Q4 | 34 | 1.667 | 1.981 | 1.19 | 1.345 to 2.195 | 0.108 | 1.076 to 2.268 |

The city Q4 chi-square interval and bootstrap interval both contain the implied SE. The Q4 flag is a descriptive interval-width screen, not a formal test of a latent population SD.

MRP interval-width correlations:

| Scope | Width vs checkup | Width vs TCI | LPA width vs LPA | LPA width vs TCI |
|---|---|---|---|---|
| Fresno city | -0.974 | 0.550 | 0.922 | 0.643 |
| Central Valley | -0.760 | 0.400 | 0.892 | 0.586 |

## 3. Demographic-composition variance shares

| Outcome | City n | City R2 | City CV R2 | CV n | CV demographic R2 | CV CV R2 | CV county FE R2 | CV combined R2 |
|---|---|---|---|---|---|---|---|---|
| PLACES routine checkup | 136 | 0.902 | 0.863 | 1582 | 0.798 | 0.794 | 0.155 | 0.886 |
| PLACES dental visit | 136 | 0.901 | 0.867 | 1582 | 0.824 | 0.820 | 0.133 | 0.834 |
| PLACES colorectal screening | 136 | 0.901 | 0.875 | 1582 | 0.850 | 0.847 | 0.205 | 0.860 |
| PLACES leisure-time physical inactivity (LPA) | 136 | 0.937 | 0.914 | 1582 | 0.862 | 0.859 | 0.299 | 0.894 |
| CalEnviroScreen low birth weight | 135 | 0.369 | 0.104 | 1568 | 0.182 | 0.167 | 0.061 | 0.225 |
| CalEnviroScreen asthma ED rate | 136 | 0.701 | 0.592 | 1579 | 0.290 | 0.276 | 0.258 | 0.485 |
| CalEnviroScreen CVD ED rate | 136 | 0.617 | 0.532 | 1581 | 0.249 | 0.238 | 0.226 | 0.433 |
| TCI 2024 (standardized) | 136 | 0.514 | 0.386 | 1573 | 0.449 | 0.437 | 0.105 | 0.480 |
| ΔTCI 2020→2024 (standardized) | 135 | 0.068 | -0.278 | 1572 | 0.016 | -0.004 | 0.025 | 0.041 |

CV county-FE and combined R2 use n = 1,581 or fewer after dropping Sierra County; the demographic-only CV R2 uses all available tracts. 

### Intent-proxy VIF diagnostics
| Model | n | VIF(I) | VIF(E) | VIF(I x E) |
|---|---|---|---|---|
| City checkup, TCI, demographics | 136 | 17.58 | 2.35 | 1.55 |
| City checkup, ΔTCI, demographics | 135 | 16.10 | 1.07 | 1.08 |
| City LBW, TCI, demographics | 135 | 18.03 | 2.36 | 1.55 |
| City LBW, ΔTCI, demographics | 134 | 16.44 | 1.05 | 1.08 |
| CV checkup, TCI, demographics | 1573 | 8.35 | 2.03 | 1.56 |
| CV checkup, TCI, demographics + county FE | 1572 | 11.83 | 2.27 | 1.65 |
| CV checkup, ΔTCI, demographics + county FE | 1571 | 9.69 | 1.09 | 1.07 |
| CV LBW, TCI, demographics | 1568 | 8.35 | 2.03 | 1.57 |
| CV LBW, TCI, demographics + county FE | 1567 | 11.82 | 2.27 | 1.66 |
| CV LBW, ΔTCI, demographics | 1567 | 7.45 | 1.06 | 1.05 |
| CV LBW, ΔTCI, demographics + county FE | 1566 | 9.69 | 1.09 | 1.07 |

VIF(I) is computed from the full OLS design matrix, including county indicators when present. The intent proxy is PLACES MRP and composition-loaded: LPA demographic R2 is .937 in Fresno city (residual variance 6.3%), .862 in the CV with demographics alone (13.8%), and .894 in the CV with demographics plus county FE (10.6%). These diagnostics are descriptive.

## 4. Adjusted models

### Checkup
| Model | n | theta (SE; p) | BP p | Levene p | Residual SD Q1 to Q4 | gamma1 (p) |
|---|---|---|---|---|---|---|
| City checkup, TCI, demographics | 136 | 0.008 (0.039; 0.833) | 0.940 | 0.677 | 0.354 to 0.329 | 0.051 (0.769)† |
| City checkup, TCI, demographics, no campus | 135 | 0.008 (0.039; 0.843) | 0.976 | 0.640 | 0.357 to 0.327 | 0.025 (0.890) |
| City checkup, ΔTCI, demographics | 135 | 0.031 (0.033; 0.344) | 0.553 | 0.533 | 0.377 to 0.364 | -0.185 (0.234)† |
| CV checkup, TCI, demographics | 1573 | 0.047 (0.014; < .001) | 0.629 | 0.305 | 0.445 to 0.436 | 0.015 (0.667)† |
| CV checkup, TCI, demographics + county poverty | 1573 | 0.040 (0.014; 0.003) | 0.375 | 0.487 | 0.431 to 0.429 | 0.030 (0.401) |
| CV checkup, TCI, demographics + county FE | 1572 | 0.028 (0.012; 0.016) | 0.309 | 0.146 | 0.368 to 0.332 | -0.038 (0.262)† |
| CV checkup, TCI, demographics + county FE, no campus | 1571 | 0.028 (0.012; 0.016) | 0.316 | 0.149 | 0.368 to 0.332 | -0.038 (0.269)† |
| CV checkup, ΔTCI, demographics + county FE | 1571 | 0.010 (0.010; 0.291) | 0.485 | 0.752 | 0.333 to 0.332 | 0.029 (0.415) |

### Low birth weight
| Model | n | theta (SE; p) | BP p | Levene p | Residual SD Q1 to Q4 | gamma1 (p) |
|---|---|---|---|---|---|---|
| City LBW, TCI, demographics | 135 | -0.269 (0.107; 0.012) | 0.377 | 0.275 | 0.872 to 0.773 | -0.099 (0.409)† |
| City LBW, TCI, demographics, no campus | 135 | -0.269 (0.107; 0.012) | 0.377 | 0.275 | 0.872 to 0.773 | -0.099 (0.409)† |
| CV LBW, TCI, demographics | 1568 | -0.062 (0.025; 0.012) | 0.290 | 0.763 | 0.859 to 0.925 | 0.049 (0.181) |
| CV LBW, TCI, demographics + county poverty | 1568 | -0.059 (0.025; 0.017) | 0.260 | 0.729 | 0.859 to 0.926 | 0.051 (0.158) |
| CV LBW, TCI, demographics + county FE | 1567 | -0.083 (0.025; < .001) | 0.468 | 0.727 | 0.860 to 0.898 | 0.034 (0.354) |
| CV LBW, TCI, demographics + county FE, no campus | 1567 | -0.083 (0.025; < .001) | 0.468 | 0.727 | 0.860 to 0.898 | 0.034 (0.354) |
| CV LBW, ΔTCI, demographics | 1567 | -0.042 (0.026; 0.102) | 0.558 | 0.900 | 0.925 to 0.927 | 0.026 (0.452) |
| CV LBW, ΔTCI, demographics + county FE | 1566 | -0.036 (0.025; 0.159) | 0.726 | 0.775 | 0.909 to 0.911 | 0.015 (0.666) |

### LBW proxy-composition sensitivity
| Model | n | theta (SE; p) | HC3 95% CI | BP p | Levene p | gamma1 (p) | VIF(I) | VIF(E) | VIF(I x E) |
|---|---|---|---|---|---|---|---|---|---|
| City LBW, residualized I, demographics | 135 | -0.093 (0.350; 0.789) | [-0.778, 0.592] | 0.685 | 0.327 | -0.056 (0.667)† | 1.19 | 2.23 | 1.18 |
| City LBW, demographic x exposure | 135 | 0.021 (0.585; 0.972) | [-1.126, 1.167] | 0.707 | 0.388 | -0.095 (0.532)† | 20.96 | 1087.40 | 20.08 |
| CV LBW, residualized I, demographics + county FE | 1567 | -0.034 (0.063; 0.590) | [-0.157, 0.089] | 0.434 | 0.732 | 0.037 (0.314) | 1.75 | 2.20 | 1.28 |
| CV LBW, demographic x exposure + county FE | 1567 | -0.044 (0.065; 0.503) | [-0.172, 0.084] | 0.326 | 0.600 | 0.040 (0.273)† | 13.42 | 520.60 | 10.07 |

Residualized-I rows replace `I_z` with the residual from a linear fit on the 12 ACS demographic shares (not re-standardized; the CV model includes county FE); demographic-by-exposure rows add 12 demographic-share x exposure interactions to the original model. These are sensitivity diagnostics: they test whether adjusted LBW attenuation is residual intent or demographic exposure heterogeneity. The X-by-E rows are highly collinear (VIF(E) = 1,087 in the city and 521 in the CV); the residualized-I rows have low VIF(I) (1.19 city, 1.75 CV). Their 95% CIs include the baseline point estimates, so they show inability to isolate residual-intent attenuation, not its absence.

### Physical-access sensitivity
| Model | n | theta (SE; p) | BP p | Levene p | gamma1 (p) |
|---|---|---|---|---|---|
| City checkup, Transit supply friction, demographics | 136 | -0.045 (0.046; 0.330) | 0.982 | 0.823 | 0.020 (0.870)† |
| City LBW, Transit supply friction, demographics | 135 | 0.131 (0.176; 0.457) | 0.740 | 0.357 | 0.026 (0.828)† |
| City checkup, Median headway friction, demographics | 123 | 0.032 (0.040; 0.426) | 0.292 | 0.426 | -0.058 (0.721) |
| City LBW, Median headway friction, demographics | 122 | 0.163 (0.093; 0.081) | 0.170 | 0.391 | -0.189 (0.287)† |
| City checkup, Physical-access TCI, demographics | 136 | -0.020 (0.043; 0.648) | 0.511 | 0.571 | 0.126 (0.370)† |
| City LBW, Physical-access TCI, demographics | 135 | -0.079 (0.105; 0.453) | 0.624 | 0.995 | 0.063 (0.631)† |

### Campus-outlier sensitivity
| Model | n | theta (SE; p) | BP p | Levene p | gamma1 (p) |
|---|---|---|---|---|---|
| City checkup, TCI, demographics | 136 | 0.008 (0.039; 0.833) | 0.940 | 0.677 | 0.051 (0.769)† |
| City checkup, TCI, demographics, no campus | 135 | 0.008 (0.039; 0.843) | 0.976 | 0.640 | 0.025 (0.890) |
| City checkup, Transit supply friction, demographics | 136 | -0.045 (0.046; 0.330) | 0.982 | 0.823 | 0.020 (0.870)† |
| City checkup, Transit supply friction, demographics, no campus | 135 | -0.048 (0.045; 0.286) | 0.991 | 0.825 | 0.021 (0.866)† |
| City LBW, TCI, demographics | 135 | -0.269 (0.107; 0.012) | 0.377 | 0.275 | -0.099 (0.409)† |
| City LBW, TCI, demographics, no campus | 135 | -0.269 (0.107; 0.012) | 0.377 | 0.275 | -0.099 (0.409)† |
| CV checkup, TCI, demographics + county FE | 1572 | 0.028 (0.012; 0.016) | 0.309 | 0.146 | -0.038 (0.262)† |
| CV checkup, TCI, demographics + county FE, no campus | 1571 | 0.028 (0.012; 0.016) | 0.316 | 0.149 | -0.038 (0.269)† |
| CV LBW, TCI, demographics + county FE | 1567 | -0.083 (0.025; < .001) | 0.468 | 0.727 | 0.034 (0.354) |
| CV LBW, TCI, demographics + county FE, no campus | 1567 | -0.083 (0.025; < .001) | 0.468 | 0.727 | 0.034 (0.354) |

### Central Valley outcomes (appendix)
| Model | n | theta (SE; p) | BP p | Levene p | gamma1 (p) |
|---|---|---|---|---|---|
| CV checkup, TCI, demographics | 1573 | 0.047 (0.014; < .001) | 0.629 | 0.305 | 0.015 (0.667)† |
| CV checkup, TCI, demographics + county FE | 1572 | 0.028 (0.012; 0.016) | 0.309 | 0.146 | -0.038 (0.262)† |
| CV LBW, TCI, demographics | 1568 | -0.062 (0.025; 0.012) | 0.290 | 0.763 | 0.049 (0.181) |
| CV LBW, TCI, demographics + county FE | 1567 | -0.083 (0.025; < .001) | 0.468 | 0.727 | 0.034 (0.354) |
| CV dental, TCI, demographics | 1573 | 0.009 (0.007; 0.219) | < .001 | < .001 | 0.235 (< .001)† |
| CV dental, TCI, demographics + county FE | 1572 | -0.012 (0.007; 0.088) | < .001 | < .001 | 0.243 (< .001)† |
| CV colorectal, TCI, demographics | 1573 | 0.030 (0.011; 0.005) | 0.317 | 0.229 | 0.041 (0.252)† |
| CV colorectal, TCI, demographics + county FE | 1572 | 0.015 (0.010; 0.145) | 0.846 | 0.581 | -0.006 (0.873) |
| CV asthma, TCI, demographics | 1570 | -0.006 (0.028; 0.819) | < .001 | < .001 | 0.181 (< .001)† |
| CV asthma, TCI, demographics + county FE | 1569 | -0.011 (0.024; 0.651) | 0.031 | 0.142 | 0.082 (0.014)† |
| CV CVD, TCI, demographics | 1572 | -0.009 (0.025; 0.709) | 0.012 | < .001 | 0.128 (< .001)† |
| CV CVD, TCI, demographics + county FE | 1571 | -0.002 (0.023; 0.915) | 0.047 | < .001 | 0.129 (0.001)† |

### Unadjusted city and CV models (record completeness)
| Model | n | theta (SE; p) | BP p | Levene p | gamma1 (p) |
|---|---|---|---|---|---|
| City checkup, TCI, unadjusted | 136 | -0.206 (0.077; 0.007) | 0.028 | 0.051 | -0.577 (< .001) |
| City checkup, ΔTCI, unadjusted | 135 | 0.055 (0.073; 0.455) | 0.081 | 0.192 | -0.376 (0.002) |
| City LBW, TCI, unadjusted | 135 | -0.226 (0.090; 0.012) | 0.639 | 0.725 | 0.072 (0.556) |
| City LBW, ΔTCI, unadjusted | 134 | -0.091 (0.071; 0.203) | 0.383 | 0.781 | 0.246 (0.084) |
| CV checkup, TCI, unadjusted | 1573 | -0.006 (0.022; 0.770) | < .001 | < .001 | -0.158 (< .001)† |
| CV checkup, ΔTCI, unadjusted | 1572 | 0.051 (0.022; 0.018) | 0.275 | 0.728 | -0.053 (0.133) |
| CV LBW, TCI, unadjusted | 1568 | -0.101 (0.022; < .001) | 0.028 | 0.122 | 0.100 (0.006)† |
| CV LBW, ΔTCI, unadjusted | 1567 | -0.032 (0.027; 0.235) | 0.364 | 0.777 | 0.038 (0.261) |
| City checkup, Transit supply friction, unadjusted | 136 | 0.036 (0.066; 0.585) | 0.249 | 0.117 | -0.296 (0.011) |
| City LBW, Transit supply friction, unadjusted | 135 | 0.102 (0.151; 0.498) | 0.634 | 0.142 | -0.097 (0.307) |
| City checkup, Median headway friction, unadjusted | 123 | 0.057 (0.089; 0.520) | 0.157 | 0.198 | -0.239 (0.057) |
| City LBW, Median headway friction, unadjusted | 122 | 0.112 (0.105; 0.287) | 0.006 | 0.150 | -0.448 (< .001) |
| City checkup, Physical-access TCI, unadjusted | 136 | -0.225 (0.075; 0.003) | 0.508 | 0.161 | -0.192 (0.169) |
| City LBW, Physical-access TCI, unadjusted | 135 | -0.094 (0.081; 0.249) | 0.559 | 0.739 | 0.127 (0.346) |

### Central Valley and Fresno city spatial-error mean-model sensitivity
| Model | n | theta (SE; p) | lambda (SE; p) | Residual Moran I (p) | Mean neighbors | Components / islands |
|---|---|---|---|---|---|---|
| City LBW, TCI, demographics | 135 | -0.269 (0.081; < .001) | -0.012 (0.148; 0.934) | 0.000 (0.422) | 6.19 | 1 / 0 |
| CV LBW, TCI, unadjusted | 1568 | -0.112 (0.023; < .001) | 0.340 (0.036; < .001) | -0.022 (0.072) | 6.21 | 1 / 0 |
| CV LBW, TCI, demographics | 1568 | -0.073 (0.025; 0.003) | 0.169 (0.040; < .001) | -0.007 (0.328) | 6.21 | 1 / 0 |
| CV LBW, TCI, demographics + county FE | 1567 | -0.085 (0.025; < .001) | 0.059 (0.042; 0.162) | -0.001 (0.474) | 6.21 | 1 / 0 |
| CV LBW, ΔTCI, demographics | 1567 | -0.042 (0.023; 0.074) | 0.155 (0.040; < .001) | -0.006 (0.362) | 6.21 | 1 / 0 |
| CV LBW, ΔTCI, demographics + county FE | 1566 | -0.036 (0.023; 0.117) | 0.050 (0.042; 0.236) | -0.001 (0.491) | 6.21 | 1 / 0 |
| CV checkup, TCI, unadjusted | 1573 | -0.049 (0.017; 0.005) | 0.721 (0.022; < .001) | -0.032 (0.024) | 6.24 | 1 / 0 |
| CV checkup, TCI, demographics | 1573 | 0.031 (0.010; 0.002) | 0.680 (0.024; < .001) | -0.067 (0.001) | 6.24 | 1 / 0 |
| CV checkup, TCI, demographics + county FE | 1572 | 0.028 (0.009; 0.003) | 0.271 (0.037; < .001) | -0.008 (0.323) | 6.24 | 1 / 0 |

Spatial-error models use Queen contiguity weights, row-standardized, and `spreg.ML_Error`. The analysis frame is reordered to the exact weight-matrix id order before fitting. Model SEs are classical homoskedastic ML SEs, not HC3 robust SEs. Lambda is the spatial-error autoregressive parameter; theta is the intent x exposure interaction; residual Moran I is computed on the spatially whitened ML_Error innovation (`e_filtered`, not the unfiltered `u`) with 999 permutations. These are mean-model sensitivities, not spatial variance tests.

### Alternative weights and spatial-lag checks (CV county FE)
| Model | Spatial model | Weights | n | theta (SE; p) | Spatial parameter (SE; p) | Residual Moran I (p) |
|---|---|---|---|---|---|---|
| CV LBW, TCI, demographics + county FE | ML_Lag | queen_lag | 1567 | -0.083 (0.024; < .001) | ρ = 0.113 (0.038; 0.003) | -0.025 (0.043) |
| CV LBW, TCI, demographics + county FE | ML_Error | knn6_error | 1567 | -0.091 (0.025; < .001) | λ = 0.196 (0.042; < .001) | -0.002 (0.477) |
| CV LBW, TCI, demographics + county FE | ML_Error | knn10_error | 1567 | -0.090 (0.025; < .001) | λ = 0.231 (0.052; < .001) | -0.002 (0.482) |
| CV checkup, TCI, demographics + county FE | ML_Lag | queen_lag | 1572 | 0.025 (0.009; 0.006) | ρ = 0.158 (0.019; < .001) | 0.027 (0.031) |
| CV checkup, TCI, demographics + county FE | ML_Error | knn6_error | 1572 | 0.031 (0.009; < .001) | λ = 0.304 (0.039; < .001) | -0.006 (0.353) |
| CV checkup, TCI, demographics + county FE | ML_Error | knn10_error | 1572 | 0.031 (0.009; < .001) | λ = 0.427 (0.043; < .001) | -0.002 (0.452) |

Alternative specifications use row-standardized Queen contiguity for ML_Lag and row-standardized k-NN(6) or k-NN(10) for ML_Error; all models have one connected component and zero islands. Both outcomes preserve the county-FE sign across these specifications. The Queen ML_Lag LBW residual also retains weak directional dependence (Moran's I = -0.025, directional p_sim = .043; two-sided-equivalent .086), and the Queen ML_Lag checkup residual retains weak directional dependence (p = .031; two-sided-equivalent .062); the k-NN ML_Error rows are non-spatial. These p_sim values are directional one-sided pseudo-p values, not doubled two-sided tests. All SEs are classical ML (non-HC3).

## 5. GTFS physical-access summary

| Metric | Value |
|---|---|
| GTFS stops (total) | 1480 |
| Stops mapped inside Fresno city | 1466 |
| Stops outside city boundary | 14 |
| City tracts | 136 |
| Tracts with zero weekday departures | 13 |
| Tracts with median headway | 123 |
| Weekday departures, mean (SD) | 435.12 (345.01) |
| Departures per 1,000 population, mean (SD) | 106.92 (92.07) |
| Median stop headway (minutes), mean (SD) | 25.33 (8.05) |
| Median headway range | 10.28 to 60.00 |

Pairwise correlations among physical-access measures:

|                         |   commute_time |   departures_per_1000_pop |   transit_friction |   headway_friction |   tci_z |   tci_physical |
|:------------------------|---------------:|--------------------------:|-------------------:|-------------------:|--------:|---------------:|
| commute_time            |         1      |                   -0.0691 |             0.1312 |             0.087  |  0.5552 |         0.0634 |
| departures_per_1000_pop |        -0.0691 |                    1      |            -0.7595 |            -0.377  |  0.3038 |        -0.0273 |
| transit_friction        |         0.1312 |                   -0.7595 |             1      |             0.3627 | -0.2774 |         0.1686 |
| headway_friction        |         0.087  |                   -0.377  |             0.3627 |             1      | -0.0659 |        -0.0206 |
| tci_z                   |         0.5552 |                    0.3038 |            -0.2774 |            -0.0659 |  1      |         0.7193 |
| tci_physical            |         0.0634 |                   -0.0273 |             0.1686 |            -0.0206 |  0.7193 |         1      |

## 6. Overlap and campus audit

| Audit item | Value |
|---|---|
| City tracts found in CV extract | 136 |
| Max checkup difference | 0.0 |
| Max LPA difference | 0.0 |
| Max raw ACS component differences | {'commute_time': 0.0, 'poverty_rate': 0.0, 'uninsured_rate': 0.0} |
| Campus tract | 06019005408 |
| Campus tract % ages 18-24 | 83.03 |
| Campus tract checkup (%) | 63.1 |
| Campus tract LPA (%) | 24.7 |
| Campus tract LBW missing | True |
| City checkup demographic R2, full / no campus | 0.9016 / 0.8969 |
| City checkup demographic CV R2, full / no campus | 0.8635 / 0.8586 |

## Notes and limitations

- `SE = mean CI width / 3.92` is an interval-derived diagnostic; PLACES intervals are model-based and not conventional sampling errors.
- The interval-width ratio is a heuristic screen, not a formal resolution floor: shared county/state uncertainty cancels in cross-tract contrasts and empirical-Bayes shrinkage lowers observed dispersion. City Q4 and county `SE > SD` flags are finite-sample sensitive: chi-square SD intervals contain the implied SE for all five counties and city Q4 (one-sided p = .108). The flags are exploratory screens, not independent proof of a structural quirk.
- City and CV TCI anchors are scope-specific: each component is standardized to that scope's 2020 tract distribution. Raw ACS components match across extracts, but anchored TCI values differ across scopes.
- The GTFS feed is a 2026 weekday snapshot; it is not time-aligned with the 2020-2024 ACS panel or 2025 PLACES release.
- Sierra County has a single tract; county-FE models exclude it to avoid leverage = 1 and undefined residual-variance diagnostics.
- Central Valley and city spatial-error models use Queen contiguity weights, row-standardized, `spreg.ML_Error` classical (non-HC3) SEs, and apply to LBW/checkup mean models only; residual Moran I uses the spatially whitened ML_Error innovation `e_filtered` with 999 permutations. Alternative k-NN(6/10) ML_Error and Queen ML_Lag checks for CV county-FE models preserve the LBW and checkup signs; the lag parameter is rho, and they are also sensitivities, not spatial variance tests.
- Seven S2701 sentinel tracts occur in each 2020-2024 S2701 extract (same seven tracts) and lack commute, poverty, and uninsured values in both 2020 and 2024; they are excluded from TCI and ΔTCI. No values were imputed.
- The 2020 ACS 5-year vintage (2016-2020) carries COVID-era weighting and comparability caveats that affect the anchor and ΔTCI; interpret release-to-release differences accordingly.
- 2020 anchors are computed on the 1,582-tract analysis frame, excluding tract 06107004000 (present in CES and ACS but absent from PLACES): commute n = 1,573; poverty and uninsured n = 1,575. The seven sentinel tracts are excluded in both 2020 and 2024.
- City LBW p < .001 in the spatial-error row reflects classical ML SE .081 versus HC3 SE .107 for an unchanged point estimate; it is not evidence that spatial adjustment strengthens the estimate.
- Residual Moran p values in Table A3 are directional one-sided esda permutation p_sim values from 999 permutations (the smaller-tail pseudo-p; not doubled two-sided p-values); the statistic is computed on the ML_Error filtered innovation `e_filtered`. ML_Lag rows in the alternative-weights table use the lag innovation y - rho*Wy - X*beta, not e_filtered.
- LBW proxy-composition sensitivities residualize I on the 12 ACS demographic shares or add 12 demographic-share x exposure interactions. The residualized-intent and demographic-by-exposure rows do not retain a statistically significant negative interaction, and their CIs include the baseline point estimates; adjusted LBW attenuation should be read as attenuation in the MRP intent proxy, not a clean test of residual behavioral intent.
- Unadjusted city and CV model results are included in this markdown record and the JSON (`city_models` and `cv_models`); city robustness results remain in the v2 regression file.
