# Structural Friction and the Compression of Health Behavior: A Transaction Cost Model of Variance-Constrained Adherence

**Version 2.0 — theoretical/methods revision (19 December 2026)**  
**Author:** Grant A. Mendoza, MPH  
**Affiliation:** Central California Health Foundation, Fresno, California  
**Submission target:** *SSM – Population Health* (primary for theory/measurement); alternate: *Health & Place*  
**Keywords:** structural friction; transaction costs; administrative burden; fundamental cause theory; variance compression; multilevel regression and poststratification; demographic composition; Fresno; preventive care

> **Revision note.** This version supersedes the 6 April 2026 draft. It reframes the contribution as a theoretical and methods paper with an illustrative longitudinal Fresno pilot, removes causal and “proven” claims, makes the central question explicitly two-sided, reports corrections to the earlier pilot, and adds a demographic-composition diagnostic that substantially changes the empirical conclusion. The prior draft’s numerical interaction and interquartile-range pattern is reproducible, but the revised analysis shows that the unadjusted PLACES signal is largely indistinguishable from demographic composition and MRP poststratification architecture. A final verification pass distinguishes adjusted from unadjusted log-scale CVD tests, adds auxiliary log-squared residual slopes and trimmed CVD ΔTCI results, reports adjusted-model VIF(I), and relabels quartile dispersion as leverage-adjusted residual SD (e_i / √(1 − h_ii)). Detailed results are reported in the accompanying regression-output file; this manuscript reproduces the estimates needed for the argument.

## Abstract

Health behavior is shaped by structural conditions, yet theory rarely specifies whether constraints compress behavioral dispersion or shift its mean. We develop a transaction-cost account of structural friction from fundamental cause theory, administrative burden research, and friction-cost models. Structural friction is a descriptive label for external barriers that raise the cost of converting intent into action, not a new construct. The Interaction-Constrained Adherence Model (ICAM) specifies latent propensity and transaction-cost exposure, with β1, β2, β3 > 0 and threshold TC* = β1/β3. We distinguish slope attenuation from variance compression and explain why a negative interaction cannot establish compression.

We examine a two-sided question in an illustrative 2020–2024 Fresno pilot (136 census tracts): when exposure rises, does preventive behavior compress (structural ceiling) or stay flat/widen (sorting wedge)? We combine ACS estimates, PLACES 2025 MRP data, CalEnviroScreen 5.0, and county prenatal care. Exposure is a 2020-anchored transaction-cost index (TCI) of commute, poverty, and uninsurance; ΔTCI is its release difference. We fit interaction and variance models with component, demographic, PCA, population, spatial, measurement-error, boundary, and outlier checks.

The prior pilot’s 2024 interaction and quartile IQR reproduce; its “proven” compression, +5.06-SD outlier, 18% overlap, and 8.8% poverty-reduction claims do not. In the revised pilot, level TCI shows negative interaction and narrower checkup dispersion before adjustment; ΔTCI does not. That pattern does not survive the PLACES composition diagnostic: ACS 2023 demographic shares explain 90.2% of checkup variance, 93.7% of LPA variance, and 51.4% of TCI variance. After adjustment, the checkup interaction is null (θ3 = .008, p = .833) and residual variance is flat (BP p = .940; Levene p = .677). In the primary MLE decomposition, commute time has the largest negative variance slope, but uninsurance also has a negative slope and auxiliary log-squared checks reverse the component ranking; the poverty–uninsurance composite does not show a robust variance slope. Non-PLACES results are scale-dependent, and CVD’s raw widening is not robust. The apparent compression cannot be separated from PLACES MRP composition and demographic stratification. After adjustment, the pilot does not validate ICAM or adjudicate a structural ceiling versus a sorting wedge; it is an ecological illustration, not causal proof, and policy implications remain conditional.

## 1. Introduction

Fundamental cause theory argues that social conditions shape health outcomes because they govern access to resources that people can use to avoid risks and manage consequences (Link & Phelan, 1995; Phelan et al., 2010). This tradition explains durable socioeconomic gradients in mortality and morbidity, and it treats health behavior as one pathway through which advantage is translated into protection. It is less explicit, however, about the *shape* of the behavioral distribution. A structural constraint that lowers the average probability of adherence and a structural constraint that narrows the spread of adherence across people are empirically different claims, with different implications for targeting, intervention design, and evaluation. A model that only predicts mean differences cannot distinguish a population-wide decline from a structural ceiling.

Behavioral economics and public-administration research supply complementary mechanisms. Friction costs—small, non-obvious barriers such as paperwork, waiting, travel, or default complexity—can suppress action even when people value the action (Baicker et al., 2015; Thaler & Sunstein, 2008). Administrative burden comprises learning, psychological, and compliance costs in citizen–state interactions (Herd & Moynihan, 2019; Moynihan et al., 2015). Scarcity and cognitive-load accounts similarly emphasize that people with fewer resources have less bandwidth for complex tasks (Shah et al., 2012). These literatures motivate the present model, but they do not, by themselves, establish that structural constraints compress variance rather than merely reduce means.

We use **structural friction** as a descriptive label for the aggregate of external transaction costs that constrain the conversion of intent into health behavior. The phrase is not new; we do not claim to coin it. Our contribution is operational and analytic: (1) an explicit conceptual distinction between slope attenuation and distributional variance compression; (2) a dynamic, 2020-anchored tract-level transaction-cost measurement, including a ΔTCI that avoids a standardization-induced rank reshuffle (overlapping-vintage sampling noise can still reshuffle empirical ranks); (3) a falsifiable, two-sided test of whether dispersion compresses or widens; and (4) a cautionary diagnostic showing that PLACES MRP poststratification composition can generate an apparent compression signal even when localized structural friction is not identified. We also decompose the TCI components because the equal-weight composite may not behave as a single dimension. The earlier draft conflated a negative interaction with proof of variance compression, treated an extreme tract as a general phenomenon, and overclaimed causal language. This revision separates those claims and reports what the data can and cannot support.

Because PLACES uses county poverty and county/state random effects that are constant within Fresno County, tract-level PLACES variation is largely poststratification over demographic composition; the pilot therefore treats demographic composition as a measurement threat, not a nuisance. The central question is deliberately two-sided. **When ΔTCI rises, does the tract-level distribution of preventive behavior compress—consistent with a structural ceiling and diminishing returns to education-only outreach—or does it remain flat or widen—consistent with a sorting wedge generated by buffering assets and positive deviants?** These alternatives imply different policies, not merely different model signs. If compression is real, high-friction places may be unresponsive to information-only interventions and should receive structural friction reduction. If dispersion is flat or widens, high-friction places are heterogeneous: education and information may still work for buffered subgroups, positive deviants can be identified, and broad withdrawal of outreach is unjustified. The paper therefore reports a conditional and largely negative answer for empirical validation, not a confirmatory one.

## 2. Theory

### 2.1 Transaction costs, structural friction, and fundamental causes

Transaction costs in this model are not Coasean contracting costs. They are the time, financial, and access barriers that stand between intent and a recommended preventive action: travel time, poverty-related financial strain, and lack of health insurance are the three observable components in the Fresno pilot. They correspond loosely to Moynihan et al.’s (2015) learning, psychological, and compliance costs, and to the friction-cost tradition in behavioral economics. Structural friction is therefore broader than administrative burden: it includes spatial, market, and insurance-access barriers as well as citizen–state paperwork. The model treats these barriers as external constraints, not as proxies for individual motivation.

The theoretical link to fundamental cause theory is that structural conditions regulate both the mean and the variance of behavior. If resources allow people to convert intent into action in different places, places with more resources should show a broader behavioral distribution; places with more friction should show a narrower one, if friction saturates the conversion process. Fundamental cause theory emphasizes flexible adaptation and multiple substitutable resources (Phelan et al., 2010), which is exactly why the **distribution**, not only the mean, is theoretically relevant. A place can have a low mean checkup rate for two different reasons: most people face high friction, or friction constrains a subset while others remain buffered. These are not interchangeable for policy.

### 2.2 The Interaction-Constrained Adherence Model

Let V_i denote an unobserved latent propensity for the individual, TC_i the standardized transaction-cost exposure, and A_i adherence to a recommended action. The ICAM specifies:

```
logit[P(A_i)] = β0 + β1 V_i − β2 TC_i − β3 (V_i × TC_i)
```

with β1 > 0, β2 > 0, and β3 > 0. The sign convention is important: the interaction is subtracted, so a positive β3 attenuates the V slope as TC rises. The marginal effect of latent propensity is:

```
∂P(A_i)/∂V_i = P(A_i) [1 − P(A_i)] (β1 − β3 TC_i).
```

The critical threshold is TC* = β1 / β3. Because TC is standardized, TC < 0 represents a low-friction region and TC = 0 the city-wide mean; below zero, the interaction term amplifies the V slope (β1 − β3TC > β1). The model’s domain therefore includes negative standardized exposure; TC is an index value, not a physical cost. For 0 < TC < TC*, the marginal effect is positive and declines as transaction costs rise. At TC = TC*, the linear interaction implies zero marginal effect. Beyond TC*, the same linear form implies a negative marginal effect, which is not a literal “saturation” regime. The baseline ICAM is therefore best interpreted over the positive-elasticity domain TC < TC*; a bounded or nonlinear interaction is required if the model is to represent saturation without a sign reversal. This is a correction to the earlier draft’s claim that the threshold is a literal boundary of a constraint-saturated regime. Logit interaction coefficients are not simple marginal effects; the marginal effect depends on the baseline probability, and nonlinear models require careful interpretation (Ai & Norton, 2003).

The individual-level model is not fitted here. The Fresno pilot uses tract-level aggregates, and the ICAM’s latent individual V_i cannot be recovered from tract means. Instead, the tract model is a linear probability approximation with an observed intent proxy I_i (standardized inverse PLACES leisure-time physical inactivity), exposure E_i, and an interaction θ3. A negative θ3 is evidence of **slope attenuation** in the tract approximation, not a test of latent β3. This is a crucial distinction: tract-level evidence cannot identify the individual-level parameter.

### 2.3 Slope attenuation is not variance compression

For fixed TC, a first-order delta-method approximation at the mean latent propensity gives the variance of the predicted probabilities across V:

```
P_0(TC) = logistic(β0 + β1 E[V] − β2 TC − β3 E[V] TC),
Var[P(A) | TC] ≈ [P_0(TC)(1 − P_0(TC))]^2 (β1 − β3 TC)^2 Var(V).
```

This approximation is scalar-evaluated at E[V] and can be inaccurate when curvature is strong or |β1 − β3TC| is large; it is an illustration, not the empirical variance model.

This expression describes the variance of predicted probabilities, not the variance of individual behavior. The law of total variance for a binary action clarifies the difference:

```
Var(A | TC) = E[P(A=1 | V, TC)(1 − P(A=1 | V, TC)) | TC] + Var(P(A=1 | V, TC) | TC).
```

Even if friction flattened the distribution of predicted probabilities (`Var(P | TC) = 0`), Bernoulli residual variance remains positive for 0 < P < 1. Unobserved heterogeneity and sampling error can therefore keep observed variance from reaching zero. The expression also makes two additional points. First, compression is predicted only while β1 − β3 TC is positive; beyond TC* the linear approximation would produce a reversal rather than a ceiling. Second, P(1 − P) is symmetric and greatest at P = .5, so a mean shift can change variance in either direction. A decline in the mean can mechanically reduce variance near 0 or 1 even without slope attenuation; conversely, slope attenuation can occur without a decline in the observed distribution if the bounded link or measurement error offsets it. This is why a negative interaction coefficient is not, by itself, proof of distributional compression.

At tract level, the observed intent proxy I is not fixed across exposure: Var(I | E) can change with E. For the tract outcome Y used below, the total-variance identity extends to the observed outcome:

```
Var(Y | E) = E[Var(Y | I, E)] + Var(E[Y | I, E]).
```

An unconditional Q1–Q4 IQR narrowing can therefore arise from a narrower intent distribution, from smaller residual variance, or from both. In the Fresno data, LPA SD falls from 7.68 in TCI Q1 to 6.39 in Q4, so the intent proxy itself changes with exposure. Raw IQR is thus descriptive and cannot be attributed to outcome variance alone; the location-scale γ1 model conditions on I and E and is a different estimand.

A direct variance model is needed. In the empirical approximation used here, the mean model is:

```
Y_i = α + δ1 I_i + δ2 E_i + θ3 (I_i × E_i) + ε_i,
```

where Y_i is the standardized outcome and E_i is standardized TCI or ΔTCI. A negative θ3 supports slope attenuation. The location-scale model specifies:

```
ε_i ~ Normal(0, exp(γ0 + γ1 E_i)).
```

A negative γ1 means conditional variance falls with exposure; a positive γ1 means it rises. The two claims are not logically equivalent. A finding of θ3 < 0 with γ1 ≈ 0 supports attenuation without compression. A finding of γ1 < 0 with θ3 ≈ 0 supports compression without attenuation. A finding of γ1 > 0 supports widening, not a structural ceiling. This distinction is the analytic core of the revision.

### 2.4 Two-sided hypotheses and falsification

The pilot tests four linked hypotheses:

- **H1 (agency-dominant domain).** At low transaction costs, the intent–adherence association is positive.
- **H2 (slope attenuation).** If ICAM’s interaction holds, θ3 < 0: higher exposure reduces the intent slope. H2 is necessary but not sufficient for the variance claim.
- **H3 (distributional compression).** Within the observed exposure domain, γ1 < 0: conditional variance / dispersion falls as exposure rises. H3 is the direct test of the structural-ceiling prediction.
- **H4 (alternative / sorting wedge).** γ1 ≈ 0 or γ1 > 0: dispersion stays flat or widens. This is consistent with buffered assets, positive deviants, and heterogeneous subgroups rather than a uniform constraint ceiling.

At the tract approximation, H3 is rejected if γ1 ≥ 0 while θ3 is negative, or if both coefficients are null. A negative θ3 alone cannot rescue the variance hypothesis. This rejection tests the observed tract-level distribution, not the latent individual-level ICAM: bounded-link and unobserved-heterogeneity effects can keep observed variance flat even when latent slope attenuation is present. A positive γ1 in a subset of outcomes would not falsify the model for all outcomes, but it would falsify a universal claim that structural friction compresses behavior regardless of construct. Two off-diagonal cases sharpen interpretation: γ1 < 0 with θ3 ≈ 0 indicates dispersion narrowing without the ICAM-predicted slope attenuation (as in unadjusted commute-time exposure), while γ1 > 0 with θ3 < 0 indicates attenuation accompanied by widening, which is inconsistent with both a simple ICAM ceiling and a pure compression mechanism. The two-sided question is deliberately open: neither direction is assumed.

### 2.5 Why the direction matters for policy

If H3 holds, high-friction places have a structural ceiling. Information-only outreach may show diminishing returns because the marginal conversion of intent into action is low. Policy should then reduce friction, monitor ΔTCI, and evaluate interventions on variance as well as means. If H4 holds, high-friction places are not homogeneous. Some residents have buffering assets, and some places show positive deviance; education and information may still be effective for those subgroups. Policy should identify positive deviants and target within-tract heterogeneity rather than withdrawing outreach from all high-friction places. Both scenarios require a direct manipulation of transaction costs and individual-level measurement; the pilot cannot choose between them.

## 3. Methods

### 3.1 Design and setting

This is a theoretical and methods paper with an illustrative secondary-data pilot. The setting is the city of Fresno, California, using 136 census tracts defined on 2020 census boundaries. Fresno is purposively selected for tract-level heterogeneity in commute time, poverty, and insurance coverage. The sample is not representative of California or the United States, and the analysis is not a causal design. Results are descriptive associations in one city over a limited window.

The unit is the census tract. All five ACS 5-year release vintages from 2020 through 2024 (U.S. Census Bureau, 2025) contain the same 136 tract geographies. The complete-case ΔTCI sample is 135 because tract 06019000602 has no ACS commute-time estimate in the 2020 and 2021 vintages. There are no individual-level observations, no treatment assignment, and no pre-registered hypotheses. P-values are descriptive; multiple outcomes are exploratory.

### 3.2 Data and measures

The primary outcome is PLACES 2025 crude prevalence of a routine checkup in the past year among adults. CDC PLACES estimates are model-based small-area estimates produced by multilevel regression and poststratification (MRP) from BRFSS data plus census and ACS covariates (Zhang et al., 2015; Centers for Disease Control and Prevention [CDC], 2025a, 2025b). The 2025 release uses 2023 BRFSS data for routine checkup and leisure-time physical inactivity and 2022 BRFSS data for dental visits and colorectal screening (CDC, 2025b). PLACES covariates include individual age, sex, race/ethnicity, and education, county poverty from ACS 5-year estimates, and state/county random effects (CDC, 2025a). The 2025 release is model-based and is not a direct survey count for each tract. Within Fresno County, the county-poverty and county random-effect terms are constant across tracts; tract variation in PLACES checkup and LPA therefore arises chiefly from poststratification over age, sex, race/ethnicity, and education composition. ACS 2023 5-year demographic shares (2019–2023) approximate that composition. We use these shares as a diagnostic of the poststratification architecture, not as a causal confounder.

The intent proxy is the standardized inverse of PLACES leisure-time physical inactivity (`lpa_crudeprev`). This proxy is a behavior, not a measure of volition or latent capacity. It is also MRP-modeled from BRFSS. The primary checkup and the intent proxy therefore share a data source, individual covariates, county poverty, and MRP architecture. LPA is not used as a separate outcome because it is the intent proxy; when modeled on demographics, it is 93.7% explained by those shares. This is a circularity risk, not a nuisance; we return to it in the results and limitations.

Additional PLACES outcomes are dental visits and colorectal screening (both 2022 BRFSS). Non-PLACES outcomes come from CalEnviroScreen 5.0 (Office of Environmental Health Hazard Assessment [OEHHA], 2026): low birth weight (percent of infants below 2,500 grams; 135 tracts), age-adjusted asthma emergency-department visit rate (136 tracts), and age-adjusted heart-attack emergency-department rate per 10,000 (136 tracts). These are not direct adherence measures; they are distributional probes for birth-record and administrative health outcomes. CalEnviroScreen distributes these indicators; the ED measures draw on administrative and some Tracking California spatial data (Tracking California, n.d.-a, n.d.-b), so we do not treat them as fully model-free. CalEnviroScreen 5.0 population characteristics use the 2020–2024 ACS 5-year estimates, but the downloaded data dictionary does not list indicator-specific data years for LBW, asthma, or CVD. We use LBW as the clearest birth-record non-MRP check. The ED indicators are administrative checks, not independent behavioral outcomes.

A non-modeled behavioral benchmark is available only at the county level: California Department of Public Health (n.d.) data distributed through Healthy Fresno County Data report the percentage of births with early prenatal care (first trimester), with education-level breakdowns. The latest available county series is 2021–2023 (84.3%, 95% CI 83.4–85.2), with earlier periods including 2020–2022 (86.1%, 85.2–87.0). The education gradient is reported for 2020–2022. The series cannot test tract-level variance and is used only as an administrative benchmark.

### 3.3 TCI and ΔTCI

The transaction-cost index combines three ACS components:

1. mean commute time to work (minutes);
2. poverty rate (below poverty / poverty-universe population);
3. uninsured rate (uninsured / insurance-status population).

ACS mean commute time is reported among workers aged 16 years and over; it excludes non-workers, and high commute time can reflect car-dependent suburban morphology as well as access friction. Poverty and insurance use different ACS universes (the poverty-status and health-insurance universes); for tract 06019003401 their totals happen to coincide at 3,354 in 2020 and 4,437 in 2024, but they do not in general. The composite treats them as separate measures rather than assuming a common denominator. The missing commute estimates for 06019000602 in 2020 and 2021 produce the n = 135 complete-case ΔTCI sample.

For each component k, the 2020-anchored standardized value is:

```
z_{k,i,t} = (x_{k,i,t} − μ_{k,2020}) / σ_{k,2020},
TCI_{i,t} = Σ_k z_{k,i,t}.
```

The equal-weight additive index is the primary specification because it is transparent and does not require estimating weights from the same data used for the outcome. It is a descriptive cumulative-burden measure, not a validated latent construct. The 2020 anchorage keeps both 2020 and 2024 components on a common scale; a 2024-only within-year standardization would make ΔTCI partly a standardization-induced rank reshuffle. For regression, the 2024 TCI is standardized across tracts, as is ΔTCI = TCI_2024 − TCI_2020. Thus the coefficient θ3 is expressed in standardized exposure units, while the underlying TCI is anchored to 2020 component means and standard deviations.

The ACS 5-year windows overlap. The 2020 release covers 2016–2020 and the 2024 release covers 2020–2024. ΔTCI is therefore a **release-to-release** difference, not an annual 2020-to-2024 change, and the two vintages share one year and sample rotation. We describe it as ΔTCI without implying an annual rate. This limitation affects interpretation of dynamic friction and measurement-error calculations.

PCA weights are a sensitivity, not the primary index. A correlation PCA was run on the pooled 2020 and 2024 component values (Jolliffe & Cadima, 2016). We report both signed PC1 loadings and absolute-normalized PC1 loadings. The signed alternative is problematic because commute time loads negatively on PC1, reflecting its weak / negative correlations with poverty and uninsured rates. PC1 explains only 50.3% of component variance, so the three components do not form a strong unidimensional scale. Because pooling the 2020 and 2024 rows treats overlapping ACS vintages as independent observations, we also run a 2020-baseline-only PCA. These properties are reported rather than hidden.

### 3.4 Empirical approximation and estimation

For each outcome and exposure, the tract mean model is:

```
Y_i = α + δ1 I_i + δ2 E_i + θ3 (I_i × E_i) + ε_i,
```

fitted by ordinary least squares with HC3 heteroskedasticity-robust standard errors. Y_i is standardized within outcome; I_i is standardized inverse LPA; E_i is standardized TCI or ΔTCI. For LBW, asthma, and CVD, the sign is reversed before standardization, so higher Y means better health for every modeled outcome. For checkup, dental, and colorectal screening, higher Y means more preventive behavior. The interaction θ3 tests slope attenuation, not the latent β3. The primary mean model is deliberately unadjusted; demographic composition is examined separately as a PLACES composition diagnostic rather than silently absorbed into the exposure coefficient.

The direct variance model adds:

```
ε_i ~ Normal(0, exp(γ0 + γ1 E_i)).
```

The mean part is held at the same I, E, and I × E specification; the variance function is estimated by maximum likelihood with an analytic gradient and a numerical Hessian. γ1 is the conditional-variance slope. Negative γ1 indicates compression. We compute a nonparametric case bootstrap for γ1 (2,000 resamples for every model), the Koenker/studentized Breusch–Pagan test of residual variance against exposure (Breusch & Pagan, 1979; Koenker, 1981), and a Brown–Forsythe version of the Levene test across exposure quartiles centered at the median (Brown & Forsythe, 1974). Raw outcome interquartile ranges and SDs by exposure quartile are reported as descriptive checks. Each is a different estimand: γ1 is conditional variance given the mean covariates; BP and Levene are residual-variance diagnostics; IQR is unconditional dispersion. This multiplicity of checks is deliberate because variance claims are sensitive to scale and mean dependence (Harvey, 1976). Bootstrap intervals are percentile intervals. BFGS often reported precision-loss status at near-zero gradients; we retained solutions with gradient norm < 1e-3, and all 2,000 draws met that tolerance for every model. γ1 p-values use the normal Hessian approximation. No multiplicity correction is applied.

The location-scale model is a tract-level normal approximation, not an individual-level hierarchical logistic model. The outcome is bounded, and the normal residual model is a convenient approximation for standardized tract estimates; it cannot represent individual Bernoulli variance or the p(1 − p) dependence described above. We do not fit random intercepts or Hamiltonian Monte Carlo. That is a future individual-level task, not a result claimed here.

### 3.5 Robustness, falsification, and model dependence

We run the following checks:

- **PCA weighting.** Signed PC1 and absolute-normalized PC1 versions of TCI and ΔTCI, both pooled and from the 2020 baseline only.
- **Component decomposition.** Single-component commute, poverty, and uninsurance exposures and a poverty-plus-uninsurance composite, for level and change.
- **Alternative variance inference.** HC3 regressions of log squared OLS residuals on exposure are reported as a convergence-robust auxiliary check; they are not a substitute for the MLE variance slope.
- **Demographic composition.** Regress checkup, dental, colorectal, LPA, LBW, asthma, CVD, TCI, and individual components on ACS 2023 shares; add those shares to the PLACES and non-PLACES mean models and to level-component models; test residual variance after adjustment. Demographic shares explain 90.2% of checkup, 90.1% of dental, 90.1% of colorectal, 93.7% of LPA, and 51.4% of TCI variance. LPA is not fitted as an outcome with I because I is a sign-flipped copy of LPA.
- **Population weighting.** Weighted least squares and weighted location-scale models using PLACES 2020 Census tract population.
- **Outlier sensitivity.** Drop tract 06019003401 and refit the main models.
- **Measurement error.** Propagate ACS 90% margins of error (SE = MOE / 1.645) through 5,000 Monte Carlo draws, recompute anchored TCI and ΔTCI, and refit the interaction and variance models in 200 draws. The 06019003401 MOEs are reported component by component.
- **PLACES MRP precision.** Correlate PLACES checkup and LPA CI widths with outcomes and exposure; add CI widths to the OLS mean model as a stress test. Variance-function models adding both widths were unstable under collinearity and are not interpreted.
- **Spatial dependence.** Queen contiguity weights for the 136 tracts, row-standardized; Moran’s I for outcome, exposure, OLS residuals, and squared residual variance; spatial-error maximum-likelihood models for the interaction. The variance model is not spatially adjusted; the squared-residual Moran check asks whether variance itself clusters spatially.
- **Boundary alignment.** Compare 2010 and 2020 tract geographies; audit the 06019003400 to 06019003401/06019003402 split; verify all five ACS vintages use 2020 tract geographies.
- **Non-PLACES outcomes.** LBW and ED rates; county prenatal care benchmark.
- **Four tract archetypes.** Illustrative selections, not formal case inference: low friction/wide dispersion, high friction/compressed outcome, falling poverty rate/rising ΔTCI, and high friction with a positive residual.

Population weighting is a sensitivity because tract-level estimates are not individual observations; weighting by census population changes the estimand to a person-weighted tract average. It is useful as a check, but it does not turn the design into an individual-level analysis.

### 3.6 Boundary and measurement-error audit

The 2010 city tract map contains 127 tracts; the 2020 map contains 136. The Census 2010-to-2020 tract relationship file (U.S. Census Bureau, n.d.) has 157 rows for the 127 old tracts. The 2010 tract 06019003400 (Census Tract 34; 1,917,437 m²) splits into 2020 tracts 06019003401 (930,298 m²) and 06019003402 (987,139 m²); the two parts sum exactly to the old area. The 06019003401 land area in the 2020 city-tract geometry is 0.930291 km², matching the 930,298 m² areal part.

ACS 2019 contains 06019003400 only; ACS 2020–2024 contain 06019003401 and 06019003402 only. The five vintages 2020–2024 therefore use 2020 tract geography. The 2020-to-2024 ΔTCI for 06019003401 is not a 2010-to-2020 boundary-crossing artifact. Comparisons that extend to 2019 or earlier require the relationship file and are not made here. The missing commute time for 06019000602 in 2020 and 2021 is a data-availability issue, not a boundary issue; this is why ΔTCI has n = 135. ACS 2020 and 2021 report “N” (no estimate) for mean travel time in that tract, with 162 and 161 workers aged 16+ and correspondingly large MOEs; the 2022 and 2024 releases report 26.4 and 21.1 minutes. We treat “N” as missing and do not impute it.

ACS table universes were checked for the outlier tract. B17001 (poverty universe) and B27001 (health-insurance universe) totals are both 3,354 in 2020 and 4,437 in 2024; the equality is tract-specific, not a duplicate extraction. The age/sex universe (B01001) is 3,359 in 2020 and 4,483 in 2024. Across all tract-years, the poverty and insurance universes are not identical, so the components are not assumed to share a denominator. The CalEnviroScreen 5.0 data dictionary documents 2020–2024 ACS population characteristics but not indicator-specific years for LBW, asthma, or CVD; those indicators therefore cannot be strictly time-aligned with the 2020–2024 ACS exposure panel. The ED indicators also draw on administrative and some Tracking California spatial data, so they are not fully model-free.

ACS margins of error are published at 90% confidence. We treat each component as Normal around its estimate with SE = MOE / 1.645, clip percentage components to [0, 100] and commute time to ≥ 0, and recompute the index. Because 5-year vintages overlap, treating release estimates as independent is not generally correct. For a difference ΔX = X_2024 − X_2020, positive covariance between overlapping releases makes the independent formula overstate Var(ΔX): Var(ΔX) = Var(X_2024) + Var(X_2020) − 2Cov(X_2024, X_2020). The ΔTCI Monte Carlo is therefore conservative for release-difference variance, not optimistic. Independence is optimistic, however, for the pooled 2020+2024 PCA, which treats overlapping vintage rows as separate observations; the 2020-baseline PCA avoids that. The Monte Carlo is not a formal measurement model. It refits interactions and variance slopes in only 200 draws, leaving roughly five observations in each tail of the 2.5%–97.5% interval; those endpoints are coarse Monte Carlo summaries rather than precise confidence limits. Adding independent zero-mean noise to already-noisy ACS components is double-noising: it attenuates both the interaction and the variance slope rather than de-attenuating them toward a true parameter. The 06019003401 uninsured change has a 90% CI that reaches near zero (0.31 to 23.69 percentage points); the combined TCI sign is more stable than any individual component, but the tract remains a noisy outlier in magnitude.

### 3.7 Descriptive statistics

**Table 1.** Raw descriptive statistics for Fresno city tracts. TCI is the 2020-anchored sum of z-scored components; ΔTCI is the 2020-to-2024 release difference. LBW, asthma, and CVD are higher when worse; preventive outcomes are higher when better.

| Variable | n | Mean | SD | Median | IQR |
|---|---:|---:|---:|---:|---:|
| PLACES routine checkup (%) | 136 | 70.95 | 3.07 | 70.50 | 3.73 |
| PLACES leisure-time physical inactivity (%) | 136 | 32.17 | 9.07 | 32.05 | 14.45 |
| PLACES dental visit (%) | 136 | 53.13 | 12.17 | 52.55 | 20.68 |
| PLACES colorectal screening (%) | 136 | 55.79 | 8.59 | 56.20 | 14.60 |
| CalEnviroScreen low birth weight (%) | 135 | 6.66 | 1.81 | 6.67 | 2.22 |
| CalEnviroScreen asthma ED rate (per 10,000) | 136 | 56.18 | 17.84 | 51.93 | 19.96 |
| CalEnviroScreen CVD ED rate (per 10,000) | 136 | 15.22 | 3.11 | 15.02 | 2.16 |
| ACS mean commute time (minutes) | 136 | 22.36 | 3.94 | 22.35 | 5.33 |
| ACS poverty rate (%) | 136 | 20.74 | 12.99 | 17.95 | 21.58 |
| ACS uninsured rate (%) | 136 | 6.46 | 3.88 | 5.95 | 5.50 |
| 2020-anchored TCI 2024 (z-sum) | 136 | −0.36 | 1.91 | −0.48 | 2.61 |
| ΔTCI 2020→2024 (anchored z-sum) | 135 | −0.35 | 1.63 | −0.32 | 1.86 |
| PLACES checkup 95% CI width (pp) | 136 | 7.40 | 0.61 | 7.50 | 0.80 |
| PLACES 2020 Census tract population (persons) | 136 | 4,515 | 1,722 | 4,385 | 2,091 |

Note. Raw LBW, asthma, and CVD rates are higher when worse; in the modeled outcomes these three raw indicators are sign-reversed so that higher standardized Y means better health. Commute, poverty, and uninsured rows are ACS 2024 5-year estimates. The PLACES CI width is an MRP output, not an independent uncertainty measure; it is used only in the precision stress test. Poverty and insurance rates use different ACS universes; TCI is an anchored equal-weight composite, not a validated latent scale.

## 4. Results

### 4.1 Data audit and boundary alignment

All five ACS 5-year vintages contain the same 136 tract geographies. The complete-case ΔTCI panel is 135; tract 06019000602 reports “N” for mean commute time in 2020 and 2021 (162 and 161 workers 16+, with large MOEs), but has values in 2022 and 2024. PLACES 2025 has 136 city-tract matches with no missing checkup or LPA values. CalEnviroScreen 5.0 has 136 asthma and CVD values and 135 LBW values. For 06019003401, ACS poverty-universe and insurance-universe totals both equal 3,354 in 2020 and 4,437 in 2024, while the age/sex universe is 3,359 and 4,483; the equality is tract-specific. Anchored ΔTCI is negative in 81 of 135 tracts and positive in 54 (40.0%); the median is slightly negative. Under the earlier within-year construction, 68 of 135 tracts (50.4%) had a positive ΔTCI. Neither construction supports the idea that rising friction is rare.

The boundary audit is central to the outlier question. The 2010 tract 06019003400 split cleanly into 06019003401 and 06019003402, and all 2020–2024 ACS vintages use the 2020 boundaries. The outlier tract is not a geography-switch artifact. Its 2020-to-2024 change is a real release-to-release difference in a tract that was created before the baseline vintage. The 2019 ACS still uses the old 06019003400; any analysis that bridges 2019 and 2020 would need the crosswalk. This is a data-vintage issue, not just an analytic footnote.

### 4.2 The prior pilot: what reproduces and what does not

**Table 2.** Reproduction and correction of the prior pilot.

| Item | Prior draft claim | v2 reanalysis |
|---|---|---|
| 2024 checkup interaction | β3 = −0.222, p = .001 | Reproduced β3 = −0.221; ordinary OLS p = .0007, HC3 p = .0036, n = 136 |
| Quartile IQR | 5.05 → 2.22, 55.9% narrower | Reproduced 5.05 → 2.225, 55.94% narrower |
| “Compression is proven” | Claimed | Not established by an interaction or an unconditional IQR; the direct model on the same exposure gives γ1 = −0.525 (p < .001), but robustness and measurement-error checks qualify it |
| Outlier 06019003401 | “+5.06 standard deviation spike” | v1 within-year raw TCI change ≈ +5.08 units (the prior draft reports +5.06); v2 anchored raw ΔTCI = +4.80, z = +3.17. This is a large raw index change, not a 5.06-SD change |
| Tracts with poverty decline and positive ΔTCI | 18% | 42.2% by poverty-count decline (35/83) and 43.8% by poverty-rate decline (39/89); 50.4% of all common tracts had a positive within-year ΔTCI; anchored ΔTCI is positive in 40.0% |
| Outlier poverty change | “8.8% reduction in poverty” | Poverty rate fell 8.8 percentage points (38.4% → 29.6%), while the number below poverty rose 2.0% (1,289 → 1,315); no-vehicle households rose 26.6%; uninsured rate rose from 5.2% to 17.2% |
| Boundary artifact | Not tested | Not an artifact for 2020–2024; the 2020 tract is the successor to the 2010 tract 34.00, with matching split areas |

The reproduction is useful because it shows the earlier result is not a coding hallucination: the within-year TCI construction produces the reported interaction and IQR direction. It is not useful as proof. The earlier draft called the pattern “mechanistic collapse,” but a cross-sectional tract association cannot identify a mechanism, and the same pattern appears in the outcome’s own model-based estimates. The corrected overlap is not 18%: it is 42–44% under poverty-decline definitions, and about half of tracts had positive within-year ΔTCI. The corrected outlier is a large raw index movement, not 5.06 SD. The prior +5.06 and the exact replication's +5.08 differ slightly; both are raw TCI units, not standardized units. The poverty story also reverses at the count level: the rate fell while the absolute count rose, because the tract’s poverty-universe population grew from 3,354 to 4,437. “Falling poverty” therefore requires specifying whether the rate or the count is meant.

The earlier model’s IQR analysis is an unweighted, unconditional dispersion comparison. It is not a location-scale test and not a test of individual variance. The direct model on the same within-year TCI exposure yields γ1 = −0.525 (p < .001), but that is one specification among several, it is unadjusted for demographic composition, and the v2 checks show how sensitive the conclusion is to weighting, precision, outcome choice, components, and poststratification.

### 4.3 Primary unadjusted models

**Table 3.** Unadjusted tract-level models for routine checkup. δ1 and δ2 are the intent and exposure main effects; θ3 is their interaction; “spatial” is the spatial-error interaction; γ1 is the variance slope. HC3 p-values and 95% CIs use the normal (z) approximation; spatial-error p-values are from maximum likelihood. Bootstrap intervals are percentile case-bootstrap intervals for γ1 (B = 2,000; all 2,000 draws met the gradient tolerance). BP is the Koenker/studentized Breusch–Pagan test; Levene is Brown–Forsythe centered at the median. Raw IQR uses unstandardized checkup prevalence.

| Exposure | n | δ1 (SE; p) [95% CI] | δ2 (SE; p) [95% CI] | θ3 (SE; p) [95% CI] | Spatial-error θ3 (p) | γ1 (SE) | γ1 p | Bootstrap 95% CI | BP p | Levene p | Raw IQR Q1 → Q4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| TCI 2024, 2020-anchored | 136 | .512 (.113; <.001) [.290, .733] | −.244 (.124; .050) [−.487, −.000] | −.206 (.077; .007) [−.357, −.056] | −.181 (.005) | −.577 (.121) | < .001 | [−.998, −.262] | .026 | .049 | 5.475 → 1.975 (63.9% narrower) |
| ΔTCI 2020→2024 | 135 | .675 (.067; <.001) [.543, .807] | .051 (.071; .475) [−.088, .190] | +.055 (.073; .455) [−.089, +.198] | +.054 (.375) | −.376 (.120) | .0018 | [−.894, +.058] | .080 | .194 | 3.650 → 2.900 (20.5% narrower, nonmonotonic) |

At face value, level TCI 2024 is the most favorable evidence in the pilot for the ICAM. The intent × exposure interaction is negative, its HC3 interval excludes zero, and the spatial-error model gives nearly the same estimate. The raw quartile IQR falls from 5.48 to 1.98 percentage points, the direct variance slope is negative, and its bootstrap interval lies entirely below zero. The BP and Levene tests also reject equality of residual variance across exposure quartiles. This is an unadjusted pattern and therefore a candidate compression signal, not adjudication. A convergence-robust auxiliary regression of log squared OLS residuals on exposure gives slopes of −.136 (HC3 p = .583) for TCI and −.219 (p = .294) for ΔTCI—same sign but weaker and non-significant—which reinforces the fragility of the MLE variance slope.

For ΔTCI, the interaction is positive and null. The direct variance slope is negative, but its bootstrap interval crosses zero, and BP and Levene do not reject. The raw quartile IQR is nonmonotonic (Q1 3.65, Q2 3.97, Q3 3.90, Q4 2.90). The level and change measures are not interchangeable: the change measure does not reproduce the level pattern even before adjustment.

Hypothesis H1 is descriptively supported in the unadjusted model. The conditional intent slope is δ1 + θ3E; at E = −1.5 it is .821 (delta-method SE .176; 95% CI [.476, 1.166]), at E = 0 it is .512 (SE .113; [.290, .733]), and at E = +1 it is .305 (SE .124; [.062, .549]). The slope is positive at low transaction costs and attenuates as exposure rises. After demographic adjustment, the intent coefficient is −.081 (HC3 p = .593; 95% CI [−.377, .215]) and the interaction is .008 (p = .833); H1 therefore is not established beyond demographic composition.

The unadjusted level pattern is already fragile on its own terms. It depends on an equal-weight composite whose components are not interchangeable (Section 4.5), is sensitive to component weighting (Section 4.6), and is entangled with the MRP architecture of the outcome. The demographic-composition diagnostic below is decisive for the pilot: the pattern cannot be identified as localized structural friction rather than PLACES composition.

### 4.4 Demographic composition and PLACES architecture cannot be separated from the checkup signal

PLACES 2025 estimates are not direct tract surveys (CDC, 2025a, 2025b). They are poststratified model predictions built from individual age, sex, race/ethnicity, and education strata, with county-level poverty and county/state random effects. Within Fresno County, the county-poverty and county random-effect terms are constant; tract-level variation therefore comes chiefly from the demographic composition of each tract. The ACS 2023 5-year shares (U.S. Census Bureau, 2025) approximate that composition. We use 12 nonredundant predictors with one reference category per additive share: sex male, age 65+, race White non-Hispanic, and education bachelor+. The maximum VIF is 7.55. In the adjusted mean models the intent proxy is highly collinear with demographics: VIF(I) = 17.58 for TCI 2024 and 16.10 for ΔTCI; VIF(E) = 2.35 and 1.07; VIF(I × E) = 1.55 and 1.08. LPA’s demographic R² of .937 implies VIF(I) ≥ 1/(1 − .937) = 15.9 before E and the interaction are added, so this inflation is expected and is itself evidence that intent and composition cannot be cleanly separated in these models.

Demographic shares explain 90.2% of checkup variance, 90.1% of dental and colorectal variance, 93.7% of LPA variance, and 51.4% of TCI variance. Ten-fold cross-validated R² values are .863 for checkup, .867 for dental, .875 for colorectal, .915 for LPA, and .386 for TCI. Demographic shares also explain 36.9% of LBW variance (CV .104), 70.1% of asthma ED variance (CV .592), and 61.7% of CVD ED variance (CV .532). For individual components, demographic R² is .242 for commute time (CV −.002), .661 for poverty (CV .561), .374 for uninsurance (CV .203), and .649 for the poverty-plus-uninsurance composite (CV .554). Demographic composition is therefore a large general component of these tract estimates, not a checkup-specific artifact. It is also not simply an MRP coding nuisance: the shares absorb real demographic and fundamental-cause stratification as well as the poststratification engine.

**Table 4.** PLACES demographic composition and adjusted models. Demographic R² uses 12 ACS 2023 age/sex, race/ethnicity, and education predictors (n = 136, residual df = 123); adjusted models add those predictors plus I, E, and I × E. Adjusted residual-variance tests use leverage-adjusted residuals e_i / √(1 − h_ii), not residuals divided by the residual SD s; SDs remain in outcome-standardized units. All adjusted interactions are HC3 p-values.

| PLACES outcome | Demographic R² (adj.; CV) | Adjusted TCI θ3 (p) | Adjusted ΔTCI θ3 (p) | Adjusted BP p (TCI / ΔTCI) | Adjusted Levene p (TCI / ΔTCI) |
|---|---:|---:|---:|---:|---:|
| Routine checkup | .902 (.892; .863) | +.008 (.833) | +.031 (.344) | .940 / .553 | .677 / .533 |
| Dental visit | .901 (.891; .867) | −.049 (.054) | −.023 (.380) | .352 / .527 | .194 / .407 |
| Colorectal screening | .901 (.891; .875) | +.017 (.535) | +.039 (.158) | .348 / .076 | .112 / .437 |

The checkup adjustment is the central result. Adding demographics makes the level TCI interaction nearly zero (θ3 = +.008, p = .833; SE = .039) and the ΔTCI interaction null (θ3 = +.031, p = .344; SE = .033). Leverage-adjusted residual SD (e_i / √(1 − h_ii)) across TCI quartiles is .354 in Q1 and .329 in Q4, and the adjusted BP and Levene tests do not reject (p = .940 and .677). For ΔTCI, leverage-adjusted residual SD is .377 in Q1 and .364 in Q4, with BP p = .553 and Levene p = .533. The adjusted R² is .904 (CV .855). The partial correlation between checkup and TCI after demographic composition is −.142 (p = .113, df = 123), compared with the bivariate −.561.

We fit a demographic-adjusted location-scale model as a further check. Its point slopes were +.051 (p = .769) for level TCI and −.185 (p = .234) for ΔTCI, but both optimizations terminated with precision-loss status and unusable Hessian covariance; these slopes are not interpreted. The leverage-adjusted residual-variance tests are the reliable diagnostic, and they are flat. A logit-scale checkup sensitivity gives the same conclusion: the unadjusted variance slope is −.649 (p < .001; BP .009; Levene .015), but demographic adjustment makes BP p = .529 and Levene p = .404, and the adjusted intent × exposure interaction is null (p = .967). The bounded-link p(1 − p) scaling therefore does not explain the unadjusted pattern; demographic composition does.

The dental and colorectal results do not provide independent corroboration. Dental’s adjusted interaction shrinks from −.064 (p = .0025) to −.049 (p = .054), only a 23% reduction, while its leverage-adjusted residual SD widens from .175 in Q1 to .236 in Q4 (BP p = .352; Levene p = .194). Colorectal was already null before adjustment (−.052, p = .167) and remains null (+.017, p = .535), while its leverage-adjusted residual SD widens from .203 to .297 (BP p = .348; Levene p = .112). The answer to “does the checkup pattern survive demographic composition?” is no; dental is marginal, colorectal was never significant, and neither outcome adds independent evidence of compression. They also cannot be read as clean demonstrations that the PLACES pattern is purely a coding artifact.

The intent proxy is composition-heavy as well: LPA is 93.7% explained by demographics (CV .915), and LPA correlates with TCI at .687. Across TCI quartiles, mean LPA rises from 25.3% to 40.5%, SD falls from 7.68 to 6.39, and the IQR is nonmonotonic (7.78, 11.50, 9.37, 8.00). The intent regressor is therefore not fixed across exposure, and part of the raw outcome dispersion is variation in intent. We do not fit LPA as an outcome with I in the model because I is a sign-flipped copy of LPA; that would be mechanical, not a test. The LPA R² is nevertheless a clear warning that the intent regressor is not independent of composition.

These adjustments are diagnostics, not causal controls. Demographics are the material from which PLACES is poststratified. Adjusting for them changes the question from “does TCI predict checkup variation?” to “does TCI predict checkup variation beyond the demographic composition PLACES uses?” The answer for non-demographic localized friction is no. That does not establish that the unadjusted pattern is purely an MRP coding artifact rather than real demographic stratification. It shows that PLACES cannot separate poststratification mechanics from genuine demographic and fundamental-cause stratification. This does not prove that structural friction has no variance effect; it shows that this PLACES outcome cannot identify a localized friction component.

### 4.5 Component decomposition: commute time dominates the MLE variance slope, but the ranking is estimator-dependent

**Table 5.** TCI component decomposition for routine checkup. Each row is a separate exposure model with the same I, exposure, and I × exposure mean specification and location-scale variance model. p-values are HC3 for θ3 and Hessian normal for γ1; bootstrap intervals use B = 2,000 (all draws met gradient tolerance). “Log-sq slope” is the auxiliary HC3 slope from regressing log(ε²) on exposure; it is sensitive to near-zero residuals and is not a substitute for the MLE slope. The final column gives BP/Levene p-values after adding ACS 2023 demographics (leverage-adjusted residuals; level components only).

| Component | Exposure | n | θ3 (HC3 p) | γ1 (p) | Bootstrap 95% CI | Log-sq slope (HC3 p) | BP p | Levene p | Raw IQR Q1 → Q4 | Post-demographic BP / Levene |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Commute time | Level | 136 | −.004 (.965) | −.684 (< .001) | [−1.149, −.416] | −.231 (.313) | < .001 | .001 | 4.525 → 2.225 (50.8% narrower) | .171 / .268 |
| Commute time | Change | 135 | −.047 (.485) | −.472 (.0006) | [−.965, +.005] | −.302 (.132) | .071 | .001 | 6.450 → 2.975 (53.9% narrower) | — |
| Poverty | Level | 136 | −.310 (< .001) | −.181 (.145) | [−.615, +.108] | −.385 (.016) | .416 | .032 | 4.475 → 2.400 (46.4% narrower) | .678 / .756 |
| Poverty | Change | 136 | +.162 (.162) | −.101 (.418) | [−.395, +.590] | +.197 (.386) | .642 | .601 | 2.425 → 3.575 (widened 47.4%) | — |
| Uninsurance | Level | 136 | −.158 (.024) | −.304 (.026) | [−.706, −.070] | −.526 (.050) | .324 | .285 | 4.700 → 2.200 (53.2% narrower) | .730 / .903 |
| Uninsurance | Change | 136 | +.114 (.107) | +.272 (.066) | [−.231, +.849] | +.117 (.514) | .410 | .382 | 2.625 → 5.075 (widened 93.3%) | — |
| Poverty + uninsurance | Level | 136 | −.246 (.0007) | −.154 (.209) | [−.505, +.124] | −.282 (.087) | .467 | .092 | 4.700 → 2.325 (50.5% narrower) | .674 / .283 |
| Poverty + uninsurance | Change | 136 | +.172 (.068) | +.018 (.868) | [−.342, +.683] | +.211 (.298) | .913 | .424 | 2.850 → 4.275 (widened 50.0%) | — |

The equal-weight TCI combines components that behave differently. Under the primary MLE location-scale specification, commute time has no intent interaction but a very large negative variance slope (γ1 = −.684, p < .001; bootstrap [−1.149, −.416]) and strong BP/Levene evidence. Its change version has a negative variance slope whose bootstrap interval reaches nearly zero. Poverty alone produces a negative interaction but no robust primary variance slope; its auxiliary log-squared slope is −.385 (p = .016). Uninsurance level has a negative interaction and a negative MLE variance slope (γ1 = −.304, p = .026; bootstrap [−.706, −.070]), though BP and Levene do not reject and its log-squared slope is −.526 (p = .050). Commute’s log-squared slope is not significant (−.231, p = .313). The auxiliary estimator therefore reverses the component ranking: commute dominates on the MLE slope, while poverty and uninsurance dominate on the log-squared slope. The poverty-plus-uninsurance composite reproduces the interaction (−.246, p = .0007) but not a robust variance slope; its bootstrap interval crosses zero, and BP and Levene are not significant. No single social component reproduces both the equal-weight interaction and its variance slope, and “commute alone” is estimator-dependent rather than established.

After adding the ACS 2023 demographic shares, all level-component interactions and residual-variance tests are null: commute interaction +.032 (p = .415) with BP p = .171 and Levene p = .268; poverty −.044 (p = .210) with BP .678/Levene .756; uninsurance −.006 (p = .897) with BP .730/.903; and poverty + uninsurance −.019 (p = .638) with BP .674/Levene .283. Commute’s demographic R² is only .242, so the loss of its variance slope is not because demographics explain commute itself; the shares absorb the outcome composition and the covariance between commute and the outcome. The poverty-plus-uninsurance composite narrows its raw IQR by 50.5% while its conditional variance slope is null; that raw IQR drop is not evidence of a narrower intent distribution, because LPA SD increases across its quartiles (4.24 to 5.40). The raw drop likely reflects mean shift and the bounded link rather than a structural ceiling.

This is a serious measurement problem. In the MLE specification the equal-weight TCI’s compression signal is carried mainly by commute time, whose interaction is null and whose negative variance slope is far larger than any social component; however, uninsurance also has a negative MLE slope, and the log-squared check favors poverty and uninsurance. Commute time can reflect car-dependent suburban morphology, not necessarily a transaction-cost barrier; high commute time can coexist with affluence and car ownership. Poverty and uninsurance are the components closest to the intended “structural friction,” and together they show slope attenuation without robust variance compression. The composite therefore does not establish a coherent structural-friction mechanism. This decomposition also illustrates why θ3 and γ1 must be tested separately: commute has γ1 < 0 with θ3 ≈ 0 in the MLE model; the poverty–uninsurance composite has θ3 < 0 with γ1 ≈ 0. The law-of-total-variance identity cautions against reading raw IQR as evidence of variance compression when Var(I | E) changes; the composite’s case makes that caution concrete.

### 4.6 PCA weighting, population weighting, spatial dependence, precision, and outlier sensitivity

**PCA.** In the pooled 2020-plus-2024 PCA, PC1 explains 50.3% of component variance (PC2 33.2%, PC3 16.6%). Signed loadings are commute −.180, poverty +.705, uninsurance +.686; absolute-normalized weights are .115, .449, and .437. Commute is weakly negatively correlated with poverty (−.118) and nearly uncorrelated with uninsurance (−.012), while poverty and uninsurance correlate at +.492. A 2020-baseline-only PCA gives PC1 = 51.3%, a signed commute loading of −.268, poverty +.698, uninsurance +.664, and absolute weights .165, .428, and .407. The components do not form a strong unidimensional scale, and the commute component gets little weight in absolute-loading versions.

Under signed PC1, the level variance slope is null (γ1 = −.050, p = .675; bootstrap [−.405, +.240]). Under absolute-loading PC1 it is weaker than the equal-weight estimate (γ1 = −.264, p = .038; bootstrap [−.579, +.026], which crosses zero). In the 2020-baseline-only PCA, the signed version is null (γ1 = +.007, p = .952), while the absolute version is −.325 (p = .011; bootstrap [−.656, −.041]). The 2020 absolute version retains a weak compression slope, but its magnitude is smaller than the equal-weight estimate and the signed version is null; the pooled absolute version crosses zero. These PCA results therefore do not reproduce the equal-weight variance compression robustly. The ΔTCI PCA interactions can even be positive (signed PC1 θ3 = +.197, p = .029), opposite the predicted attenuation sign, and all ΔTCI variance intervals cross zero. Compression is weighting-dependent.

**Population weighting.** Weighting by 2020 Census tract population strengthens the level interaction (θ3 = −.258, HC3 p = .0002) and gives γ1 = −.465 (bootstrap [−.865, −.241]). The ΔTCI interaction remains null (θ3 = −.014, p = .824), and its variance slope is negative (γ1 = −.266, p = .037) with a bootstrap interval that crosses zero ([−.764, +.117]). These weights are analytic population weights, not individual observations and not a model of residual variance scaling as 1/population. They do not address demographic composition.

**Spatial dependence.** Queen contiguity weights (row-standardized, 136 tracts, one connected component, no islands, mean 6.26 neighbors) give Moran’s I = .480 for checkup, .730 for LPA, .328 for 2024 TCI, and .160 for the main OLS residual of the unadjusted TCI 2024 checkup model (permutation p = .001–.003). The residual refers to that TCI 2024 model, not ΔTCI. Residual spatial dependence is present. Spatial-error ML models (Anselin, 1988) absorb it with λ = .395 (TCI, p = .0008) and λ = .449 (ΔTCI, p = .0001); the TCI interaction remains −.181 (p = .005), and ΔTCI remains +.054 (p = .375). The squared residual from that unadjusted TCI 2024 mean model has Moran’s I = −.018 (p = .495), so there is no detected spatial clustering of residual variance itself; a squared-residual Moran test was not run on the demographic-adjusted model. Nevertheless, the location-scale model is not spatially adjusted, and its p-values are not spatial-inference p-values. HC3 standard errors are also not spatially adjusted. The demographic-adjusted checkup residual still has Moran’s I = .102 (p = .019), and adding demographics to the spatial-error model reduces the interaction to .012 (p = .704; λ = .381, p = .0014). Spatial dependence attenuates under composition but does not vanish. The spatial-error results are the more appropriate mean-model sensitivity, not a variance-model test.

**PLACES MRP precision.** PLACES checkup and LPA are both MRP outputs. Their CI widths are strongly tied to modeled prevalence: checkup width versus checkup r = −.974, LPA width versus LPA r = .922. Widths rise with TCI (checkup r = .550; LPA r = .643), and the two widths correlate at .693. The sign of the width–prevalence correlation follows p(1 − p): checkup prevalence is above 50%, so higher prevalence narrows the binomial component; LPA prevalence is below 50%, so higher prevalence widens it. The Q4 checkup CI width of 7.76 pp implies an SE of about 1.98 pp (width / 3.92), larger than the observed Q4 checkup SD of 1.67 pp; the implied posterior variance (3.92) exceeds the total observed Q4 variance (2.78). This SE > SD pattern is characteristic of hierarchical shrinkage/MRP rather than an arithmetic error. The p(1 − p) link explains the sign and high linearity of the width–prevalence correlation, but not the full steeper spread: mean checkup prevalence falls from 73.6% in Q1 to 69.1% in Q4, so sqrt[p(1 − p)] increases only about 4.9%, whereas CI width increases about 12.9%. Adding checkup CI width to the OLS mean model reduces the level-TCI interaction to −.052 (p = .017), and adding both checkup and LPA widths reduces it to −.046 (p = .036). Variance-function models adding both widths were nonconvergent/unstable under collinearity and are not interpreted. CI width is not an independent confounder: it is an output of the same MRP model that produces the outcome, and conditioning on it is post-outcome. These specifications are stress tests of MRP dependence, not robustness or causal adjustment.

**Outlier and measurement error.** Tract 06019003401 is the tail case (anchored TCI 2024 z = +3.61; ΔTCI z = +3.17). Its components change by +8.8 minutes commute, −8.8 percentage points poverty, and +12.0 percentage points uninsured. The uninsured change has a 90% CI of [0.31, 23.69] percentage points; commute change CI [−3.72, 21.32] and poverty change CI [−29.11, 11.51]. The observed anchored raw ΔTCI is +4.80 units (z = +3.17); the v1 within-year raw value was +5.08. Monte Carlo propagation of ACS MOEs gives a median ΔTCI z of 2.35 (95% interval [−0.26, 4.66]) and median raw delta 4.00; 91.2% of draws place the tract in the top quartile and 30.1% above +3 SD. These lower medians arise because adding zero-mean noise to already-noisy ACS point estimates inflates the simulated cross-tract SDs and mechanically shrinks z-scores; clipping percentage components to [0, 100] and commute time to ≥ 0 also biases the 2020 uninsured rate upward near the boundary. The 30.1% figure is not a posterior probability that the true delta exceeds or falls below 3 SD. ACS noise also shifts both the interaction (unadjusted θ3 −.206 to MC median −.185) and the variance slope (unadjusted γ1 −.577 to MC median −.499); this is the same double-noising attenuation seen in Section 3.6, not movement toward a true parameter. The tract remains an outlier under measurement error, but its magnitude and quartile membership are uncertain. The boundary audit is not the explanation.

The ACS MOE propagation also gives median variance slopes of −.499 (95% interval [−.698, −.326]) for level TCI and −.300 ([−.585, −.082]) for ΔTCI, in 200 refits; the level interaction median is −.185 ([−.243, −.129]) and the ΔTCI interaction median is +.049 ([−.033, +.130]). Those 200 refits leave only about five draws in each tail, so the 2.5% and 97.5% endpoints are coarse Monte Carlo summaries. These intervals propagate ACS component MOEs only. They omit regression sampling error, model-specification uncertainty, and dependence across overlapping ACS vintages; for a difference, independent propagation is conservative. They show that ACS noise alone does not erase the unadjusted level slope; they do not rescue it from the demographic diagnostic. The main interaction HC3 CI is [−.357, −.056], not the narrower MC interval.

Dropping 06019003401 weakens the level interaction (θ3 = −.185, p = .019) but strengthens the variance slope (γ1 = −.604, p < .001); for ΔTCI the interaction stays null (+.088, p = .213) and the variance slope is −.469 (p = .0005). The outlier contributes to the interaction but does not create the variance-compression signal. It is not a boundary artifact. Its anchored raw 2020-to-2024 ΔTCI is +4.80 units; the v1 within-year raw value is +5.08, and neither is a 5.06-SD change.

### 4.7 Non-PLACES outcomes and the pattern across constructs

**Table 6.** Interaction and variance slopes across PLACES MRP and non-PLACES outcomes. θ3 is the intent × exposure interaction; γ1 is the location-scale variance slope. p-values are HC3 for θ3 and Hessian normal for γ1. Bootstrap intervals are percentile 95% CIs (B = 2,000; all draws met gradient tolerance). BP/Levene columns are raw residual-variance tests. Log-sq columns are auxiliary HC3 slopes from regressing log(ε²) on exposure; they are sensitive to near-zero residuals and are not substitutes for the MLE slope. All outcomes are oriented so higher is better; LBW, asthma, and CVD raw adverse indicators are sign-reversed before standardization. CVD raw-scale widening is not robust to log-scale or high-rate-tract sensitivity.

| Outcome | n (TCI / ΔTCI) | TCI θ3 (p) | TCI γ1 (p) [bootstrap 95% CI] | TCI log-sq (p) | TCI BP / Levene | ΔTCI θ3 (p) | ΔTCI γ1 (p) [bootstrap 95% CI] | ΔTCI log-sq (p) | ΔTCI BP / Levene |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PLACES routine checkup | 136 / 135 | −0.206 (.007) | −0.577 (< .001) [−.998, −.262] | −.136 (.583) | .026 / .049 | +0.055 (.455) | −0.376 (.0018) [−.894, +.058] | −.219 (.295) | .080 / .194 |
| PLACES dental visit | 136 / 135 | −0.064 (.0025) | −0.203 (.181) [−.595, +.228] | +.066 (.756) | .514 / .452 | −0.009 (.747) | −0.297 (.0115) [−.723, +.147] | −.326 (.060) | .094 / .092 |
| PLACES colorectal screening | 136 / 135 | −0.052 (.167) | −0.650 (< .001) [−1.036, −.195] | −.371 (.048) | .054 / .068 | +0.029 (.490) | −0.449 (.0009) [−.819, +.092] | +.071 (.821) | .077 / .684 |
| CalEnviroScreen low birth weight | 135 / 134 | −0.226 (.012) | +0.072 (.556) [−.281, +.302] | +.005 (.975) | .703 / .734 | −0.091 (.203) | +0.246 (.084) [−.226, +.767] | +.413 (.085) | .410 / .786 |
| CalEnviroScreen asthma ED rate | 136 / 135 | −0.043 (.380) | +0.107 (.356) [−.160, +.365] | +.172 (.315) | .290 / .851 | −0.015 (.823) | +0.197 (.117) [−.128, +.466] | −.035 (.884) | .102 / .886 |
| CalEnviroScreen CVD ED rate | 136 / 135 | −0.052 (.499) | +0.403 (.0006) [+.182, +.613] | +.511 (.0086) | .0017 / .026 | −0.038 (.627) | −0.115 (.288) [−1.021, +.177] | −.268 (.185) | .361 / .029 |

On the raw scale, low birth weight has a negative interaction but a positive variance slope, asthma is null, and CVD shows widening with level TCI (γ1 = +.403, p = .0006). CVD does not show compression in either direction; its ΔTCI variance slope is negative but non-significant. The LBW pattern demonstrates why slope attenuation and variance compression are not equivalent: its intent slope attenuates, but its dispersion does not narrow. These raw-scale results are not robust to mean–variance scaling. On the log scale, LBW γ1 is −.055 (p = .610); asthma γ1 is −.309 (p = .008), with interaction −.131 (p = .008), BP .016, and Levene .115; CVD γ1 is +.120 (p = .274; BP .210; Levene .330). On the square-root scale, LBW is +.014 (p = .900), asthma −.089 (p = .447), and CVD +.263 (p = .020; BP .016; bootstrap [.036, .465]). CVD’s raw widening also disappears after dropping the top 5% CVD tracts plus 06019003401 (n = 128; γ1 .206, p = .110; BP .235; Levene .987), but it persists when only 06019003401 is dropped (γ1 .413, p = .0007; BP .0026). The paired ΔTCI row for the same top-5%-plus-outlier trim (n = 127) gives γ1 = −.534 (p = .0017; bootstrap [−.937, −.033]; BP .077; Levene .008). That post-hoc trimmed slope is exploratory and inconsistent with the untrimmed, null ΔTCI slope and with BP p = .077; it should not be read as coherent compression. High-rate tracts, not the dynamic outlier alone, drive the raw widening. The CVD ΔTCI Levene test is .029 while BP is .361 and γ1 is −.115 (p = .288), so it is not a coherent compression signal. The auxiliary log-squared slopes are heterogeneous (Table 6): colorectal is −.371 (p = .048) and CVD is +.511 (p = .0086), while checkup, dental, and asthma are non-significant; these auxiliary slopes are sensitive to near-zero residuals and are not substitutes for the MLE estimate.

After demographic adjustment, LBW’s interaction remains negative (−.269, p = .012) but its residual variance is not compressed (leverage-adjusted BP .377; Levene .275); asthma is null (BP .833; Levene .498); CVD’s adjusted raw-scale interaction is null (+.078, p = .337), with leverage-adjusted BP .0045 and Levene .057, and its leverage-adjusted SD jumps from .550–.595 in Q1–Q3 to .888 in Q4. The adjusted log-scale CVD model, which converged, gives interaction +.040 (p = .608), BP .294, Levene .524, and a non-significant γ1 of .155 (p = .205). The .210 log-scale BP quoted above is the unadjusted CVD value, not the adjusted one. The non-PLACES results are therefore scale- and composition-dependent, and asthma’s log-scale slope is a candidate signal rather than a replication. None establishes a general compression pattern.

The PLACES outcome slopes cannot be counted as independent replications. They share the BRFSS source, demographic covariates, county poverty, and MRP architecture. Demographic adjustment removes the checkup interaction and residual variance, dental is marginal, and colorectal was already null; the three outcomes therefore do not corroborate one another. The most parsimonious reading is that the apparent compression is specific to PLACES MRP preventive outcomes and their composition, not a universal behavioral law. The non-PLACES indicators are not direct adherence measures, so they are not a direct test of ICAM; as distributional probes, they still qualify any claim that structural friction generally compresses health-related distributions.

### 4.8 Four contrasting tract archetypes

**Table 7.** Illustrative tract archetypes. Residuals are raw percentage-point deviations from the unadjusted mean model with intent, TCI 2024, and their interaction; they are not causal effects. Predicted checkup is from that unadjusted mean model. All four are illustrative, not formal case selections.

| Role | Tract | TCI z | ΔTCI z | Poverty rate 2020 → 2024 | Poverty count 2020 → 2024 | Checkup % (95% CI) | Predicted % | Residual (pp) | LPA 2024 | Less than HS | Uninsured 2024 | Commute 2024 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a. Low friction / wide dispersion | 06019004301 | −1.52 | 0.11 | 1.9 → 5.9 (+4.0 pp) | 83 → 255 (+207%) | 79.7 (76.8–82.6) | 75.3 | +4.35 | 19.0 | 4.4 | 2.3 | 19.3 |
| b. High friction / compressed outcome | 06019000400 | 2.13 | 0.28 | 49.5 → 41.4 (−8.1 pp) | 2,798 → 2,279 (−18.5%) | 67.5 (63.5–71.7) | 68.6 | −1.05 | 47.3 | 40.6 | 14.1 | 25.1 |
| c. Falling poverty rate + rising ΔTCI | 06019003401 | 3.61 | 3.17 | 38.4 → 29.6 (−8.8 pp) | 1,289 → 1,315 (+2.0%) | 71.2 (67.6–75.0) | 68.6 | +2.58 | 42.3 | 28.9 | 17.2 | 35.4 |
| d. High friction + candidate positive deviant | 06019002903 | 2.51 | 1.66 | 46.5 → 31.4 (−15.1 pp) | 1,744 → 1,130 (−35.2%) | 70.6 (66.9–74.2) | 68.7 | +1.95 | 38.6 | 24.6 | 5.0 | 38.3 |

Archetype (a) is a low-friction tract in the widest TCI quartile, with checkup 79.7% and a positive residual of 4.35 pp. Archetype (b) is a high-friction tract in the narrowest quartile, with checkup 67.5% and a residual of −1.05 pp. Archetype (c) is the dynamic outlier: its poverty rate fell 8.8 pp while uninsurance rose from 5.2% to 17.2% and commute rose from 26.6 to 35.4 minutes; its checkup is 71.2% and its residual is positive (+2.58 pp). Archetype (d) is high-friction but has checkup 70.6% and a positive residual (+1.95 pp), with a relatively low uninsured rate of 5.0% and a less-than-high-school share of 24.6% despite a long commute. Its poverty rate fell 15.1 pp and its poverty count fell 35.2%, so the rate and count agree here; in tract c the rate fell while the count rose.

The positive residuals are weaker evidence than the table alone suggests. The mean-model predictions for b, c, and d lie inside the PLACES observed-checkup 95% CIs (b 68.6 inside 63.5–71.7; c 68.6 inside 67.6–75.0; d 68.7 inside 66.9–74.2); only a’s prediction lies outside its CI. Approximating the PLACES SE as CI width / 3.92, residual-to-SE ratios are +2.94 for a, −0.50 for b, +1.37 for c, and +1.05 for d. The PLACES CI is not a prediction interval for the mean model, but the ratios confirm that the c and d residuals are small relative to observed-estimate uncertainty. Tracts c and d are therefore candidate positive deviants, not established ones. The archetypes show heterogeneity in high-friction places, but they do not establish a sorting wedge or a positive-deviance mechanism. The measurable difference in d is its lower uninsurance; the others are candidates for unmeasured buffering.

The earlier draft treated 06019003401 as an exemplar of “mechanistic collapse.” In the revised pilot, that tract is a dynamic outlier with a positive checkup residual relative to the model. It is not a tract where all behavior is compressed. A low-friction tract (a) has the widest diffusion, a high-friction tract (b) has the narrowest quartile dispersion, and two high-friction tracts (c and d) have positive residuals. This mixed pattern is exactly why the two-sided question must be kept open. The raw quartile IQR difference (a at Q1 5.475; b–d at Q4 1.975) is also the unadjusted dispersion pattern that disappears in residual variance after demographic adjustment; it cannot be read as a structural-friction result.

### 4.9 County prenatal-care benchmark and data gaps

California Department of Public Health (n.d.) data distributed through Healthy Fresno County Data report 84.3% early prenatal care for 2021–2023 (95% CI 83.4–85.2), 86.1% for 2020–2022 (85.2–87.0), and 88.0% for 2015–2017. In 2020–2022, the county education gradient is 93.4% for college graduates, 87.6% for some college, 84.3% for high-school graduates, and 78.7% for less than high school. This is a non-modeled administrative benchmark and shows that a mean education gradient persists in a behaviorally relevant outcome. It does not test tract-level variance because the series is county-level only. The absence of a tract-level prenatal-care timing series is a data limitation, not a null result.

Tract-level preventable-ED and prenatal-care timing data were not available in the sources used. The available non-PLACES tract outcomes are birth and ED indicators; the available non-modeled behavioral outcome is county-level. This limits the test of the ICAM to what the public data permit. A future individual-level study should prioritize direct intent, direct behavior, and administrative outcomes that are not MRP-modeled.

### 4.10 Answer to the two-sided question

The evidence does not support a confirmatory answer in either direction:

- **Level TCI and PLACES routine checkup:** the unadjusted pattern is a negative intent × exposure interaction and narrower quartile dispersion. It is not robust to demographic composition: ACS 2023 shares explain 90.2% of checkup variance; after adjustment θ3 = +.008 (p = .833), residual SD is flat across quartiles, and BP/Levene do not reject. The apparent compression cannot be separated from demographic composition and PLACES MRP architecture, and is not evidence of localized structural friction.
- **ΔTCI:** no robust slope attenuation and no robust compression. The unadjusted interaction is positive and null; the variance slope’s bootstrap interval crosses zero; PCA and population-weighted versions do not rescue it. Demographic adjustment leaves it null.
- **Components:** under the primary MLE specification the variance slope is largest for commute time, which has no interaction, but uninsurance also has a negative MLE slope and the auxiliary log-squared slopes favor poverty and uninsurance; the poverty–uninsurance composite has the interaction but no robust variance slope. No single social component reproduces both, and the component ranking depends on the variance estimator. After demographic adjustment, every level-component interaction and residual-variance test is null, and LPA SD does not narrow across poverty–uninsurance quartiles. The composite’s apparent compression is not a coherent structural-friction signal.
- **PCA and precision:** signed PC1 eliminates the variance slope; absolute PC1 only weakly reproduces it; 2020-baseline PCA behaves similarly. MRP CI widths are post-outcome, depend on p(1 − p), and shrink the interaction under stress-test adjustment. MRP circularity is material.
- **Non-PLACES outcomes:** scale-dependent. LBW shows attenuation without compression; CVD widens on the raw scale but not after log transformation or dropping high-rate tracts; asthma is null on the raw scale but compresses on the log scale. No consistent compression pattern emerges. The PLACES outcome slopes are not independent replications because they share the same demographic and MRP architecture.
- **Positive deviants:** high-friction tracts c and d have positive residuals, but the mean-model predictions for b, c, and d lie inside the PLACES observed-checkup CIs. These are candidates, not proof of a sorting wedge. A low-friction tract has wide dispersion, but the same raw quartile pattern is composition-driven.
- **Boundary and outlier:** the outlier is not a 2010-boundary artifact; its magnitude is uncertain under ACS MOEs; dropping it weakens the interaction but strengthens the variance slope. The outlier does not create the variance signal.

Thus, after the demographic diagnostic, the pilot does not adjudicate between the structural-ceiling and sorting-wedge mechanisms. The unadjusted PLACES compression signal cannot be separated from demographic composition; adjusted residual dispersion is flat; the dynamic measure is null; component decomposition does not support the composite; and non-PLACES results are scale-dependent with no consistent compression pattern. The ICAM’s individual-level variance-compression claim remains untested. The strongest empirical conclusion is negative and methodological: PLACES MRP estimates cannot serve as an independent test of tract-level variance compression. Policy and theory should treat the evidence as provisional.

## 5. Discussion

### 5.1 What the theory gains and what it still lacks

The paper’s theoretical contribution is the distinction between slope attenuation and distributional compression. The earlier version treated a negative interaction as proof that individual differences no longer mattered. That inference is invalid: a negative interaction describes how the intent slope changes with exposure, not how wide the outcome distribution is. The revised pilot shows why the distinction matters: LBW has a negative interaction but a positive variance slope; CVD shows scale-dependent widening without a significant raw-scale interaction; PLACES checkup has both negative before demographic adjustment, but the variance pattern disappears when composition is modeled. These are different empirical patterns, and only a direct variance model can separate them—even though that model can still be confounded by outcome composition.

The empirical result should be read carefully. The model’s variance prediction is not supported by the pilot’s PLACES checkup outcome once demographic composition is modeled. That is not a rejection of structural friction or of fundamental cause theory. It is a rejection of the earlier claim that this pilot established ICAM. The theory remains plausible: structural conditions can regulate both means and distributions, and the direct variance models do show that variance behavior differs across constructs. What the pilot lacks is an independent behavioral outcome that is not generated by the same MRP architecture as the exposure’s social components.

The linear ICAM has a further theoretical limitation. Beyond TC* = β1/β3, the marginal effect becomes negative rather than leveling off at zero. That is a sign reversal, not a saturating ceiling. The baseline model is therefore best treated as a local approximation within the positive-elasticity domain; a bounded or nonlinear interaction is required to represent saturation without a sign reversal. The earlier draft’s “constraint-saturated regime” language implied a plateau that the algebra does not deliver. This should be corrected before the model is used for policy thresholds.

Fundamental cause theory is consistent with variance regulation, but this pilot cannot establish it (Link & Phelan, 1995; Phelan et al., 2010). The theory predicts that resources shape both means and distributions; the empirical pattern here shows that distributional compression is outcome- and measurement-specific, and that the apparent checkup signal cannot be separated from composition. The non-MRP results are scale-dependent rather than uniformly negative: LBW shows attenuation without compression, asthma compresses on a log scale, and CVD’s raw widening disappears on a log scale or after dropping high-rate tracts. They do not establish universal compression and suggest that functional form and measurement scale matter as much as the construct. Future work should test whether variance effects are construct- and scale-specific rather than global.

### 5.2 Measurement lessons: TCI, ΔTCI, and MRP

The equal-weight TCI is transparent, but it is not a coherent structural-friction scale. PC1 explains only 50.3% of variance in the pooled PCA and 51.3% in the 2020 baseline; commute time loads negatively and gets little weight in absolute-loading versions. More importantly, in the primary MLE specification before demographic adjustment the variance slope is largest for commute time, while the poverty–uninsurance composite produces the interaction but not a robust variance slope; uninsurance also has a negative MLE slope, and auxiliary log-squared slopes favor poverty and uninsurance over commute. The component ranking is therefore estimator-dependent. After demographic adjustment every level-component interaction and residual-variance test is null. Commute time can reflect car-dependent suburban morphology as well as access friction, so the composite’s MLE variance signal cannot be read as a pure transaction-cost effect. The TCI is a policy-facing composite, not a psychometric scale; it should be reported with component correlations, weighting choices, and rank stability. The ΔTCI is valuable because it separates change from static disadvantage, but the ACS 5-year windows overlap and the difference is a release-to-release contrast, not an annual flow.

PLACES MRP is the central measurement problem. Checkup and LPA are both MRP outputs from BRFSS with shared covariates; their CI widths are strongly tied to modeled prevalence and rise with TCI. More fundamentally, PLACES uses county poverty and county/state random effects that are constant within Fresno County, so tract variation is chiefly poststratification over demographic composition. ACS 2023 demographic shares explain 90.2% of checkup variance, 90.1% of dental and colorectal variance, 93.7% of LPA variance, and 51.4% of TCI variance; ten-fold CV R² is .863, .867, .875, .915, and .386 for those outcomes. They also explain 36.9% of LBW, 70.1% of asthma, and 61.7% of CVD variance. After adding those shares, the checkup interaction and residual-variance differences are null; dental is marginal and colorectal was already null. The adjusted PLACES mean models have VIF(I) = 17.58 for TCI 2024 and 16.10 for ΔTCI, so intent cannot be cleanly separated from composition. The direct variance model is less circular than the intent interaction because it uses the outcome distribution rather than the intent proxy, but it still uses MRP point estimates; its unadjusted γ1 also disappears under composition. The non-PLACES outcomes are scale- and composition-dependent and show no consistent compression pattern, which is consistent with a measurement-architecture limitation rather than a universal behavioral law.

The right conclusion is not “the theory is false” or “the theory is proven,” but “these tract-level data cannot separate the model from its measurement architecture.” The Fresno pilot is therefore a cautionary methods illustration with a largely negative empirical result. A direct, non-MRP behavioral outcome at tract level is needed before PLACES estimates can be used to test localized variance compression. The outlier is not a boundary artifact, but its magnitude is noisy: the uninsured change has a 90% CI that nearly reaches zero. A policy that targets high ΔTCI tracts must account for measurement uncertainty, not treat a point estimate as an oracle.

### 5.3 Policy implications under both outcomes

The two-sided question has two policy branches.

**If compression is real (structural ceiling).** High-friction places may show diminishing returns from education-only or information-only outreach because the marginal conversion of intent into action is suppressed. Policy should prioritize reducing the transaction-cost components themselves—transit access, insurance coverage, and financial barriers—and should evaluate interventions on both means and variance. High ΔTCI tracts deserve monitoring, but not automatic resource allocation based on a noisy index. A compression finding also implies that “average treatment effects” may be low in high-friction places; null outreach results should not be read as bad messaging without checking structural constraints.

**If dispersion is flat or widens (sorting wedge).** High-friction places contain heterogeneous subgroups, including positive deviants and people with buffering assets. Education and information may still work for those subgroups; broad withdrawal of outreach would be unjustified. Policy should identify positive deviants, measure within-tract variation, and combine structural friction reduction with targeted support. Positive deviance approaches (Marsh et al., 2004) are relevant here, but they must be tested rather than assumed. A widening distribution also signals that some residents are adapting while others are not; equity policy should not treat high-friction places as homogeneous.

The current pilot does not choose between these branches; in fact, its unadjusted PLACES compression signal should not be used to justify either a structural-ceiling reallocation or withdrawal of outreach. A policy that is robust to both possibilities should (1) reduce measurable friction, (2) retain targeted education and outreach rather than withdraw it, (3) monitor ΔTCI with its measurement uncertainty, (4) measure within-tract variance, and (5) evaluate interventions with designs that distinguish mean shifts from distributional shifts. Positive deviance should be treated as a hypothesis to test, not as a label inferred from tract residuals. Structural-friction reduction and targeted outreach also compete for fixed resources; jurisdictions should weigh relative costs and evidence rather than assume both are always jointly feasible. The two-sided test is valuable precisely because it prevents a one-size-fits-all conclusion.

### 5.4 Limitations

This is an ecological analysis of 136 tracts in one city, subject to the ecological fallacy (Robinson, 1950). It cannot identify individual-level latent propensity, individual-level variance, or causal effects. Tract-level dispersion is **between-tract** dispersion of modeled prevalence, not within-tract individual variance, and modeled prevalence itself is an MRP output. The ICAM’s individual-level variance claim is therefore untested; this is the most important limitation. The intent proxy is physical inactivity behavior, not volition, and it is MRP-modeled with the outcome. The outcome and intent share BRFSS, ACS, county poverty, and demographic composition; LPA is 93.7% explained by ACS demographics, so the intent regressor is not independent of composition. PLACES cannot detect local intervention effects and is not intended for policy evaluation (CDC, 2025b). The demographic adjustment is a diagnostic, not a causal control; adding ACS shares changes the estimand from localized friction to friction beyond poststratification composition, and it cannot separate pure MRP mechanics from genuine demographic and fundamental-cause stratification. The 12 demographic predictors have VIF max 7.55; in the adjusted PLACES models VIF(I) = 17.58 for TCI 2024 and 16.10 for ΔTCI, consistent with LPA’s .937 demographic R². Checkup demographic R² is .902 with 10-fold CV R² .863. The demographic-adjusted location-scale optimizations terminated with precision loss and unusable Hessian covariance, so leverage-adjusted residual BP/Levene tests are the reliable adjustment diagnostic.

The TCI is an equal-weight composite of commuting, poverty, and uninsurance, not a validated individual transaction-cost measure. Commute time excludes non-workers and can reflect car-dependent suburban morphology; poverty and insurance use different ACS universes. The 5-year ACS windows overlap. For ΔTCI differences, independent-error Monte Carlo is conservative because positive covariance reduces Var(ΔX); for the pooled 2020+2024 PCA, treating overlapping rows as independent is optimistic, which is why the 2020-baseline PCA is reported. Spatial dependence is present; the variance model is not spatially adjusted, although the squared-residual Moran check on the unadjusted TCI 2024 checkup model does not detect spatial clustering. The demographic-adjusted checkup residual still has Moran’s I = .102 (p = .019), and the adjusted spatial-error interaction is .012 (p = .704). Spatial-error ML was applied to the checkup mean models but not to the non-PLACES outcomes. The bootstrap intervals are percentile intervals (B = 2,000), γ1 p-values use the Hessian approximation, the sample is small, multiple outcomes are exploratory, the analysis is not pre-registered, and no multiplicity correction is applied. The linear ICAM is only a local approximation and the threshold is not estimated. The dynamic ΔTCI is a release-to-release contrast, not an annual change. The non-PLACES outcomes are birth and ED indicators, not direct adherence; their variance estimates are scale- and composition-dependent (LBW null, asthma log-scale compression, CVD raw widening that does not survive log transformation, and the adjusted log-scale CVD model is null). The ED indicators draw on administrative and some Tracking California spatial data (Tracking California, n.d.-a, n.d.-b), and the CalEnviroScreen data dictionary does not list indicator-specific data years for LBW, asthma, or CVD. The county prenatal-care benchmark cannot test tract variance. The 2020–2024 panel cannot test a 2010-to-2020 boundary transition; that requires the relationship file. PLACES 2025 is based on 2023 BRFSS (2022 for dental and colorectal), while the 2024 ACS vintage covers 2020–2024; exposure and outcome do not have a strict temporal order, so the associations are descriptive. The model’s “structural friction” label is descriptive, not a new construct; no claim of coinage is made. Finally, the analysis uses public aggregate data and cannot address individual consent, access, or confidentiality; no individual-level data were accessed.

### 5.5 Future validation

A serious test of ICAM requires individual-level longitudinal data with direct measures of intent, behavior, and transaction costs. A probability panel with GPS travel logs, income-adjusted fares, insurance status, and time-to-care can separate measurement from latent propensity. A hierarchical model with random intercepts and a nonlinear, bounded interaction should estimate β1, β2, β3, and the threshold; Gelman and Hill (2007) provide the modeling architecture, but the estimand must be declared before fitting. A rollout of mobile clinics or transit improvements can provide exogenous variation in transaction costs, but only if assignment is not targeted to the highest-need places; difference-in-differences, instruments, or regression discontinuity with verified parallel trends are needed. Pre-registered tests should specify primary outcome, primary exposure, and whether mean and variance are co-primary.

Local analyses should stop using PLACES MRP estimates as independent tests of tract-level structural friction when the exposure and outcome share demographic and county inputs. They should use a tract-level non-MRP behavioral series, a tract-level prenatal-care timing series, or direct individual-level data, and should model demographic composition separately rather than letting it absorb the exposure. External validation across cities and across 2010-to-2020 boundaries (using the relationship file) would test generalization. Until such data exist, the Fresno pilot’s main lesson is that an apparent compression signal can be generated by the measurement architecture itself.

## 6. Conclusion

The revised paper makes four contributions. First, it clarifies that slope attenuation and variance compression are different claims; a negative interaction is not proof of a structural ceiling. Second, it operationalizes a dynamic, 2020-anchored ΔTCI and states a directly falsifiable, two-sided question. Third, it shows that the apparent compression in PLACES routine checkup cannot be separated from demographic composition and MRP architecture: ACS 2023 demographic shares explain 90.2% of checkup variance, and the checkup interaction and residual-variance differences disappear after adjustment. Fourth, under the primary MLE specification the equal-weight TCI’s variance signal is largest for commute time, while the poverty–uninsurance composite has the interaction but not a robust variance slope; uninsurance also has a negative MLE slope, and auxiliary log-squared checks favor poverty and uninsurance. After demographic adjustment all level-component variance tests are null, and non-PLACES results are scale- and composition-dependent: LBW shows attenuation without compression, asthma compresses on the log scale, and CVD’s raw widening does not survive log transformation or its adjusted log-scale model. The earlier pilot’s central numbers reproduce, but its “proven” compression claim, its +5.06-SD outlier, its 18% overlap, and its “8.8% poverty reduction” interpretation do not.

The appropriate conclusion is conditional and provisional. Structural friction remains a plausible theoretical account, but the current tract-level evidence does not establish the ICAM’s individual-level variance claim and cannot adjudicate between a structural ceiling and a sorting wedge. The most defensible reading is that the PLACES checkup compression signal cannot be separated from demographic composition, not that it identifies localized friction. Policy should be robust to both possibilities: reduce measurable friction, retain targeted education where it is likely to work, monitor ΔTCI with uncertainty, measure variance, and test interventions directly. The Fresno pilot is useful because it shows what the theory can and cannot be asked to prove, and why an ecological MRP outcome cannot settle it.

## References

Ai, C., & Norton, E. C. (2003). Interaction terms in logit and probit models. *Economics Letters, 80*(1), 123–129. https://doi.org/10.1016/S0165-1765(03)00032-6

Anselin, L. (1988). *Spatial econometrics: Methods and models*. Kluwer Academic Publishers.

Baicker, K., Mullainathan, S., & Schwartzstein, J. (2015). Behavioral hazard in health insurance. *The Quarterly Journal of Economics, 130*(4), 1623–1667. https://doi.org/10.1093/qje/qjv029

Breusch, T. S., & Pagan, A. R. (1979). A simple test for heteroscedasticity and random coefficient variation. *Econometrica, 47*(5), 1287–1294. https://doi.org/10.2307/1911963

Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the equality of variances. *Journal of the American Statistical Association, 69*(346), 364–367. https://doi.org/10.1080/01621459.1974.10482955

California Department of Public Health. (n.d.). *Mothers who received early prenatal care* [Indicator]. Healthy Fresno County Data. Retrieved December 18, 2026, from https://www.healthyfresnocountydata.org/indicators/index/view?indicatorId=325&localeId=247

Centers for Disease Control and Prevention. (2025a). *PLACES methodology*. https://www.cdc.gov/places/methodology/index.html

Centers for Disease Control and Prevention. (2025b). *PLACES: Local data for better health, census tract data, 2025 release* [Data set]. https://data.cdc.gov/500-Cities-Places/PLACES-Local-Data-for-Better-Health-Census-Tract-D/cwsq-ngmh/about_data

Gelman, A., & Hill, J. (2007). *Data analysis using regression and multilevel/hierarchical models*. Cambridge University Press.

Harvey, A. C. (1976). Estimating regression models with multiplicative heteroscedasticity. *Econometrica, 44*(3), 461–465. https://doi.org/10.2307/1913974

Herd, P., & Moynihan, D. P. (2019). *Administrative burden: Policymaking by other means*. Russell Sage Foundation.

Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: A review and recent developments. *Philosophical Transactions of the Royal Society A, 374*(2065), 20150202. https://doi.org/10.1098/rsta.2015.0202

Koenker, R. (1981). A note on studentizing a test for heteroscedasticity. *Journal of Econometrics, 17*(1), 107–112. https://doi.org/10.1016/0304-4076(81)90062-2

Link, B. G., & Phelan, J. (1995). Social conditions as fundamental causes of disease. *Journal of Health and Social Behavior, 35*, 80–94. https://doi.org/10.2307/2626958

Marsh, D. R., Schroeder, D. G., Dearden, K. A., Sternin, J., & Sternin, M. (2004). The power of positive deviance. *BMJ, 329*(7475), 1177–1179. https://doi.org/10.1136/bmj.329.7475.1177

Moynihan, D. P., Herd, P., & Harvey, H. (2015). Administrative burden: Learning, psychological, and compliance costs in citizen-state interactions. *Journal of Public Administration Research and Theory, 25*(1), 43–69. https://doi.org/10.1093/jopart/muu009

Office of Environmental Health Hazard Assessment. (2026). *CalEnviroScreen 5.0*. https://oehha.ca.gov/calenviroscreen/report/calenviroscreen-50

Phelan, J. C., Link, B. G., & Tehranifar, P. (2010). Social conditions as fundamental causes of health inequalities: Theory, evidence, and policy implications. *Journal of Health and Social Behavior, 51*(Suppl. 1), S28–S40. https://doi.org/10.1177/0022146510383498

Robinson, W. S. (1950). Ecological correlations and the behavior of individuals. *American Sociological Review, 15*(3), 351–357. https://doi.org/10.2307/2087176

Shah, A. K., Mullainathan, S., & Shafir, E. (2012). Some consequences of having too little. *Science, 338*(6107), 682–685. https://doi.org/10.1126/science.1222426

Thaler, R. H., & Sunstein, C. R. (2008). *Nudge: Improving decisions about health, wealth, and happiness*. Yale University Press.

Tracking California. (n.d.-a). *Asthma*. Retrieved December 18, 2026, from https://trackingcalifornia.org/ncdm_asthma

Tracking California. (n.d.-b). *Heart attacks*. Retrieved December 18, 2026, from https://trackingcalifornia.org/topics/heart-attacks

U.S. Census Bureau. (2025). *American Community Survey 5-year estimates, 2016–2020 through 2020–2024 releases* [Data set]. https://www.census.gov/data/developers/data-sets/acs-5year.html

U.S. Census Bureau. (n.d.). *2020 census tract relationship files* [Data set]. https://www.census.gov/geographies/reference-files/time-series/geo/relationship-files.2020.html

Zhang, X., Holt, J. B., Yun, S., Lu, H., Greenlund, K. J., & Croft, J. B. (2015). Validation of multilevel regression and poststratification methodology for small area estimation of health indicators from the Behavioral Risk Factor Surveillance System. *American Journal of Epidemiology, 182*(2), 127–137. https://doi.org/10.1093/aje/kwv002

## Data and code availability

The analysis code, derived tract-level data, figures, and regression outputs are available in the project repository: https://github.com/Central-California-Health-Foundation/The-Structural-Friction-Model. Original sources are CDC PLACES 2025, the U.S. Census Bureau ACS 5-year estimates (including the ACS 2023 demographic extract) and census-tract relationship files, OEHHA CalEnviroScreen 5.0, CDPH Healthy Fresno County Data, and Tracking California. No individual-level records were accessed. No database or API credentials are stored in the repository or in the reported files.

## Ethics and funding

This analysis used publicly available aggregate data; it is not human-subjects research involving identifiable individuals. The author is affiliated with the Central California Health Foundation. No external funding was documented for this analysis; no other competing interests were identified.

## Figures

![Figure 1. Illustrative ICAM relationships](outputs/figures/fig1_icam_concept.png)

**Figure 1.** Illustrative ICAM relationships for β0 = logit(0.70), β1 = 1.0, β2 = 0.5, β3 = 0.5, and V ~ N(0,1). Panel A shows the mean marginal effect of latent propensity; panel B shows dispersion (SD) of predicted probabilities across latent V, not the full Bernoulli outcome variance. The dotted line in panel B marks where mean predicted prevalence crosses .50 (TC ≈ 1.70), where p(1 − p) peaks; TC* = β1/β3 = 2.0 marks the positive-elasticity boundary and a sign reversal, not a literal saturation plateau. These are illustrative parameter values, not estimates from the pilot.

![Figure 2. TCI and ΔTCI maps](outputs/figures/fig2_tci_maps.png)

**Figure 2.** 2020-anchored TCI in 2024 (A) and ΔTCI from 2020 to 2024 (B) across Fresno city census tracts. The black outline marks tract 06019003401, the dynamic outlier discussed in the text. The ΔTCI map has one missing tract (06019000602, missing commute time); it is shown in gray. These are descriptive maps, not causal surfaces.

![Figure 3. Variance slopes across outcomes](outputs/figures/fig3_variance_forest.png)

**Figure 3.** Location-scale variance slopes γ1 with percentile bootstrap 95% CIs (B = 2,000) for PLACES MRP outcomes and non-PLACES birth/ED outcomes. Negative γ1 indicates compression; positive γ1 indicates widening. Outcomes are standardized and oriented so higher means better; LBW, asthma, and CVD raw adverse indicators are sign-reversed before standardization. The figure is descriptive; p-values are not multiplicity-adjusted.

![Figure 4. Dispersion and archetypes](outputs/figures/fig4_dispersion_archetypes.png)

**Figure 4.** (A) Raw routine-checkup dispersion by TCI quartile; (B) tract-level checkup versus TCI with four illustrative archetypes labeled and PLACES 95% CI error bars. Panels are descriptive. The boxplot uses raw percentage-point values; the scatter uses standardized TCI and raw checkup prevalence. The mean-model predictions for b, c, and d lie inside their PLACES observed-checkup 95% CIs; c and d have positive residuals and are candidate positive deviants. The archetypes are selected illustrations, not formal case-selection inference.

![Figure 5. Raw vs demographic-adjusted dispersion](outputs/figures/fig5_adjusted_dispersion.png)

**Figure 5.** (A) Raw routine-checkup IQR by TCI quartile; (B) leverage-adjusted residual SD (e_i / √(1 − h_ii)) by TCI quartile after adding ACS 2023 demographic shares, with adjusted BP p = .940 and Levene p = .677. The raw quartile narrowing does not survive demographic adjustment.

## Appendix A. Detailed reproducibility notes

The regression-output file contains the full numeric record for every model reported in the text: the v1 reproduction, primary models, component decomposition, demographic composition and adjusted PLACES models, pooled and 2020-baseline PCA, PLACES precision sensitivity, spatial diagnostics (including squared-residual Moran tests), outcome models, outlier MOE/Monte Carlo results, population-weighted models, drop-outlier models, archetypes, descriptive statistics, and the county prenatal-care benchmark. The v2 analysis uses Python (pandas, NumPy, SciPy, statsmodels, GeoPandas, PySAL/esda, spreg) and the derived data extracts in the repository’s `data/` directory, including the ACS 2023 demographic shares.

Three details are worth repeating here. First, the 06019003401 outlier is not a boundary artifact: 2010 tract 06019003400 split into 2020 tracts 06019003401 and 06019003402 with matching areas, and all 2020–2024 ACS vintages use the 2020 tract geography. Second, the prior draft’s 18% overlap figure is not recoverable under rate, count, complete-case, or all-tract definitions; the corrected overlap is 42.2% (poverty count) or 43.8% (poverty rate), while 50.4% of common tracts had a positive within-year ΔTCI and 40.0% had a positive anchored ΔTCI. Third, every bootstrap uses B = 2,000; the regression output records gamma1_boot_n_ok for every row, including PCA, population-weighted, logit, scale, and trimmed CVD models, and all 2,000 draws met the gradient tolerance. The Monte Carlo refits interactions and variance slopes in 200 draws. These are corrections and diagnostics, not refinements of the original confirmatory conclusion.

## Appendix B. Demographic diagnostic details

The demographic-only and adjusted models use 12 non-redundant ACS 2023 5-year predictors, with one reference category per additive share; p = 12, demographic-only residual df = 123 (LBW n = 135, df = 122), and adjusted residual df = 120 (ΔTCI n = 135, df = 119). The maximum VIF is 7.55. In the adjusted PLACES mean models, VIF(I) = 17.58 for TCI 2024 and 16.10 for ΔTCI, VIF(E) = 2.35 and 1.07, and VIF(I × E) = 1.55 and 1.08; LPA’s .937 demographic R² implies VIF(I) ≥ 15.9 before E and the interaction entry. **Table B1** lists every predictor, reference, mean, SD, and range; **Table B2** reports adjusted coefficients, SEs, 95% CIs, R², and CV R²; **Table B3** reports leverage-adjusted residual SDs and variance tests. All six PLACES-adjusted location-scale optimizations returned precision-loss status, so their adjusted γ1 values are shown with a dagger but not interpreted. Leverage-adjusted residual SD is the SD of e_i / √(1 − h_ii), not e_i / (s√(1 − h_ii)); it remains in outcome-standardized units. Full adjusted models for LBW, asthma, and CVD, plus logit and log/sqrt checkup models, are in the regression-output file.

**Table B1.** ACS 2023 5-year demographic predictors used in the PLACES composition diagnostic.

| Variable | Label (reference category) | Mean | SD | Min | Max |
|---|---|---:|---:|---:|---:|
| pct_female | % female (reference: male) | 50.05 | 4.32 | 22.3 | 60.1 |
| pct_under18 | % under 18 (reference: 65+) | 27.12 | 6.73 | 0.4 | 40.5 |
| pct_age18_24 | % ages 18–24 (reference: 65+) | 10.16 | 7.47 | 3.2 | 83.0 |
| pct_age25_44 | % ages 25–44 (reference: 65+) | 28.79 | 6.08 | 12.3 | 52.4 |
| pct_age45_64 | % ages 45–64 (reference: 65+) | 20.58 | 4.56 | 2.8 | 33.9 |
| pct_black | % Black (reference: White non-Hispanic) | 5.96 | 5.26 | 0.0 | 29.6 |
| pct_asian | % Asian (reference: White non-Hispanic) | 12.29 | 9.14 | 0.1 | 42.6 |
| pct_hispanic | % Hispanic (reference: White non-Hispanic) | 51.82 | 17.17 | 14.2 | 88.1 |
| pct_other_race | % other race (reference: White non-Hispanic) | 4.26 | 2.88 | 0.0 | 14.3 |
| pct_less_hs | % less than high school (reference: bachelor+) | 21.38 | 13.95 | 0.0 | 53.8 |
| pct_hs_or_ged | % high school or GED (reference: bachelor+) | 23.27 | 7.50 | 3.5 | 43.3 |
| pct_some_college_or_assoc | % some college or associate degree (reference: bachelor+) | 31.77 | 6.53 | 16.8 | 47.1 |

Note. The extreme pct_age18_24 value is 83.0% in one tract, illustrating how strongly some demographic shares vary across Fresno tracts.

**Table B2.** Adjusted PLACES coefficient estimates. All models add the 12 predictors to the I, E, and I × E mean specification; SEs, 95% CIs, and p-values are HC3 and use the normal (z) approximation.

| Outcome | Exposure | n / df | δ1 (SE; p) [95% CI] | δ2 (SE; p) [95% CI] | θ3 (SE; p) [95% CI] | R² (adj.; CV) | γ1 adj. (p)† |
|---|---|---|---:|---:|---:|---:|---:|
| Routine checkup | TCI 2024 | 136 / 120 | −.081 (.151; .593) [−.377, .215] | −.069 (.051; .179) [−.170, .032] | +.008 (.039; .833) [−.067, .084] | .904 (.892; .855) | +.051† (.769) |
| Routine checkup | ΔTCI | 135 / 119 | −.032 (.135; .815) [−.296, .233] | +.004 (.039; .912) [−.072, .080] | +.031 (.033; .344) [−.033, .096] | .903 (.890; .847) | −.185† (.234) |
| Dental visit | TCI 2024 | 136 / 120 | +.923 (.107; <.001) [.714, 1.133] | −.031 (.029; .278) [−.088, .025] | −.049 (.025; .054) [−.098, .001] | .954 (.949; .940) | +.332† (.081) |
| Dental visit | ΔTCI | 135 / 119 | +.909 (.104; <.001) [.705, 1.113] | +.019 (.027; .476) [−.033, .071] | −.023 (.026; .380) [−.073, .028] | .953 (.947; .935) | −.120† (.382) |
| Colorectal screening | TCI 2024 | 136 / 120 | +.616 (.128; <.001) [.365, .868] | −.072 (.034; .036) [−.139, −.005] | +.017 (.028; .535) [−.037, .071] | .933 (.924; .910) | +.287† (.095) |
| Colorectal screening | ΔTCI | 135 / 119 | +.683 (.123; <.001) [.442, .924] | −.004 (.032; .906) [−.066, .059] | +.039 (.028; .158) [−.015, .094] | .931 (.922; .907) | −.281† (.039) |

† Optimization terminated with precision loss and unusable Hessian covariance; do not interpret.

**Table B3.** Leverage-adjusted residual SD (e_i / √(1 − h_ii), not divided by residual SD s) by exposure quartile and adjusted variance tests for the PLACES models.

| Outcome | Exposure | Q1 | Q2 | Q3 | Q4 | BP p | Levene p |
|---|---:|---:|---:|---:|---:|---:|---:|
| Routine checkup | TCI 2024 | .354 | .287 | .396 | .329 | .940 | .677 |
| Routine checkup | ΔTCI | .377 | .324 | .310 | .364 | .553 | .533 |
| Dental visit | TCI 2024 | .175 | .255 | .243 | .236 | .352 | .194 |
| Dental visit | ΔTCI | .256 | .227 | .206 | .247 | .527 | .407 |
| Colorectal screening | TCI 2024 | .203 | .313 | .294 | .297 | .348 | .112 |
| Colorectal screening | ΔTCI | .337 | .249 | .268 | .278 | .076 | .437 |
