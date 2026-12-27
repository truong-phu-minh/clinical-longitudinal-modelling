---
title: "Longitudinal Statistical Modelling of Clinical Outcomes & Treatment Patterns"
subtitle: "Secondary Analysis of the Mayo Clinic Primary Biliary Cholangitis Cohort"
format:
  html:
    toc: true
    theme: cosmo
    embed-resources: true
---

## Executive Summary

* **Objective:** Evaluated whether D-penicillamine alters long-term disease progression (serum bilirubin trajectory and incidence of edema) compared with placebo across 312 randomised patients contributing 1,945 unbalanced repeated clinical visits.
* **Key Finding (Biomarker Progression):** After accounting for patient-level heterogeneity and baseline clinical severity, serum bilirubin increased by **18.6% per year** (95% CI: 14.5% to 22.9%, $p < 0.001$) in the placebo arm. There was **no statistically significant difference in progression rate** between D-penicillamine and placebo (Treatment $\times$ Time interaction: $\beta = -0.003$, 95% CI: $-0.052$ to $0.046$, $p = 0.895$; equivalent to $-0.3\%$/year).
* **Key Finding (Clinical Complication):** Population-averaged modelling showed that the odds of developing edema rose by **18% per year** (adjusted OR = 1.18, 95% CI: 1.10–1.26, $p < 0.001$) and were **2.41 times higher** in Stage 4 versus Stage 1 disease (95% CI: 1.56–3.74, $p < 0.001$), with no protective treatment effect over time (Treatment $\times$ Time OR = 0.98, $p = 0.674$).
* **Implication:** Secondary longitudinal modelling independently corroborates historical trial evidence that D-penicillamine offers no meaningful clinical benefit on biomarker progression or edema risk, while identifying histologic stage and age as primary drivers of disease trajectory.

---

## 1. Study Design & Data Quality Control

* **Cohort Structure:** 312 participants with unbalanced longitudinal follow-up (1,945 total visits), restructured and audited in R (`renv` reproducible environment). Time was rescaled from days to years (`day / 365.25`) to ensure numerical stability and clinically interpretable annual rates.
* **Baseline Balance:** Baseline characteristics were summarised by treatment arm using Standardized Mean Differences (Table 1, `outputs/tables/table1_baseline.html`) rather than hypothesis tests, confirming balanced randomisation at study entry.
* **Missingness Audit:** While primary outcome (`log_bili`) and core covariates were well-captured, secondary laboratory measurements (such as serum cholesterol and alkaline phosphatase) exhibited substantial visit-level missingness—leaving only **1,116 / 1,945 visits (57.4%)** complete when lab covariates were included.

![](../outputs/figures/01_missingness.png)

![](../outputs/figures/02_spaghetti_log_bili.png)

---

## 2. Longitudinal Statistical Modelling

### Primary Continuous Outcome: Log(Serum Bilirubin)

Exploratory spaghetti plots suggested substantial variability in both baseline biomarker levels and individual progression slopes, alongside survivorship bias in unadjusted LOESS trends (high-bilirubin patients exited follow-up earlier due to death or transplantation).

To account for within-patient correlation, Naive OLS was compared against Linear Mixed-Effects Models (LMM) adjusting for baseline age, sex, and histologic stage:

* **Justification for Random Intercepts:** The random-intercept LMM yielded an **Adjusted ICC of 0.820** (Unadjusted ICC = 0.754), showing that 82% of residual variance in `log_bili` is attributable to between-patient differences and confirming that standard OLS violates independence assumptions.
* **Justification for Random Slopes:** Adding a patient-specific random slope for follow-up year reduced AIC from **3744.3 to 3067.8** and BIC from **3805.6 to 3140.2** (Likelihood Ratio Test: $\chi^2 = 680.55$, $df = 2$, $p < 2.2 \times 10^{-16}$).

| Fixed-Effect Term | Estimate ($\beta$) | 95% CI | % Change (95% CI) | $p$-value |
| :--- | :---: | :---: | :---: | :---: |
| Follow-up Time (`year`, Placebo) | 0.171 | [0.135, 0.206] | +18.6% [+14.5%, +22.9%] | $< 0.001$ |
| Treatment (`D-penicillamine` at Year 0) | -0.134 | [-0.360, 0.093] | -12.5% [-30.2%, +9.8%] | 0.248 |
| **Treatment $\times$ Time** | **-0.003** | **[-0.052, 0.046]** | **-0.3% [-5.1%, +4.7%]** | **0.895** |
| Histologic Stage 4 (vs. Stage 1) | 0.149 | [0.007, 0.291] | +16.1% [+0.7%, +33.8%] | 0.040 |

![](../outputs/figures/03_lmm_predicted_trajectories.png)

### Secondary Binary Outcome: Incidence of Edema

Population-averaged Generalized Estimating Equations (GEE, binomial logit link) were fitted to model edema risk over time. Comparing working correlation structures via QIC strongly favoured **AR(1)** (**QIC = 2182.0**) over exchangeable (**QIC = 2222.8**), aligning with clinical intuition that consecutive visits are more strongly correlated than distant ones.

* **Follow-up Time (`year`):** Adjusted OR = **1.18** (95% CI: 1.10–1.26, $p < 0.001$)
* **Age (per year):** Adjusted OR = **1.05** (95% CI: 1.03–1.07, $p < 0.001$)
* **Histologic Stage (vs. Stage 1):** Clear severity gradient — Stage 2 OR = 1.41 ($p = 0.107$), **Stage 3 OR = 1.78** (95% CI: 1.22–2.59, $p = 0.003$), **Stage 4 OR = 2.41** (95% CI: 1.56–3.74, $p < 0.001$)
* **Treatment $\times$ Time:** Adjusted OR = **0.98** (95% CI: 0.89–1.08, $p = 0.674$)

---

## 3. Model Diagnostics & Sensitivity Analysis

### Residual Diagnostics

Residual vs. fitted plots demonstrated good linearity and homoscedasticity around zero across the fitted range (with minor diagonal banding at low fitted values reflecting 0.1 mg/dL laboratory rounding of low bilirubin). The Normal Q-Q plot tracked the theoretical reference closely through the central distribution, showing modest heavy tails at the extremes typical of acute clinical flares; given the sample size ($n = 1,945$), fixed-effect inference remains robust.

![](../outputs/figures/04_lmm_diagnostics.png)

### Missing Data Sensitivity: Complete-Case vs. Multiple Imputation (MICE)

Adjusting the LMM for additional lab covariates (`log_chol`, `platelet`) excluded **42.6% of visits** under Complete-Case analysis (1,116 / 1,945 retained). Pooling **Multiple Imputation (`mice`, $m = 10$, Predictive Mean Matching)** via Rubin's rules yielded:

| Model Term | Complete-Case $\beta$ (95% CI) | MICE ($m=10$) $\beta$ (95% CI) | Takeaway |
| :--- | :---: | :---: | :--- |
| **Treatment $\times$ Time** | -0.014 [-0.062, 0.033] ($p = 0.555$) | -0.005 [-0.054, 0.044] ($p = 0.830$) | **Null treatment effect is robust** |
| Follow-up Time (`year`) | 0.138 [0.104, 0.173] ($p < 0.001$) | 0.180 [0.144, 0.216] ($p < 0.001$) | MICE recovers slope close to primary LMM (0.171) |
| `log(Cholesterol)` | 0.533 [0.425, 0.641] ($p < 0.001$) | 0.269 [0.190, 0.348] ($p < 0.001$) | Significant in both; attenuated under single-level PMM |

![](../outputs/figures/05_sensitivity_cc_vs_mi.png)

---

## 4. Methodological Limitations

1. **Multilevel Imputation & Informative Missingness (MNAR):** Standard single-level PMM in `mice` assumes Missing At Random (MAR) and does not explicitly model patient-level clustering during imputation, which may partially explain the attenuation of the `log_chol` coefficient alongside potential non-random omission of laboratory panels during non-protocol deterioration visits. Multilevel imputation (e.g., `2l.pmm` / `jomo`) would refine this in future extensions.
2. **Competing Risks & Informative Attrition:** Patients with steeply rising bilirubin exit follow-up earlier due to death or liver transplantation. While LMM mitigates survivorship bias relative to naive cross-sectional trends, **joint longitudinal-survival modelling** would formally account for informative dropout.
3. **GEE Missing Data Assumptions:** Standard GEE yields unbiased population-averaged estimates under Missing Completely At Random (MCAR), whereas weighted GEE (IPW-GEE) would be required if dropout depends heavily on prior observed outcomes.