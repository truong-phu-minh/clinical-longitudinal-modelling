# Longitudinal Statistical Modelling of Clinical Outcomes & Treatment Patterns

Secondary longitudinal analysis of the **Mayo Clinic Primary Biliary Cholangitis (PBC)** clinical cohort (*N* = 312 patients, 1,945 unbalanced follow-up visits), evaluating biomarker progression (`log_bili`) and binary clinical complication risk (`edema`) under D-penicillamine vs. placebo.

## Results
* **Within-Patient Clustering & Random Slopes:** Adjusted **ICC = 0.820** confirmed strong repeated-measures dependence; adding random slopes improved LMM fit substantially (**LRT $\chi^2 = 680.55$, $p < 2.2 \times 10^{-16}$**, AIC reduced from 3744.3 to 3067.8).
* **Primary Outcome (LMM):** Serum bilirubin increased by **+18.6%/year** (95% CI: +14.5% to +22.9%) with **no significant Treatment × Time interaction** ($\beta = -0.003$, $p = 0.895$).
* **Secondary Outcome (GEE, AR1):** Selected AR(1) over exchangeable correlation via QIC (**2182.0 vs. 2222.8**). Odds of edema increased **18%/year** (OR = 1.18, $p < 0.001$) and rose sharply with histologic severity (Stage 4 vs. Stage 1 OR = **2.41**, $p < 0.001$).
* **Sensitivity Analysis (MICE):** Compared Complete-Case (57.4% visits retained) against Multiple Imputation ($m=10$, Rubin's rules), confirming robustness of the null treatment effect.

![Predicted Trajectories](outputs/figures/03_lmm_predicted_trajectories.png)
![Sensitivity Analysis](outputs/figures/05_sensitivity_cc_vs_mi.png)

## Repository Structure
* `R/01_data_qc_eda.R` — Data restructuring, QC checks, missingness audit, baseline Table 1 (SMD), spaghetti plot.
* `R/02_longitudinal_models.R` — Naive OLS vs. LMM (RI & RS) comparison, ICC/LRT checks, GEE (Exchangeable vs. AR1 via QIC).
* `R/03_diagnostics_mice.R` — LMM residual diagnostics and Complete-Case vs. Multiple Imputation (`mice`) sensitivity analysis.
* `reports/analysis_report.qmd` — Full reproducible Quarto report with non-technical executive brief.