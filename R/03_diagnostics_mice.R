# ==============================================================================
# 03_diagnostics_mice.R
# Objective: LMM residual diagnostics and sensitivity analysis comparing
#            Complete-Case vs. Multiple Imputation (mice, m = 10, Rubin's rules).
# ==============================================================================

library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(mice)
library(broom.mixed)
library(patchwork)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

pbc_long <- readRDS("outputs/pbc_long_clean.rds")
models   <- readRDS("outputs/fitted_models.rds")
m_lmm_rs <- models$lmm_rs

# 1. RESIDUAL DIAGNOSTICS ------------------------------------------------------
diag_df <- tibble(
  fitted = fitted(m_lmm_rs),
  resid  = resid(m_lmm_rs, type = "pearson")
)

p_rvf <- ggplot(diag_df, aes(x = fitted, y = resid)) +
  geom_point(alpha = 0.35, color = "#2c3e50") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", se = FALSE, color = "#2980b9") +
  labs(title = "Residuals vs. Fitted", x = "Fitted Values", y = "Pearson Residuals") +
  theme_minimal(base_size = 11)

p_qq <- ggplot(diag_df, aes(sample = resid)) +
  stat_qq(alpha = 0.35, color = "#2c3e50") +
  stat_qq_line(color = "red") +
  labs(title = "Normal Q-Q Plot of Residuals",
       x = "Theoretical Quantiles", y = "Sample Quantiles") +
  theme_minimal(base_size = 11)

p_diag <- p_rvf + p_qq +
  plot_annotation(title = "LMM Diagnostic Checks (Log Serum Bilirubin)")

ggsave("outputs/figures/04_lmm_diagnostics.png", p_diag,
       width = 10, height = 4.5, dpi = 300)

# 2. SENSITIVITY ANALYSIS: COMPLETE-CASE vs MULTIPLE IMPUTATION (MICE) ---------
pbc_imp_in <- pbc_long %>%
  dplyr::select(id, year, trt, age, sex, stage, log_bili,
                albumin, log_chol, log_alk, platelet, edema_bin)

# 2a. Complete-Case Model
cc_data <- drop_na(pbc_imp_in)
cat("Complete-Case observations:", nrow(cc_data), "/", nrow(pbc_imp_in),
    sprintf("(%.1f%% retained)\n", 100 * nrow(cc_data) / nrow(pbc_imp_in)))

m_cc <- lmer(
  log_bili ~ trt * year + age + sex + stage + log_chol + platelet + (1 + year | id),
  data = cc_data, REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
)

# 2b. Multiple Imputation (m = 10, PMM)
ini  <- mice(pbc_imp_in, maxit = 0)
pred <- ini$predictorMatrix
pred[, "id"] <- 0

set.seed(2026)
imp <- mice(pbc_imp_in, m = 10, maxit = 10, method = "pmm",
            predictorMatrix = pred, printFlag = FALSE)

fit_mi <- with(imp, lmer(
  log_bili ~ trt * year + age + sex + stage + log_chol + platelet + (1 + year | id),
  REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
))

res_cc <- tidy(m_cc, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    term   = as.character(term),
    Method = "Complete-Case"
  )

res_mi <- summary(pool(fit_mi), conf.int = TRUE) %>%
  as_tibble() %>%
  rename(any_of(c(conf.low = "2.5 %", conf.high = "97.5 %"))) %>%
  mutate(
    term   = as.character(term),
    Method = "Multiple Imputation (m=10)"
  )

if (!all(c("conf.low", "conf.high") %in% names(res_mi))) {
  res_mi <- res_mi %>%
    mutate(
      conf.low  = estimate - qt(0.975, df = df) * std.error,
      conf.high = estimate + qt(0.975, df = df) * std.error
    )
}

sens_compare <- bind_rows(
  dplyr::select(res_cc, Method, term, estimate, std.error, conf.low, conf.high, p.value),
  dplyr::select(res_mi, Method, term, estimate, std.error, conf.low, conf.high, p.value)
) %>%
  filter(term %in% c("trtD-penicillamine", "year", "trtD-penicillamine:year", "log_chol")) %>%
  mutate(
    term_label = case_when(
      term == "trtD-penicillamine"      ~ "Treatment (D-penicillamine)",
      term == "year"                    ~ "Follow-up Time (Year)",
      term == "trtD-penicillamine:year" ~ "Treatment x Time",
      term == "log_chol"                ~ "Log(Cholesterol)",
      TRUE                              ~ term
    )
  )

cat("\n--- Sensitivity Analysis: Complete-Case vs Multiple Imputation ---\n")
print(sens_compare, width = Inf)
write_csv(sens_compare, "outputs/tables/sensitivity_cc_vs_mi.csv")

# Forest Plot Comparing Complete-Case vs MICE
p_sens <- ggplot(sens_compare, aes(x = estimate, y = term_label, color = Method)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(position = position_dodge(width = 0.4), size = 2.8) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.2, position = position_dodge(width = 0.4)) +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title    = "Sensitivity Analysis: Complete-Case vs. Multiple Imputation (MICE)",
    subtitle = "Comparison of fixed-effect estimates (95% CI) after adjusting for lab covariates",
    x        = "Estimated Effect Size (95% CI)",
    y        = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("outputs/figures/05_sensitivity_cc_vs_mi.png", p_sens,
       width = 8.5, height = 4.5, dpi = 300)
