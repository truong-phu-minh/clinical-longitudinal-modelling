# ==============================================================================
# 02_longitudinal_models.R
# Objective: Compare Naive OLS vs. LMM (Random Intercept & Random Slope) for
#            log(bili), and fit GEE (Exchangeable vs. AR1 via QIC) for edema_bin.
# ==============================================================================

library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(geepack)
library(broom.mixed)
library(ggeffects)
library(performance)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

pbc_long <- readRDS("outputs/pbc_long_clean.rds")

# Complete primary analysis set for log_bili
pbc_mod <- pbc_long %>%
  drop_na(log_bili, trt, year, age, sex, stage)

# 1. CONTINUOUS OUTCOME: NAIVE OLS vs LMM (RI & RS) ----------------------------
m_ols <- lm(log_bili ~ trt * year + age + sex + stage, data = pbc_mod)

m_lmm_ri <- lmer(
  log_bili ~ trt * year + age + sex + stage + (1 | id),
  data = pbc_mod, REML = TRUE
)

m_lmm_rs <- lmer(
  log_bili ~ trt * year + age + sex + stage + (1 + year | id),
  data = pbc_mod, REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
)

# Random Intercept justification (LRT & ICC)
cat("\n--- LRT for Random Intercept (ranova) ---\n")
print(ranova(m_lmm_ri))
cat("\n--- ICC (m_lmm_ri) ---\n")
print(icc(m_lmm_ri))

# Random Slope justification (LRT: RI vs RI + RS)
cat("\n--- LRT: Random Intercept vs Random Intercept + Slope ---\n")
print(anova(m_lmm_ri, m_lmm_rs))

cat("\n--- Model Performance (LMM Random Slope) ---\n")
print(model_performance(m_lmm_rs))

# Fixed-effect summary with back-transformed % change
lmm_results <- tidy(m_lmm_rs, effects = "fixed", conf.int = TRUE) %>%
  mutate(
    pct_change = (exp(estimate) - 1) * 100,
    pct_low    = (exp(conf.low) - 1) * 100,
    pct_high   = (exp(conf.high) - 1) * 100
  )
print(lmm_results, width = Inf)
write_csv(lmm_results, "outputs/tables/lmm_primary_results.csv")

# Predicted Marginal Trajectories Plot
pred_traj <- ggpredict(m_lmm_rs, terms = c("year [0:10 by=0.5]", "trt"))
p_traj <- plot(pred_traj) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title    = "Adjusted Predicted Trajectories of Log(Serum Bilirubin)",
    subtitle = "Linear Mixed-Effects Model (Random Intercept & Slope), adjusted for age, sex, stage",
    x        = "Follow-up Time (Years)",
    y        = "Predicted Log(Bilirubin, mg/dL)",
    color    = "Treatment Arm",
    fill     = "Treatment Arm"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("outputs/figures/03_lmm_predicted_trajectories.png", p_traj,
       width = 8.5, height = 5.5, dpi = 300)

# 2. BINARY OUTCOME: GEE FOR EDEMA (EDEMA > 0) ---------------------------------
pbc_gee <- pbc_long %>%
  drop_na(edema_bin, trt, year, age, sex, stage) %>%
  arrange(id, day)

m_gee_exch <- geeglm(
  edema_bin ~ trt * year + age + sex + stage,
  id = id, data = pbc_gee,
  family = binomial(link = "logit"),
  corstr = "exchangeable"
)

m_gee_ar1 <- geeglm(
  edema_bin ~ trt * year + age + sex + stage,
  id = id, data = pbc_gee,
  family = binomial(link = "logit"),
  corstr = "ar1"
)

# Working correlation comparison via QIC
cat("\n--- QIC Comparison (Exchangeable vs AR1) ---\n")
print(QIC(m_gee_exch, m_gee_ar1))

# Select AR1 (lower QIC: 2182.0 vs 2222.8) and export Odds Ratios
gee_results <- tidy(m_gee_ar1, conf.int = TRUE, exponentiate = TRUE)
cat("\n--- GEE (AR1) Adjusted Odds Ratios ---\n")
print(gee_results, width = Inf)
write_csv(gee_results, "outputs/tables/gee_edema_or.csv")

saveRDS(
  list(
    ols      = m_ols,
    lmm_ri   = m_lmm_ri,
    lmm_rs   = m_lmm_rs,
    gee_exch = m_gee_exch,
    gee      = m_gee_ar1
  ),
  "outputs/fitted_models.rds"
)
