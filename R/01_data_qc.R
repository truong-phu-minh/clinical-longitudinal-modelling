# ==============================================================================
# 01_data_qc_eda.R
# Objective: Clean and restructure Mayo Clinic PBC longitudinal data (pbcseq),
#            perform QC & missingness audits, generate baseline Table 1 (SMD),
#            and plot exploratory individual trajectories (spaghetti plot).
# ==============================================================================

library(survival)
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(ggplot2)
library(gtsummary)
library(gt)
library(naniar)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)

# 1. Load data (loads both pbc and pbcseq)
data(pbc, package = "survival")

pbc_long <- pbcseq %>%
  as_tibble() %>%
  arrange(id, day) %>%
  mutate(
    year = day / 365.25,
    trt = case_when(
      trt == 1         ~ "D-penicillamine",
      trt %in% c(0, 2) ~ "Placebo",
      TRUE             ~ NA_character_
    ),
    trt       = factor(trt, levels = c("Placebo", "D-penicillamine")),
    sex       = factor(sex, levels = c("m", "f"), labels = c("Male", "Female")),
    stage     = factor(stage),
    edema_bin = if_else(edema > 0, 1L, 0L),
    log_bili  = log(bili),
    log_chol  = log(chol),
    log_alk   = log(alk.phos)
  ) %>%
  group_by(id) %>%
  mutate(
    visit_num       = row_number(),
    n_visits        = n(),
    max_followup_yr = max(year)
  ) %>%
  ungroup()

# 2. Basic QC Checks
cat("Duplicate (id, day) rows:", nrow(count(pbc_long, id, day) %>% filter(n > 1)), "\n")
print(pbc_long %>% summarise(
  n_patients    = n_distinct(id),
  n_visits      = n(),
  median_visits = median(distinct(pbc_long, id, n_visits)$n_visits),
  max_year      = round(max(year), 2)
))

# 3. Missingness Audit
print(miss_var_summary(pbc_long), n = 25)
p_miss <- gg_miss_var(pbc_long, show_pct = TRUE) +
  labs(
    title    = "Visit-Level Missingness Across Clinical Variables",
    subtitle = "Mayo Clinic PBC Cohort (N = 312 patients, 1,945 visits)"
  ) +
  theme_minimal(base_size = 12)

ggsave("outputs/figures/01_missingness.png", p_miss, width = 8, height = 5, dpi = 300)

# 4. Baseline Table 1 (with Standardized Mean Differences)
table1 <- pbc_long %>%
  filter(visit_num == 1) %>%
  dplyr::select(trt, age, sex, stage, bili, albumin, chol, alk.phos, platelet, edema_bin) %>%
  tbl_summary(
    by = trt,
    statistic = list(
      all_continuous()  ~ "{median} ({p25}, {p75})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    missing_text = "Missing"
  ) %>%
  add_overall() %>%
  add_difference(test = list(everything() ~ "smd")) %>%
  bold_labels()

table1 %>%
  as_gt() %>%
  gt::gtsave("outputs/tables/table1_baseline.html")

# 5. Spaghetti Plot (exploratory justification for Random Intercepts & Slopes)
set.seed(2026)
sample_ids <- sample(unique(pbc_long$id), 40)

p_spaghetti <- ggplot(pbc_long, aes(x = year, y = log_bili, color = trt)) +
  geom_line(
    data = filter(pbc_long, id %in% sample_ids),
    aes(group = id),
    alpha = 0.25, linewidth = 0.6
  ) +
  geom_smooth(method = "loess", se = TRUE, linewidth = 1.2) +
  scale_color_brewer(palette = "Set1") +
  labs(
    title = "Individual & Mean Trajectories of Log(Serum Bilirubin)",
    x     = "Follow-up Time (Years)",
    y     = "Log(Bilirubin, mg/dL)",
    color = "Arm"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave("outputs/figures/02_spaghetti_log_bili.png", p_spaghetti,
       width = 8.5, height = 5.5, dpi = 300)

saveRDS(pbc_long, "outputs/pbc_long_clean.rds")
