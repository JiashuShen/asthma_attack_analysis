
#======================================================================================================================================
# ORACLE2 — TREATMENT FAILURE ANALYSIS (LAST ATTACK, UP TO 4th)
#
# Analytical population:
#   Patients are included based on the LAST attack for which a valid timestamp
#   is available, capped at the 4th attack. Priority order (highest first):
#
#     Tier 4: >= 4 attacks AND valid timestamp for attack #4
#             (also uses attack #5 timestamp if available to compute interval)
#     Tier 3: >= 3 attacks AND valid timestamp for attack #3 (no valid #4 ts)
#     Tier 2: >= 2 attacks AND valid timestamp for attack #2 (no valid #3 ts)
#     Tier 1: >= 1 attack  AND valid timestamp for attack #1 (no valid #2 ts)
#
#   Each patient contributes exactly ONE row (their highest eligible tier).
#   The index event = the last qualifying attack (attack #N).
#   The outcome    = the NEXT attack (attack #N+1) occurs within T days.
#   Because we require a valid NEXT-attack timestamp, only patients who
#   experienced at least one additional attack after the index event are
#   eligible (i.e., treatment_failure is always 0 or 1, never ambiguous).
#
# Outcome:   Treatment failure = next OCS attack within T days of index attack
# Exposures: BEC (3-category and continuous log2)
# Covariates: Age, Sex, BMI, Smoking status, Treatment step, Enrolled trial,
#             Number of previous attacks in the 12 months before enrolment
# Timepoints: 14, 28, and 90 days
# Pooling:   Rubin's rules across 10 imputations
# Output:    Forest plots only (categorical + continuous BEC)
#======================================================================================================================================

library(tidyverse)
library(ggplot2)
library(broom)
library(patchwork)
library(readxl)
library(writexl)

Data_Oracle <- read_excel("Data.ORACLE_MI_FULL_long_imp0_and_all_imputed_v2026_11_18.xlsx")

#======================================================================================================================================
# HELPERS
#======================================================================================================================================

# Assign each patient to the highest eligible tier based on attack timestamps.
#
# Tier logic (index attack = N, outcome interval = time from attack N to N+1):
#
#   Tier 4: attacks >= 4, Time_to_4n_attack is not NA
#           interval = Time_to_5n_attack - Time_to_4n_attack  (if 5th ts available)
#                    = NA                                         (if 5th ts missing ->
#                      patient excluded: no measurable outcome interval)
#           n_previous = 3
#
#   Tier 3: attacks >= 3, Time_to_3n_attack is not NA, tier 4 not met
#           interval = Time_to_4n_attack - Time_to_3n_attack   (requires 4th ts)
#           n_previous = 2
#
#   Tier 2: attacks >= 2, Time_to_2n_attack is not NA, tier 3 not met
#           interval = Time_to_3n_attack - Time_to_2n_attack    (requires 3rd ts)
#           n_previous = 1
#
#   Tier 1: attacks >= 1, Time_to_First_attack is not NA, tier 2 not met
#           interval = Time_to_2n_attack - Time_to_First_attack  (requires 2nd ts)
#           n_previous = 0
#
# Note: For each tier, BOTH the index-attack timestamp AND the next-attack
#       timestamp must be present (non-NA) for the interval to be computable.
#       Patients without a computable interval are excluded.
#

build_patient_index <- function(imp_data) {

  base <- imp_data %>%
    select(
      Sequential_number,
      Enrolled_Trial_name,
      Follow_up_duration_days,
      Attack_number_during_followup,
      BEC,
      Age,
      Sex,
      BMI,
      Smoking_history,
      Treatment_step,
      Attack_history_num,
      Time_to_First_attack,
      Time_to_2n_attack,
      Time_to_3n_attack,
      Time_to_4n_attack,
      Time_to_5n_attack
    )

  n_attacks <- base$Attack_number_during_followup

  # ---- Tier 4: index = attack 4, outcome interval to attack 5 ----
  tier4 <- base %>%
    filter(
      n_attacks >= 4,
      !is.na(Time_to_4n_attack),
      !is.na(Time_to_5n_attack)
    ) %>%
    mutate(
      index_attack_number = 4L,
      days_to_next        = Time_to_5n_attack - Time_to_4n_attack
    )

  # ---- Tier 3: index = attack 3, outcome interval to attack 4 ----
  tier3 <- base %>%
    filter(
      n_attacks >= 3,
      !is.na(Time_to_3n_attack),
      !is.na(Time_to_4n_attack),
      !(n_attacks >= 4 & !is.na(Time_to_4n_attack) & !is.na(Time_to_5n_attack))
    ) %>%
    mutate(
      index_attack_number = 3L,
      days_to_next        = Time_to_4n_attack - Time_to_3n_attack
    )

  # ---- Tier 2: index = attack 2, outcome interval to attack 3 ----
  tier2 <- base %>%
    filter(
      n_attacks >= 2,
      !is.na(Time_to_2n_attack),
      !is.na(Time_to_3n_attack),
      !(n_attacks >= 3 & !is.na(Time_to_3n_attack) & !is.na(Time_to_4n_attack))
    ) %>%
    mutate(
      index_attack_number = 2L,
      days_to_next        = Time_to_3n_attack - Time_to_2n_attack
    )

  # ---- Tier 1: index = attack 1, outcome interval to attack 2 ----
  tier1 <- base %>%
    filter(
      n_attacks >= 1,
      !is.na(Time_to_First_attack),
      !is.na(Time_to_2n_attack),
      !(n_attacks >= 2 & !is.na(Time_to_2n_attack) & !is.na(Time_to_3n_attack))
    ) %>%
    mutate(
      index_attack_number = 1L,
      days_to_next        = Time_to_2n_attack - Time_to_First_attack
    )

  # ---- Combine tiers ----
  combined <- bind_rows(tier4, tier3, tier2, tier1) %>%
    filter(!is.na(days_to_next), days_to_next >= 0) %>%
    mutate(
      # BEC: 3 categories, reference = <0.15
      BEC_category_3 = factor(
        case_when(
          BEC < 0.15  ~ "BEC <0.15",
          BEC < 0.30  ~ "BEC 0.15-<0.30",
          BEC >= 0.30 ~ "BEC >=0.30"
        ),
        levels = c("BEC <0.15", "BEC 0.15-<0.30", "BEC >=0.30")
      ),
      # Log2-transformed continuous BEC
      log2_BEC = log2(BEC + 0.005),
      # Number of previous attacks in the 12 months before enrolment
      n_previous_attacks_12m = as.numeric(Attack_history_num),
      Treatment_step = as.factor(Treatment_step)
    )

  # One row per patient (highest tier wins; bind_rows preserves order: tier4 first)
  combined %>%
    distinct(Sequential_number, .keep_all = TRUE)
}

# Fit logistic model — categorical BEC (3 levels)
fit_one_cat <- function(patient_data, T_days) {

  df <- patient_data %>%
    mutate(treatment_failure = as.integer(days_to_next <= T_days)) %>%
    filter(
      !is.na(BEC_category_3),
      !is.na(Age),
      !is.na(Sex),
      !is.na(BMI),
      !is.na(Smoking_history),
      !is.na(Treatment_step),
      !is.na(n_previous_attacks_12m),
      !is.na(treatment_failure)
    )

  # Skip if any BEC category cell has fewer than 3 events
  event_counts <- df %>%
    group_by(BEC_category_3) %>%
    summarise(n = sum(treatment_failure), .groups = "drop")
  if (any(event_counts$n < 3)) return(NULL)

  fmla <- as.formula(paste(
    "treatment_failure ~ BEC_category_3",
    "+ Age",
    "+ Sex",
    "+ BMI",
    "+ as.factor(Smoking_history)",
    "+ n_previous_attacks_12m",
    "+ Treatment_step",
    "+ as.factor(Enrolled_Trial_name)"
  ))

  mod <- tryCatch(
    suppressWarnings(glm(fmla, data = df, family = binomial(link = "logit"))),
    error = function(e) NULL
  )
  if (is.null(mod)) return(NULL)

  ct  <- summary(mod)$coefficients
  idx <- grep("BEC", rownames(ct))
  if (length(idx) == 0) return(NULL)

  tibble(
    term   = rownames(ct)[idx],
    log_or = ct[idx, "Estimate"],
    se     = ct[idx, "Std. Error"]
  ) %>%
    filter(is.finite(log_or), is.finite(se), se > 0)
}

# Fit logistic model — continuous log2 BEC
fit_one_cont <- function(patient_data, T_days) {

  df <- patient_data %>%
    mutate(treatment_failure = as.integer(days_to_next <= T_days)) %>%
    filter(
      !is.na(log2_BEC),
      !is.na(Age),
      !is.na(Sex),
      !is.na(BMI),
      !is.na(Smoking_history),
      !is.na(Treatment_step),
      !is.na(n_previous_attacks_12m),
      !is.na(treatment_failure)
    )

  if (sum(df$treatment_failure) < 3) return(NULL)

  fmla <- as.formula(paste(
    "treatment_failure ~ log2_BEC",
    "+ Age",
    "+ Sex",
    "+ BMI",
    "+ as.factor(Smoking_history)",
    "+ n_previous_attacks_12m",
    "+ Treatment_step",
    "+ as.factor(Enrolled_Trial_name)"
  ))

  mod <- tryCatch(
    suppressWarnings(glm(fmla, data = df, family = binomial(link = "logit"))),
    error = function(e) NULL
  )
  if (is.null(mod)) return(NULL)

  ct  <- summary(mod)$coefficients
  idx <- grep("log2_BEC", rownames(ct))
  if (length(idx) == 0) return(NULL)

  tibble(
    term   = rownames(ct)[idx],
    log_or = ct[idx, "Estimate"],
    se     = ct[idx, "Std. Error"]
  ) %>%
    filter(is.finite(log_or), is.finite(se), se > 0)
}

# Pool log-ORs across m imputations using Rubin's rules
pool_rubin <- function(results_list, T_days) {

  valid <- Filter(Negate(is.null), results_list)
  m     <- length(valid)
  if (m == 0) return(tibble(
    threshold = T_days, term = NA_character_, m_converged = 0L,
    estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_
  ))

  combined <- bind_rows(valid, .id = "imp")

  combined %>%
    group_by(term) %>%
    summarise(
      m_converged = n(),
      Ubar        = mean(se^2),
      Q_bar       = mean(log_or),
      B           = ifelse(n() > 1, var(log_or), 0),
      .groups     = "drop"
    ) %>%
    mutate(
      T_var     = Ubar + (1 + 1 / m_converged) * B,
      se_pool   = sqrt(T_var),
      threshold = T_days,
      estimate  = exp(Q_bar),
      conf.low  = exp(Q_bar - 1.96 * se_pool),
      conf.high = exp(Q_bar + 1.96 * se_pool)
    ) %>%
    select(threshold, term, m_converged, estimate, conf.low, conf.high) %>%
    filter(is.finite(estimate), is.finite(conf.low), is.finite(conf.high))
}

#======================================================================================================================================
# STEP 1: BUILD PATIENT-LEVEL DATASETS FOR ALL 10 IMPUTATIONS
#======================================================================================================================================

n_imp <- 10

cat("Building patient-level datasets (last attack up to 4th, valid consecutive timestamps)\n",
    "across", n_imp, "imputations...\n")

patient_list <- lapply(seq_len(n_imp), function(i) {
  build_patient_index(Data_Oracle %>% filter(.imp == i))
})

# Diagnostics from imputation 1
pat_imp1 <- patient_list[[1]]

cat("\n--- Diagnostics (imputation 1) ---\n")
cat("Total patients included (one row per patient, highest tier):", nrow(pat_imp1), "\n")

cat("\nTier (index attack) distribution:\n")
print(table(`Index attack #` = pat_imp1$index_attack_number, useNA = "ifany"))

cat("\ndays_to_next summary (all tiers combined):\n")
print(summary(pat_imp1$days_to_next))

cat("\ndays_to_next by tier:\n")
pat_imp1 %>%
  group_by(index_attack_number) %>%
  summarise(
    n   = n(),
    min = min(days_to_next),
    q25 = quantile(days_to_next, 0.25),
    med = median(days_to_next),
    q75 = quantile(days_to_next, 0.75),
    max = max(days_to_next),
    .groups = "drop"
  ) %>%
  print()

cat("\nBEC category distribution (imp 1):\n")
print(table(pat_imp1$BEC_category_3, useNA = "ifany"))

cat("\nSmoking status distribution (imp 1):\n")
print(table(pat_imp1$Smoking_history, useNA = "ifany"))

cat("\nMissing covariate summary (imp 1):\n")
pat_imp1 %>%
  summarise(
    missing_BMI     = sum(is.na(BMI)),
    missing_smoking = sum(is.na(Smoking_history)),
    missing_age     = sum(is.na(Age)),
    missing_sex     = sum(is.na(Sex))
  ) %>%
  print()

#======================================================================================================================================
# STEP 2: TREATMENT FAILURE RATES BY BEC CATEGORY
#======================================================================================================================================

cat("\n\n=== STEP 2: Treatment failure rates by BEC category ===\n")

for (T_days in c(14, 28, 90)) {

  cat("\n--- Threshold:", T_days, "days ---\n")

  summary_tbl <- pat_imp1 %>%
    mutate(treatment_failure = as.integer(days_to_next <= T_days)) %>%
    group_by(BEC_category_3) %>%
    summarise(
      n_patients   = n(),
      n_failure    = sum(treatment_failure),
      n_no_failure = sum(treatment_failure == 0),
      pct_failure  = round(100 * mean(treatment_failure), 1),
      .groups = "drop"
    )

  print(summary_tbl)
}

cat("\n\n=== STEP 2b: Treatment failure rates by index attack tier ===\n")

for (T_days in c(14, 28, 90)) {

  cat("\n--- Threshold:", T_days, "days ---\n")

  summary_tbl <- pat_imp1 %>%
    mutate(treatment_failure = as.integer(days_to_next <= T_days)) %>%
    group_by(index_attack_number) %>%
    summarise(
      n_patients   = n(),
      n_failure    = sum(treatment_failure),
      pct_failure  = round(100 * mean(treatment_failure), 1),
      .groups = "drop"
    )

  print(summary_tbl)
}

#======================================================================================================================================
# STEP 3: POOLED OR — CATEGORICAL BEC (3 levels) ACROSS THRESHOLDS
#======================================================================================================================================

threshold_grid <- c(14, 28, 90)

cat("\n\n=== STEP 3: Pooled OR — categorical BEC across thresholds ===\n")

or_results_cat <- map_dfr(threshold_grid, function(T_days) {
  res_list <- lapply(patient_list, fit_one_cat, T_days = T_days)
  pool_rubin(res_list, T_days)
}) %>%
  filter(!is.na(term)) %>%
  mutate(
    BEC_comparison = case_when(
      str_detect(term, "0.15.<0.30") ~ "BEC 0.15-<0.30 vs <0.15",
      str_detect(term, "0.30")       ~ "BEC >=0.30 vs <0.15"
    )
  )

cat("\nPooled OR table (all thresholds, categorical BEC):\n")
print(
  or_results_cat %>%
    select(threshold, BEC_comparison, m_converged, estimate, conf.low, conf.high) %>%
    mutate(across(c(estimate, conf.low, conf.high), ~round(., 3)))
)

#======================================================================================================================================
# STEP 4: POOLED OR — CONTINUOUS LOG2 BEC ACROSS THRESHOLDS
#======================================================================================================================================

cat("\n\n=== STEP 4: Pooled OR — continuous log2 BEC across thresholds ===\n")

or_results_cont <- map_dfr(threshold_grid, function(T_days) {
  res_list <- lapply(patient_list, fit_one_cont, T_days = T_days)
  pool_rubin(res_list, T_days)
}) %>%
  filter(!is.na(term))

cat("\nPooled OR per doubling of BEC (all thresholds):\n")
print(
  or_results_cont %>%
    select(threshold, m_converged, estimate, conf.low, conf.high) %>%
    mutate(across(c(estimate, conf.low, conf.high), ~round(., 3)))
)

#======================================================================================================================================
# STEP 5: FOREST PLOT — CATEGORICAL BEC (3 levels) ACROSS THRESHOLDS
#======================================================================================================================================

bec_colours <- c(
  "BEC 0.15-<0.30 vs <0.15" = "#E69F00",
  "BEC >=0.30 vs <0.15"     = "#0072B2"
)
bec_shapes <- c(
  "BEC 0.15-<0.30 vs <0.15" = 21,
  "BEC >=0.30 vs <0.15"     = 22
)
bec_labels <- c(
  "BEC 0.15-<0.30 vs <0.15" = "BEC 0.15-<0.30 vs. <0.15 x10\u2079/L",
  "BEC >=0.30 vs <0.15"     = "BEC \u226530 vs. <0.15 x10\u2079/L"
)

# Build a combined label: "14 days — BEC >=0.30 vs <0.15", etc., ordered for display
forest_cat_data <- or_results_cat %>%
  filter(!is.na(BEC_comparison)) %>%
  mutate(
    row_label  = paste0(threshold, " days \u2014 ", BEC_comparison),
    # Order: 90 days first (top), then 28, then 14; within each day, mid vs low before high vs low
    sort_key   = threshold * 10 + ifelse(str_detect(BEC_comparison, "0.30 vs"), 1, 0),
    row_label  = factor(row_label, levels = rev(unique(row_label[order(sort_key)]))),
    est_label  = sprintf("%.2f (%.2f\u2013%.2f)", estimate, conf.low, conf.high),
    significant = !(conf.low <= 1 & conf.high >= 1),
    colour_var  = BEC_comparison
  )

n_rows_cat <- nrow(forest_cat_data)

p_forest_cat <- ggplot(
    forest_cat_data,
    aes(x = estimate, xmin = conf.low, xmax = conf.high, y = row_label)
  ) +
  geom_vline(xintercept = 1, linetype = "dashed",
             colour = "grey50", linewidth = 0.45) +
  geom_errorbar(aes(colour = colour_var),
                 height = 0.3, linewidth = 0.7) +
  geom_point(aes(colour = colour_var, fill = colour_var, shape = colour_var),
             size = 3.5, stroke = 0.7) +
  geom_text(aes(x = 4.7, label = est_label),
            hjust = 0, size = 3.1, family = "sans", colour = "black") +
  annotate("text", x = 0.12, y = n_rows_cat + 0.25,
           label = "",
           hjust = 0.5, size = 3.2, fontface = "bold", family = "sans") +
  annotate("text", x = 5, y = n_rows_cat + 0.45,
           label = "OR (95% CI)",
           hjust = 0, size = 3.2, fontface = "bold", family = "sans") +
  scale_x_log10(
    breaks = c(0.1,0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0,4),
    labels = c("0.1","0.3", "0.5", "0.7", "1.0", "1.5", "2.0", "3.0","4.0"),
    limits = c(0.1, 14),
    expand = c(0, 0.25)
  ) +
  scale_colour_manual(values = bec_colours, labels = bec_labels) +
  scale_fill_manual(  values = bec_colours, labels = bec_labels) +
  scale_shape_manual( values = bec_shapes,  labels = bec_labels) +
  labs(
    x       = "Odds ratio (log scale)",
    y       = NULL,
    colour  = NULL,
    fill    = NULL,
    shape   = NULL,
    caption = paste0(
      "Reference: BEC <0.15 x10\u2079/L. Population: index event = last attack with valid\n",
      "consecutive timestamps, up to attack #4 (tier 4 > 3 > 2 > 1).\n",
      "Adjusted for age, sex, BMI, smoking status, treatment step, previous attacks in 12m, and trial.\n",
      "95% CI pooled across 10 imputations using Rubin's rules."
    )
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    axis.line.y       = element_blank(),
    axis.ticks.y      = element_blank(),
    axis.line.x       = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.x      = element_line(colour = "black", linewidth = 0.4),
    axis.ticks.length = unit(3, "pt"),
    axis.text.x       = element_text(colour = "black", size = 10),
    axis.text.y       = element_text(colour = "black", size = 10, hjust = 1),
    axis.title.x      = element_text(colour = "black", size = 11, face = "plain"),
    legend.position   = "bottom",
    legend.direction  = "horizontal",
    legend.text       = element_text(size = 9),
    legend.key.width  = unit(1.4, "cm"),
    legend.background = element_blank(),
    panel.grid        = element_blank(),
    panel.border      = element_blank(),
    plot.caption      = element_text(size = 8, colour = "grey30",
                                     hjust = 0, margin = margin(t = 6)),
    plot.title        = element_blank(),
    plot.margin       = margin(14, 10, 6, 8)
  )

print(p_forest_cat)
ggsave("BEC_forest_cat_lastattack_up4th_TxStep_ORACLE2.pdf", p_forest_cat,
       width = 12, height = 6, units = "in", useDingbats = FALSE)
ggsave("BEC_forest_cat_lastattack_up4th_TxStep_ORACLE2.tiff", p_forest_cat,
       width = 12, height = 6, units = "in", dpi = 600, compression = "lzw")

#======================================================================================================================================
# STEP 6: FOREST PLOT — POOLED OR PER DOUBLING OF BEC (CONTINUOUS LOG2)
#======================================================================================================================================

p_forest_cont <- or_results_cont %>%
  mutate(
    label       = paste0(threshold, " days"),
    label       = factor(label, levels = rev(paste0(threshold_grid, " days"))),
    est_label   = sprintf("%.2f (%.2f\u2013%.2f)", estimate, conf.low, conf.high),
    significant = !(conf.low <= 1 & conf.high >= 1)
  ) %>%
  ggplot(aes(x = estimate, xmin = conf.low, xmax = conf.high, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed",
             colour = "grey50", linewidth = 0.45) +
  geom_errorbarh(aes(colour = significant),
                 height = 0.25, linewidth = 0.7) +
  geom_point(aes(colour = significant, fill = significant),
             shape = 22, size = 3.5, stroke = 0.7) +
  geom_text(aes(x = 1.55, label = est_label),
            hjust = 0, size = 3.1, family = "sans", colour = "black") +
  annotate("text", x = 0.4, y = length(threshold_grid) + 0.35,
           label = "Treatment failure\nwindow",
           hjust = 0.5, size = 3.2, fontface = "bold", family = "sans") +
  annotate("text", x = 1.55, y = length(threshold_grid) + 0.35,
           label = "OR (95% CI)\nper doubling of BEC",
           hjust = 0, size = 3.2, fontface = "bold", family = "sans") +
  scale_x_log10(
    breaks = c(0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5),
    labels = c("0.4", "0.5", "0.6", "0.7", "0.8", "1.0", "1.2", "1.5"),
    limits = c(0.35, 2.2),
    expand = c(0, 0)
  ) +
  scale_colour_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "grey45"),
                      guide = "none") +
  scale_fill_manual(  values = c(`TRUE` = "#0072B2", `FALSE` = "grey45"),
                      guide = "none") +
  labs(
    x       = "Odds ratio per doubling of BEC (log scale)",
    y       = NULL,
    caption = paste0(
      "OR per doubling of blood eosinophil count (log2-transformed, continuous).\n",
      "Population: index event = last attack with valid consecutive timestamps, up to attack #4.\n",
      "Adjusted for age, sex, BMI, smoking status, treatment step, previous attacks in 12m, and trial.\n",
      "95% CI pooled across 10 imputations (Rubin's rules). Blue = 95% CI excludes 1.0."
    )
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    axis.line.y       = element_blank(),
    axis.ticks.y      = element_blank(),
    axis.line.x       = element_line(colour = "black", linewidth = 0.5),
    axis.ticks.x      = element_line(colour = "black", linewidth = 0.4),
    axis.ticks.length = unit(3, "pt"),
    axis.text.x       = element_text(colour = "black", size = 10),
    axis.text.y       = element_text(colour = "black", size = 10, hjust = 1),
    axis.title.x      = element_text(colour = "black", size = 11, face = "plain"),
    panel.grid        = element_blank(),
    panel.border      = element_blank(),
    plot.caption      = element_text(size = 8, colour = "grey30",
                                     hjust = 0, margin = margin(t = 6)),
    plot.title        = element_blank(),
    plot.margin       = margin(14, 10, 6, 8)
  )

print(p_forest_cont)
ggsave("BEC_forest_cont_lastattack_up4th_TxStep_ORACLE2.pdf", p_forest_cont,
       width = 8, height = 5.5, units = "in", useDingbats = FALSE)
ggsave("BEC_forest_cont_lastattack_up4th_TxStep_ORACLE2.tiff", p_forest_cont,
       width = 8, height = 5.5, units = "in", dpi = 600, compression = "lzw")

#======================================================================================================================================
# STEP 7: TABLE 1 — BASELINE DEMOGRAPHICS BY BEC SUBGROUP
#
# Source: data_original (pre-imputation dataset), restricted to the 793 patients
#         included in the analytical population (patient_list[[1]]).
#
# BEC subgroups are defined using the same cut-points as the main analysis
# (<0.15, 0.15–<0.30, >=0.30 x10^9/L), applied to the raw BEC variable
# (Blood_Eos_baseline_x10_9_cells_per_L) from data_original.
#
# Columns: All patients | BEC <0.15 | BEC 0.15–<0.30 | BEC >=0.30 | p-value
#
# Continuous variables : Median [Q1–Q3]
# Categorical variables: n (%), percentages as whole numbers
# Each variable includes a "Missing" row (n, %) from data_original (pre-imputation)
#======================================================================================================================================

# ---- Restrict data_original to the 793 included patients ----
included_ids <- patient_list[[1]]$Sequential_number

t1_data <- Data_Oracle %>%
  filter(.imp == 1) %>%
  filter(Sequential_number %in% included_ids) %>%
  mutate(
    # BEC subgroup using raw (pre-imputation) BEC — may be NA for some patients
    BEC_cat = case_when(
      BEC < 0.15  ~ "BEC <0.15",
      BEC < 0.30  ~ "BEC 0.15-<0.30",
      BEC >= 0.30 ~ "BEC >=0.30"
    ),
    # Use BEC group from imputed data (patient_list[[1]]) as the grouping column
    # so patients with missing raw BEC still land in a group
    BEC_group_imp = patient_list[[1]]$BEC_category_3[
      match(Sequential_number, patient_list[[1]]$Sequential_number)
    ]
  )

# Define grouped subsets (using imputed BEC category for group membership,
# since that is what was used for the analysis)
bec_grp_all  <- t1_data
bec_grp_low  <- t1_data %>% filter(BEC_group_imp == "BEC <0.15")
bec_grp_mid  <- t1_data %>% filter(BEC_group_imp == "BEC 0.15-<0.30")
bec_grp_high <- t1_data %>% filter(BEC_group_imp == "BEC >=0.30")

grp_list   <- list(bec_grp_all, bec_grp_low, bec_grp_mid, bec_grp_high)
n_totals   <- sapply(grp_list, nrow)
grp_labels <- c("All patients", "BEC <0.15", "BEC 0.15\u2013<0.30", "BEC \u22650.30")

# ---- Formatting helpers ----

fmt_median_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("\u2014")
  sprintf("%.1f [%.1f\u2013%.1f]", median(x), quantile(x, 0.25), quantile(x, 0.75))
}

fmt_n_pct <- function(n, total) {
  if (is.na(total) || total == 0) return("0 (0.0%)")
  sprintf("%d (%.1f%%)", n, 100 * n / total)
}

fmt_missing <- function(x, total) {
  fmt_n_pct(sum(is.na(x)), total)
}

fmt_pval <- function(p) {
  if (is.na(p)) return("\u2014")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

# ---- P-value helpers (group column = BEC_group_imp) ----

# Kruskal-Wallis — used only for blood eosinophil count (non-normal by design)
pval_kruskal <- function(x) {
  g  <- t1_data$BEC_group_imp
  ok <- !is.na(x) & !is.na(g)
  if (sum(ok) < 3 || length(unique(g[ok])) < 2) return(NA_real_)
  kruskal.test(x[ok] ~ droplevels(as.factor(g[ok])))$p.value
}

# One-way ANOVA — used for all other continuous variables
pval_anova <- function(x) {
  g  <- t1_data$BEC_group_imp
  ok <- !is.na(x) & !is.na(g)
  if (sum(ok) < 3 || length(unique(g[ok])) < 2) return(NA_real_)
  summary(aov(x[ok] ~ droplevels(as.factor(g[ok]))))[[1]][["Pr(>F)"]][1]
}

pval_chisq <- function(x) {
  g  <- t1_data$BEC_group_imp
  ok <- !is.na(x) & !is.na(g)
  if (sum(ok) < 3 || length(unique(g[ok])) < 2) return(NA_real_)
  tbl <- table(x[ok], g[ok])
  if (any(dim(tbl) < 2)) return(NA_real_)
  exp_counts <- chisq.test(tbl, simulate.p.value = FALSE)$expected
  if (any(exp_counts < 5)) {
    tryCatch(chisq.test(tbl, simulate.p.value = TRUE, B = 2000)$p.value,
             error = function(e) NA_real_)
  } else {
    chisq.test(tbl)$p.value
  }
}

# ---- Row builders ----

# Continuous variable: summary row + missing row
make_cont_rows <- function(label, x_all, x_low, x_mid, x_high, pval_fn = pval_anova) {
  summary_row <- c(
    label,
    fmt_median_iqr(x_all),
    fmt_median_iqr(x_low),
    fmt_median_iqr(x_mid),
    fmt_median_iqr(x_high),
    fmt_pval(pval_fn(x_all))
  )
  miss_row <- c(
    "  Missing",
    fmt_missing(x_all,  n_totals[1]),
    fmt_missing(x_low,  n_totals[2]),
    fmt_missing(x_mid,  n_totals[3]),
    fmt_missing(x_high, n_totals[4]),
    "\u2014"
  )
  rbind(summary_row, miss_row)
}

# Binary (0/1) variable: header + Yes row + No row + missing row
make_yn_rows <- function(label, x_all, x_low, x_mid, x_high) {
  
  is_yes <- function(x) {
    !is.na(x) & tolower(as.character(x)) == "yes" |
      !is.na(x) & as.character(x) == "1"
  }
  
  is_no <- function(x) {
    !is.na(x) & tolower(as.character(x)) == "no" |
      !is.na(x) & as.character(x) == "0"
  }
  
  header <- c(label, rep("", 4), fmt_pval(pval_chisq(x_all)))
  
  yes_row <- c(
    "  Yes",
    fmt_n_pct(sum(is_yes(x_all)), n_totals[1]),
    fmt_n_pct(sum(is_yes(x_low)), n_totals[2]),
    fmt_n_pct(sum(is_yes(x_mid)), n_totals[3]),
    fmt_n_pct(sum(is_yes(x_high)), n_totals[4]),
    ""
  )
  
  no_row <- c(
    "  No",
    fmt_n_pct(sum(is_no(x_all)), n_totals[1]),
    fmt_n_pct(sum(is_no(x_low)), n_totals[2]),
    fmt_n_pct(sum(is_no(x_mid)), n_totals[3]),
    fmt_n_pct(sum(is_no(x_high)), n_totals[4]),
    ""
  )
  
  miss_row <- c(
    "  Missing",
    fmt_missing(x_all, n_totals[1]),
    fmt_missing(x_low, n_totals[2]),
    fmt_missing(x_mid, n_totals[3]),
    fmt_missing(x_high, n_totals[4]),
    "\u2014"
  )
  
  rbind(header, yes_row, no_row, miss_row)
}

# Multi-level categorical: header + one row per level + missing row
make_cat_rows <- function(label, x_all, x_low, x_mid, x_high, levels_vec, level_labels = NULL) {
  if (is.null(level_labels)) level_labels <- as.character(levels_vec)
  header <- c(label, rep("", 4), fmt_pval(pval_chisq(x_all)))
  lev_rows <- lapply(seq_along(levels_vec), function(j) {
    lv <- levels_vec[j]
    c(
      paste0("  ", level_labels[j]),
      fmt_n_pct(sum(x_all  == lv, na.rm = TRUE), n_totals[1]),
      fmt_n_pct(sum(x_low  == lv, na.rm = TRUE), n_totals[2]),
      fmt_n_pct(sum(x_mid  == lv, na.rm = TRUE), n_totals[3]),
      fmt_n_pct(sum(x_high == lv, na.rm = TRUE), n_totals[4]),
      ""
    )
  })
  miss_row <- c(
    "  Missing",
    fmt_missing(x_all,  n_totals[1]),
    fmt_missing(x_low,  n_totals[2]),
    fmt_missing(x_mid,  n_totals[3]),
    fmt_missing(x_high, n_totals[4]),
    "\u2014"
  )
  do.call(rbind, c(list(header), lev_rows, list(miss_row)))
}

# ---- Build each block ----

# Helper: pull a variable from each group
gv <- function(df, var) df[[var]]

# Blood eosinophil count (raw, pre-imputation) — Kruskal-Wallis (skewed distribution)
bec_rows <- make_cont_rows(
  "Blood eosinophil count (x10\u2079/L)",
  gv(bec_grp_all,  "BEC"),
  gv(bec_grp_low,  "BEC"),
  gv(bec_grp_mid,  "BEC"),
  gv(bec_grp_high, "BEC"),
  pval_fn = pval_kruskal
)

# Age
age_rows <- make_cont_rows(
  "Age (years)",
  gv(bec_grp_all,  "Age"),
  gv(bec_grp_low,  "Age"),
  gv(bec_grp_mid,  "Age"),
  gv(bec_grp_high, "Age")
)

# Sex (0 = female, 1 = male)
sex_rows <- rbind(
  c(
    "Sex",
    rep("", 4),
    fmt_pval(pval_chisq(gv(bec_grp_all, "Sex")))
  ),
  c(
    "  Male",
    fmt_n_pct(sum(gv(bec_grp_all, "Sex") == "Male", na.rm = TRUE), n_totals[1]),
    fmt_n_pct(sum(gv(bec_grp_low,  "Sex") == "Male", na.rm = TRUE), n_totals[2]),
    fmt_n_pct(sum(gv(bec_grp_mid,  "Sex") == "Male", na.rm = TRUE), n_totals[3]),
    fmt_n_pct(sum(gv(bec_grp_high, "Sex") == "Male", na.rm = TRUE), n_totals[4]),
    ""
  ),
  c(
    "  Female",
    fmt_n_pct(sum(gv(bec_grp_all,  "Sex") == "Female", na.rm = TRUE), n_totals[1]),
    fmt_n_pct(sum(gv(bec_grp_low,  "Sex") == "Female", na.rm = TRUE), n_totals[2]),
    fmt_n_pct(sum(gv(bec_grp_mid,  "Sex") == "Female", na.rm = TRUE), n_totals[3]),
    fmt_n_pct(sum(gv(bec_grp_high, "Sex") == "Female", na.rm = TRUE), n_totals[4]),
    ""
  ),
  c(
    "  Missing",
    fmt_missing(gv(bec_grp_all, "Sex"), n_totals[1]),
    fmt_missing(gv(bec_grp_low, "Sex"), n_totals[2]),
    fmt_missing(gv(bec_grp_mid, "Sex"), n_totals[3]),
    fmt_missing(gv(bec_grp_high, "Sex"), n_totals[4]),
    "\u2014"
  )
)

# BMI
bmi_rows <- make_cont_rows(
  "BMI (kg/m\u00b2)",
  gv(bec_grp_all,  "BMI"),
  gv(bec_grp_low,  "BMI"),
  gv(bec_grp_mid,  "BMI"),
  gv(bec_grp_high, "BMI")
)

# Smoking status (0 = never, 1 = ex, 2 = current)
smoking_rows <- make_cat_rows(
  "Smoking status",
  gv(bec_grp_all,  "Smoking_history"),
  gv(bec_grp_low,  "Smoking_history"),
  gv(bec_grp_mid,  "Smoking_history"),
  gv(bec_grp_high, "Smoking_history"),
  levels_vec    = c("Never", "Ex", "Current"),
  level_labels  = c("Never", "Ex-smoker", "Current smoker")
)

# GINA treatment step
all_steps <- sort(unique(na.omit(t1_data$Treatment_step)))
step_rows <- make_cat_rows(
  "GINA treatment step",
  gv(bec_grp_all,  "Treatment_step"),
  gv(bec_grp_low,  "Treatment_step"),
  gv(bec_grp_mid,  "Treatment_step"),
  gv(bec_grp_high, "Treatment_step"),
  levels_vec   = all_steps,
  level_labels = paste("Step", all_steps)
)

# ICS prescribed
ics_rows <- make_yn_rows(
  "ICS prescribed",
  gv(bec_grp_all,  "Any_ICS"),
  gv(bec_grp_low,  "Any_ICS"),
  gv(bec_grp_mid,  "Any_ICS"),
  gv(bec_grp_high, "Any_ICS")
)

# LABA
laba_rows <- make_yn_rows(
  "LABA prescribed",
  gv(bec_grp_all,  "LABA"),
  gv(bec_grp_low,  "LABA"),
  gv(bec_grp_mid,  "LABA"),
  gv(bec_grp_high, "LABA")
)

# LAMA
lama_rows <- make_yn_rows(
  "LAMA prescribed",
  gv(bec_grp_all,  "LAMA"),
  gv(bec_grp_low,  "LAMA"),
  gv(bec_grp_mid,  "LAMA"),
  gv(bec_grp_high, "LAMA")
)

# Maintenance OCS
ocs_rows <- make_yn_rows(
  "Maintenance OCS prescribed",
  gv(bec_grp_all,  "mOCS"),
  gv(bec_grp_low,  "mOCS"),
  gv(bec_grp_mid,  "mOCS"),
  gv(bec_grp_high, "mOCS")
)

# Montelukast
montelukast_rows <- make_yn_rows(
  "Montelukast prescribed",
  gv(bec_grp_all,  "LTRA"),
  gv(bec_grp_low,  "LTRA"),
  gv(bec_grp_mid,  "LTRA"),
  gv(bec_grp_high, "LTRA")
)

# Theophylline
theophylline_rows <- make_yn_rows(
  "Theophylline prescribed",
  gv(bec_grp_all,  "Theophylline"),
  gv(bec_grp_low,  "Theophylline"),
  gv(bec_grp_mid,  "Theophylline"),
  gv(bec_grp_high, "Theophylline")
)

# Prior severe attacks in 12m before enrolment
prior_atk_rows <- make_cont_rows(
  "Prior severe attacks in 12m before enrolment",
  gv(bec_grp_all,  "Attack_history_num"),
  gv(bec_grp_low,  "Attack_history_num"),
  gv(bec_grp_mid,  "Attack_history_num"),
  gv(bec_grp_high, "Attack_history_num")
)

# FEV1 % predicted (pre-BD)
fev1_rows <- make_cont_rows(
  "FEV1 % predicted (pre-BD)",
  gv(bec_grp_all,  "FEV1_preBD_PCT_0W"),
  gv(bec_grp_low,  "FEV1_preBD_PCT_0W"),
  gv(bec_grp_mid,  "FEV1_preBD_PCT_0W"),
  gv(bec_grp_high, "FEV1_preBD_PCT_0W")
)

# Attacks during follow-up (categorical: 2, 3, 4, >4)
# Read directly from data_original (already present in t1_data via the initial filter)
atk_fu_cat <- function(x) {
  case_when(
    x == 2 ~ "2",
    x == 3 ~ "3",
    x >= 4 ~ ">=4",
    TRUE   ~ NA_character_
  )
}

atk_fu_rows <- make_cat_rows(
  "Attacks during follow-up",
  atk_fu_cat(gv(bec_grp_all,  "Attack_number_during_followup")),
  atk_fu_cat(gv(bec_grp_low,  "Attack_number_during_followup")),
  atk_fu_cat(gv(bec_grp_mid,  "Attack_number_during_followup")),
  atk_fu_cat(gv(bec_grp_high, "Attack_number_during_followup")),
  levels_vec = c("2", "3", ">=4")
)

# ---- Column names ----
col_names <- c(
  "Characteristic",
  sprintf("All patients\n(N = %d)", n_totals[1]),
  sprintf("BEC <0.15\n(n = %d)",    n_totals[2]),
  sprintf("BEC 0.15\u2013<0.30\n(n = %d)", n_totals[3]),
  sprintf("BEC \u22650.30\n(n = %d)",  n_totals[4]),
  "p-value"
)

# ---- Assemble ----
table1_data <- as.data.frame(rbind(
  bec_rows,
  age_rows,
  sex_rows,
  bmi_rows,
  smoking_rows,
  step_rows,
  ics_rows,
  laba_rows,
  lama_rows,
  ocs_rows,
  montelukast_rows,
  theophylline_rows,
  prior_atk_rows,
  fev1_rows,
  atk_fu_rows
), stringsAsFactors = FALSE)

colnames(table1_data) <- col_names

# ---- Print to console ----
cat("\n\n")
cat("=================================================================\n")
cat("TABLE 1 — BASELINE DEMOGRAPHICS BY BEC SUBGROUP (data_original)\n")
cat("=================================================================\n\n")

col_widths <- pmax(
  nchar(col_names),
  apply(table1_data, 2, function(x) max(nchar(x), na.rm = TRUE))
)

print_row <- function(row) {
  cat(sprintf(
    "%-*s  %-*s  %-*s  %-*s  %-*s  %-*s\n",
    col_widths[1], row[1],
    col_widths[2], row[2],
    col_widths[3], row[3],
    col_widths[4], row[4],
    col_widths[5], row[5],
    col_widths[6], row[6]
  ))
}

print_row(col_names)
cat(paste(rep("-", sum(col_widths) + 5 * 2), collapse = ""), "\n")
for (i in seq_len(nrow(table1_data))) {
  print_row(as.character(table1_data[i, ]))
}
cat(paste(rep("-", sum(col_widths) + 5 * 2), collapse = ""), "\n")
cat("Continuous variables: Median [Q1\u2013Q3].\n")
cat("Categorical variables: n (%), percentages reported to one decimal place.\n")
cat("All values from data_original (pre-imputation). Missing = pre-imputation NAs.\n")
cat("BEC subgroup membership uses imputed BEC categories (consistent with main analysis).\n")
cat("p-values: One-way ANOVA (continuous, except BEC); Kruskal-Wallis (BEC); chi-squared or Fisher's exact (categorical).\n")
cat("BEC = blood eosinophil count (\u00d710\u2079/L).\n\n")

#======================================================================
# Export Table in Excel
# Imputed data
#======================================================================

# Prepare table
table1_export <- as.data.frame(table1_data)
names(table1_export) <- col_names

# Create workbook
wb <- createWorkbook()

addWorksheet(wb, "Table 1")
addWorksheet(wb, "Notes")

# Styles
title_style <- createStyle(
  fontSize = 14,
  textDecoration = "bold",
  fontColour = "#1F1F1F"
)

header_style <- createStyle(
  fontSize = 10,
  textDecoration = "bold",
  fgFill = "#D9EAF7",
  border = "Bottom",
  halign = "center",
  valign = "center",
  wrapText = TRUE
)

body_style <- createStyle(
  fontSize = 10,
  valign = "center",
  border = "Bottom",
  borderColour = "#E5E5E5"
)

notes_style <- createStyle(
  fontSize = 10,
  wrapText = TRUE,
  valign = "top"
)

# -----------------------------
# TABLE 1
# -----------------------------

writeData(
  wb, "Table 1",
  "TABLE 1 — BASELINE CHARACTERISTICS BY BEC SUBGROUP",
  startRow = 1,
  startCol = 1
)

mergeCells(
  wb, "Table 1",
  cols = 1:ncol(table1_export),
  rows = 1
)

addStyle(
  wb, "Table 1",
  title_style,
  rows = 1,
  cols = 1
)

writeData(
  wb, "Table 1",
  table1_export,
  startRow = 3,
  startCol = 1,
  headerStyle = header_style,
  withFilter = FALSE
)

addStyle(
  wb, "Table 1",
  body_style,
  rows = 4:(nrow(table1_export) + 3),
  cols = 1:ncol(table1_export),
  gridExpand = TRUE,
  stack = TRUE
)

# Reapply header formatting
addStyle(
  wb, "Table 1",
  header_style,
  rows = 3,
  cols = 1:ncol(table1_export),
  gridExpand = TRUE
)

setColWidths(
  wb, "Table 1",
  cols = 1:ncol(table1_export),
  widths = "auto"
)

# Wider first column for variable names
setColWidths(wb, "Table 1", cols = 1, widths = 42)

freezePane(wb, "Table 1", firstActiveRow = 4)

# -----------------------------
# NOTES
# -----------------------------

notes <- c(
  "Continuous variables: Median [Q1–Q3].",
  "Categorical variables: n (%), percentages to one decimal place.",
  "Missing values: pre-imputation missing values, including recoded 9999.",
  "Age and BMI: zero values treated as missing.",
  "BEC subgroup membership: non-imputed patient-level classification (.imp = 0).",
  "P-values: One-way ANOVA (continuous, except BEC); Kruskal-Wallis (BEC); chi-square or Fisher's exact test (categorical).",
  "No adjustment for multiple comparisons.",
  "BEC = blood eosinophil count (×10⁹/L)."
)

writeData(
  wb, "Notes",
  "TABLE 1 — NOTES",
  startRow = 1,
  startCol = 1
)

addStyle(wb, "Notes", title_style, rows = 1, cols = 1)

writeData(
  wb, "Notes",
  data.frame(Note = notes),
  startRow = 3,
  startCol = 1,
  headerStyle = header_style
)

addStyle(
  wb, "Notes",
  notes_style,
  rows = 4:(length(notes) + 3),
  cols = 1,
  gridExpand = TRUE
)

setColWidths(wb, "Notes", cols = 1, widths = 110)

# -----------------------------
# SAVE
# -----------------------------

saveWorkbook(
  wb,
  "Table2_BEC_subgroups_imputed.xlsx",
  overwrite = TRUE
)

