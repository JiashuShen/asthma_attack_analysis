# =============================================================================
# 0. USER CONFIGURATION
# =============================================================================

# Input data mode:
#   "rds"      = read local RDS files
#   "database" = read tables from an existing DBI connection
DATA_MODE <- "rds"

RESULTS_RDS <- "data/exacerbations_index_raw.rds"
BASELINE_RDS <- "data/baseline.rds"

# Used only when DATA_MODE == "database".
# Create `connection` securely outside this script; do not hard-code passwords.
DB_INDEX_TABLE <- "exacerbations_index"
DB_ALL_TABLE <- "exacerbations_all"

# Output directory.
OUTPUT_DIR <- "results"

# Cohort / BEC definitions.
BEC_LOOKBACK_DAYS <- 365
BEC_LOW_CUTOFF <- 0.15
BEC_HIGH_CUTOFF <- 0.30
BEC_LOG_OFFSET <- 0.005

# Follow-up windows.
FAILURE_DAYS <- c(14, 28, 42, 56, 70, 90)

# Analysis switches.
RUN_DESCRIPTIVE <- TRUE
RUN_MAIN_LOGISTIC <- TRUE
RUN_SUBGROUP_LOGISTIC <- TRUE
RUN_FAILURE_OVER_TIME <- TRUE
RUN_SURVIVAL <- TRUE
RUN_ALL_EXACERBATIONS_TABLE <- FALSE

# Original survival code selected group == "ABX" for the 14-day analysis.
SURVIVAL_GROUP <- "ABX"

# The source script used GINA step "4". Set to "4" or another value as needed.
GINA_STEP_SUBGROUP <- "4"


# =============================================================================
# 1. PACKAGES
# =============================================================================

required_packages <- c(
  "DBI",
  "odbc",
  "dplyr",
  "tidyr",
  "purrr",
  "ggplot2",
  "tableone",
  "survival",
  "survminer",
  "broom"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Please install these packages before running the script: ",
    paste(missing_packages, collapse = ", ")
  )
}

invisible(lapply(required_packages, library, character.only = TRUE))

if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}


# =============================================================================
# 2. GENERAL HELPER FUNCTIONS
# =============================================================================

check_required_columns <- function(data, required, data_name = "data") {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop(
      "Missing columns in ", data_name, ": ",
      paste(missing, collapse = ", ")
    )
  }
  invisible(TRUE)
}


save_csv <- function(data, filename) {
  utils::write.csv(
    data,
    file = file.path(OUTPUT_DIR, filename),
    row.names = FALSE,
    na = ""
  )
}


save_model_results <- function(model_result, filename) {
  save_csv(model_result$results, filename)
  invisible(model_result)
}


# =============================================================================
# 3. DATA IMPORT
# =============================================================================

load_input_data <- function() {

  if (DATA_MODE == "rds") {

    if (!file.exists(RESULTS_RDS)) {
      stop("Cannot find index exacerbation RDS file: ", RESULTS_RDS)
    }
    if (!file.exists(BASELINE_RDS)) {
      stop("Cannot find baseline RDS file: ", BASELINE_RDS)
    }

    results_raw <- readRDS(RESULTS_RDS)
    baseline <- readRDS(BASELINE_RDS)

    return(list(
      results_raw = results_raw,
      baseline = baseline,
      results_all_raw = NULL
    ))
  }

  if (DATA_MODE == "database") {

    if (!exists("connection", inherits = TRUE)) {
      stop(
        "DATA_MODE is 'database', but no DBI connection object named ",
        "'connection' exists. Create it securely before running this script."
      )
    }

    con <- get("connection", inherits = TRUE)

    results_raw <- DBI::dbReadTable(con, DB_INDEX_TABLE)
    baseline <- DBI::dbReadTable(con, "baseline")
    results_all_raw <- NULL

    if (RUN_ALL_EXACERBATIONS_TABLE) {
      results_all_raw <- DBI::dbReadTable(con, DB_ALL_TABLE)
    }

    return(list(
      results_raw = results_raw,
      baseline = baseline,
      results_all_raw = results_all_raw
    ))
  }

  stop("DATA_MODE must be either 'rds' or 'database'.")
}


# =============================================================================
# 4. DATA PREPARATION
# =============================================================================

prepare_index_exacerbations <- function(
    results,
    baseline,
    bec_window_days = BEC_LOOKBACK_DAYS,
    bec_cut_low = BEC_LOW_CUTOFF,
    bec_cut_high = BEC_HIGH_CUTOFF,
    log_offset = BEC_LOG_OFFSET) {

  check_required_columns(
    results,
    c(
      "patid", "type", "event_date",
      "bec_closest_date", "bec_closest"
    ),
    "index exacerbation data"
  )

  check_required_columns(baseline, "patid", "baseline data")

  if (anyDuplicated(baseline$patid)) {
    stop(
      "Baseline data contains duplicated patid values. ",
      "Resolve these before joining to avoid row multiplication."
    )
  }

  prepared <- results |>
    dplyr::filter(
      !type %in% c(
        "OCS no asthma review",
        "OCS with ABS no asthma review"
      )
    ) |>
    dplyr::mutate(
      event_date = as.Date(event_date),
      bec_closest_date = as.Date(bec_closest_date),
      group = dplyr::case_when(
        type %in% c(
          "Exacerbation with OCS and ABX",
          "LRTI with OCS and ABX"
        ) ~ "OCS and ABX",
        type %in% c(
          "Exacerbation with OCS",
          "LRTI with OCS"
        ) ~ "OCS",
        type == "Exacerbation with ABX" ~ "ABX",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::group_by(patid) |>
    dplyr::slice_max(
      order_by = event_date,
      n = 1,
      with_ties = FALSE
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      bec_days_before_event = as.numeric(event_date - bec_closest_date),
      bec_pastyear = dplyr::if_else(
        !is.na(bec_days_before_event) &
          bec_days_before_event >= 0 &
          bec_days_before_event <= bec_window_days,
        as.numeric(bec_closest),
        NA_real_
      )
    ) |>
    dplyr::filter(!is.na(bec_pastyear)) |>
    dplyr::mutate(
      bec_pastyear_group = dplyr::case_when(
        bec_pastyear < bec_cut_low ~ "low",
        bec_pastyear < bec_cut_high ~ "medium",
        TRUE ~ "high"
      ),
      BEC_group = factor(
        bec_pastyear_group,
        levels = c("low", "medium", "high")
      ),
      log_BEC = log2(bec_pastyear + log_offset)
    )

  # Join baseline variables.
  prepared <- prepared |>
    dplyr::left_join(baseline, by = "patid")

  check_required_columns(
    prepared,
    c(
      "year_of_birth.x", "bmi", "smoking_status",
      "exac_num", "sex_coded"
    ),
    "joined analysis data"
  )

  prepared |>
    dplyr::mutate(
      age = as.numeric(format(event_date, "%Y")) - year_of_birth.x,
      obesity = dplyr::if_else(
        !is.na(bmi) & bmi >= 30, 1, 0,
        missing = NA_real_
      ),
      exac_group = dplyr::case_when(
        exac_num == 1 ~ "1",
        exac_num == 2 ~ "2",
        exac_num >= 3 ~ "3+",
        TRUE ~ NA_character_
      ),
      exac_group = factor(
        exac_group,
        levels = c("1", "2", "3+")
      ),
      smoking_status = factor(
        smoking_status,
        levels = c("Non-smoker", "Ex-smoker")
      )
    )
}


prepare_all_exacerbations <- function(results) {
  check_required_columns(
    results,
    c("patid", "smoking_status"),
    "all exacerbations data"
  )

  results |>
    dplyr::mutate(
      smoking_status = dplyr::if_else(
        smoking_status == "Passive",
        "Ex-smoker",
        smoking_status
      )
    )
}


# =============================================================================
# 5. DESCRIPTIVE ANALYSIS FUNCTIONS
# =============================================================================

failure_summary <- function(data, endpoint, group_vars) {

  check_required_columns(
    data,
    c(endpoint, group_vars),
    "failure summary data"
  )

  data |>
    dplyr::mutate(
      .outcome = as.numeric(as.character(.data[[endpoint]]))
    ) |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(group_vars))
    ) |>
    dplyr::summarise(
      n_no_failure = sum(.outcome == 0, na.rm = TRUE),
      n_failure = sum(.outcome == 1, na.rm = TRUE),
      total = n_no_failure + n_failure,
      percent_failure = dplyr::if_else(
        total > 0,
        round(n_failure / total * 100, 1),
        NA_real_
      ),
      .groups = "drop"
    )
}


make_table_one <- function(
    data,
    variables,
    strata,
    categorical_variables = character(0),
    nonnormal_variables = character(0),
    filename = NULL) {

  table1 <- tableone::CreateTableOne(
    vars = variables,
    strata = strata,
    factorVars = categorical_variables,
    data = data,
    addOverall = TRUE
  )

  table1_print <- print(
    table1,
    showAllLevels = TRUE,
    nonnormal = nonnormal_variables
  )

  if (!is.null(filename)) {
    capture.output(
      table1_print,
      file = file.path(OUTPUT_DIR, filename)
    )
  }

  invisible(table1)
}


# =============================================================================
# 6. REGRESSION FUNCTIONS
# =============================================================================

fit_logistic_or <- function(
    data,
    outcome,
    exposure,
    covariates = c(
      "age", "sex_coded", "bmi",
      "smoking_status", "exac_group"
    )) {

  model_vars <- c(outcome, exposure, covariates)
  check_required_columns(data, model_vars, "logistic regression data")

  model_formula <- stats::reformulate(
    termlabels = c(exposure, covariates),
    response = outcome
  )

  model_data <- droplevels(data)

  model <- stats::glm(
    model_formula,
    data = model_data,
    family = stats::binomial()
  )

  list(
    model = model,
    results = broom::tidy(
      model,
      conf.int = TRUE,
      exponentiate = TRUE
    )
  )
}


fit_cox_hr <- function(
    data,
    time,
    event,
    exposure,
    covariates = c(
      "age", "sex_coded", "bmi",
      "smoking_status", "exac_group"
    )) {

  check_required_columns(
    data,
    c(time, event, exposure, covariates),
    "Cox regression data"
  )

  model_formula <- stats::as.formula(
    paste0(
      "survival::Surv(", time, ", ", event, ") ~ ",
      paste(c(exposure, covariates), collapse = " + ")
    )
  )

  model <- survival::coxph(
    model_formula,
    data = droplevels(data)
  )

  list(
    model = model,
    results = broom::tidy(
      model,
      conf.int = TRUE,
      exponentiate = TRUE
    )
  )
}


# =============================================================================
# 7. TREATMENT FAILURE OVER TIME
# =============================================================================

make_failure_by_time <- function(
    data,
    time_var = "num_days_to_first_exacerbation_since_index",
    cut_points = FAILURE_DAYS) {

  check_required_columns(data, time_var, "time-to-event data")

  output <- data

  for (days in cut_points) {
    endpoint_name <- paste0("failure_", days, "days")

    output[[endpoint_name]] <- dplyr::if_else(
      !is.na(output[[time_var]]) & output[[time_var]] <= days,
      1L,
      0L,
      missing = NA_integer_
    )
  }

  output
}


plot_bec_effect_over_time <- function(model_results) {

  plot_data <- model_results |>
    dplyr::filter(
      term %in% c("BEC_groupmedium", "BEC_grouphigh")
    ) |>
    dplyr::mutate(
      bec_contrast = dplyr::case_when(
        term == "BEC_groupmedium" ~ "BEC 0.15–<0.30 vs <0.15",
        term == "BEC_grouphigh" ~ "BEC ≥0.30 vs <0.15"
      )
    ) |>
    dplyr::select(
      days, bec_contrast, estimate, conf.low, conf.high
    ) |>
    dplyr::rename(
      or = estimate,
      lower = conf.low,
      upper = conf.high
    )

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = days,
      y = or,
      colour = bec_contrast,
      fill = bec_contrast
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      alpha = 0.15,
      colour = NA
    ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(size = 3) +
    ggplot2::geom_hline(
      yintercept = 1,
      linetype = "dashed",
      colour = "grey50"
    ) +
    ggplot2::scale_y_log10(
      limits = c(0.05, 3),
      breaks = c(0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3)
    ) +
    ggplot2::scale_x_continuous(
      breaks = FAILURE_DAYS
    ) +
    ggplot2::labs(
      x = "Days after index attack (treatment failure window)",
      y = "Odds ratio (log scale)",
      colour = NULL,
      fill = NULL
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title = ggplot2::element_blank()
    )
}


# =============================================================================
# 8. LOAD AND PREPARE THE ANALYSIS COHORT
# =============================================================================

input_data <- load_input_data()

results_raw <- input_data$results_raw
baseline <- input_data$baseline
results_all_raw <- input_data$results_all_raw

# Preserve the original type counts for cohort documentation.
print(table(results_raw$type, useNA = "ifany"))

analysis_data <- prepare_index_exacerbations(
  results = results_raw,
  baseline = baseline
)

saveRDS(
  analysis_data,
  file.path(OUTPUT_DIR, "analysis_index_exacerbations.rds")
)

cat(
  "\nPrepared analysis cohort:",
  nrow(analysis_data), "rows;",
  dplyr::n_distinct(analysis_data$patid), "unique patients\n"
)


# =============================================================================
# 9. DESCRIPTIVE ANALYSES
# =============================================================================

if (RUN_DESCRIPTIVE) {

  # 9.1 Treatment failure by BEC category and treatment group.
  if ("treatment_failure_14days" %in% names(analysis_data)) {
    summary_bec_14d <- failure_summary(
      analysis_data,
      endpoint = "treatment_failure_14days",
      group_vars = c("bec_pastyear_group", "group")
    )
    save_csv(summary_bec_14d, "summary_bec_treatment_failure_14days.csv")
  }

  # 9.2 Treatment failure by GINA step and treatment group.
  if ("treatment_failure_90days" %in% names(analysis_data)) {
    summary_gina_90d <- failure_summary(
      analysis_data,
      endpoint = "treatment_failure_90days",
      group_vars = c("gina_step", "group")
    )
    save_csv(summary_gina_90d, "summary_gina_treatment_failure_90days.csv")
  }

  # 9.3 Table 1 by BEC group.
  table1_variables <- intersect(
    c(
      "age", "ageonset", "sex_coded", "bmi",
      "smoking_status", "fev1_percpred", "fev1_fvc_ratio",
      "pefr_perc_pred", "rhinitis", "bec_highest",
      "bec_days_before_event", "exac_num", "group",
      "treatment_failure_28days", "gina_step", "acute_ocs"
    ),
    names(analysis_data)
  )

  table1_categorical <- intersect(
    c(
      "sex_coded", "smoking_status", "rhinitis",
      "exac_num", "group", "treatment_failure_28days",
      "gina_step", "acute_ocs"
    ),
    table1_variables
  )

  table1_nonnormal <- intersect(
    c(
      "ageonset", "fev1_percpred", "fev1_fvc_ratio",
      "pefr_perc_pred", "bec_highest", "bec_days_before_event"
    ),
    table1_variables
  )

  if (length(table1_variables) > 0) {
    make_table_one(
      data = analysis_data,
      variables = table1_variables,
      strata = "bec_pastyear_group",
      categorical_variables = table1_categorical,
      nonnormal_variables = table1_nonnormal,
      filename = "table1_by_bec_group.txt"
    )
  }

  # 9.4 Optional all-exacerbations dataset import and basic table workflow.
  if (RUN_ALL_EXACERBATIONS_TABLE) {

    if (is.null(results_all_raw)) {
      stop(
        "RUN_ALL_EXACERBATIONS_TABLE is TRUE, but all-exacerbations ",
        "data were not loaded. Check DATA_MODE and DB_ALL_TABLE."
      )
    }

    all_exacerbations <- prepare_all_exacerbations(results_all_raw)

    saveRDS(
      all_exacerbations,
      file.path(OUTPUT_DIR, "all_exacerbations_prepared.rds")
    )

    cat(
      "\nAll exacerbations dataset:",
      nrow(all_exacerbations), "rows\n"
    )
  }
}


# =============================================================================
# 10. MAIN LOGISTIC REGRESSION ANALYSES
# =============================================================================

model_covariates <- c(
  "age", "sex_coded", "bmi",
  "smoking_status", "exac_group"
)

if (RUN_MAIN_LOGISTIC) {

  # 10.1 Categorical BEC: low vs high, excluding ABX-only group.
  dat_bec_cat <- analysis_data |>
    dplyr::filter(
      BEC_group %in% c("low", "high"),
      group != "ABX"
    )

  if ("treatment_failure_90days" %in% names(dat_bec_cat)) {

    fit_bec_category_90d <- fit_logistic_or(
      dat_bec_cat,
      outcome = "treatment_failure_90days",
      exposure = "BEC_group",
      covariates = model_covariates
    )

    save_model_results(
      fit_bec_category_90d,
      "logistic_bec_category_90days.csv"
    )

    print(summary(fit_bec_category_90d$model))
  }

  # 10.2 Continuous log-transformed BEC, excluding ABX-only group.
  dat_bec_cont <- analysis_data |>
    dplyr::filter(group != "ABX")

  if ("treatment_failure_90days" %in% names(dat_bec_cont)) {

    fit_bec_continuous_90d <- fit_logistic_or(
      dat_bec_cont,
      outcome = "treatment_failure_90days",
      exposure = "log_BEC",
      covariates = model_covariates
    )

    save_model_results(
      fit_bec_continuous_90d,
      "logistic_bec_continuous_90days.csv"
    )

    print(summary(fit_bec_continuous_90d$model))
  }

  # 10.3 14–28-day interval endpoint.
  # This is distinct from cumulative failure by day 28.
  if ("num_days_to_first_exacerbation_since_index" %in%
      names(analysis_data)) {

    dat_interval <- analysis_data |>
      dplyr::filter(
        !is.na(num_days_to_first_exacerbation_since_index),
        group == "OCS"
      ) |>
      dplyr::mutate(
        treatment_failure_28_14_days = dplyr::if_else(
          num_days_to_first_exacerbation_since_index > 14 &
            num_days_to_first_exacerbation_since_index <= 28,
          1L,
          0L
        )
      )

    fit_28_14 <- fit_logistic_or(
      dat_interval,
      outcome = "treatment_failure_28_14_days",
      exposure = "log_BEC",
      covariates = model_covariates
    )

    save_model_results(
      fit_28_14,
      "logistic_bec_failure_14_to_28days.csv"
    )
  }
}


# =============================================================================
# 11. SUBGROUP AND STRATIFIED LOGISTIC REGRESSION
# =============================================================================

if (RUN_SUBGROUP_LOGISTIC) {

  # 11.1 OCS group, GINA step 4, low vs high BEC, 14-day failure.
  dat_ocs_gina4 <- analysis_data |>
    dplyr::filter(
      BEC_group %in% c("low", "high"),
      group == "OCS",
      as.character(gina_step) == GINA_STEP_SUBGROUP
    )

  if ("treatment_failure_14days" %in% names(dat_ocs_gina4) &&
      nrow(dat_ocs_gina4) > 0) {

    fit_ocs_gina4 <- fit_logistic_or(
      dat_ocs_gina4,
      outcome = "treatment_failure_14days",
      exposure = "BEC_group",
      covariates = model_covariates
    )

    save_model_results(
      fit_ocs_gina4,
      "logistic_ocs_gina4_bec_14days.csv"
    )
  }


  # 11.2 OCS + ABX group, GINA step 4, continuous BEC, 90-day failure.
  dat_ocs_abx_gina4 <- analysis_data |>
    dplyr::filter(
      group == "OCS and ABX",
      as.character(gina_step) == GINA_STEP_SUBGROUP
    )

  if ("treatment_failure_90days" %in% names(dat_ocs_abx_gina4) &&
      nrow(dat_ocs_abx_gina4) > 0) {

    fit_ocs_abx_gina4 <- fit_logistic_or(
      dat_ocs_abx_gina4,
      outcome = "treatment_failure_90days",
      exposure = "log_BEC",
      covariates = model_covariates
    )

    save_model_results(
      fit_ocs_abx_gina4,
      "logistic_ocs_abx_gina4_bec_90days.csv"
    )
  }


  # 11.3 OCS + ABX group, comorbidity phenotypes.
  # These were separate successive assignments in the original script.
  # They are now run as distinct subgroups rather than overwriting one object.

  subgroup_filters <- list(
    no_copd_no_selected_comorbidity = function(d) {
      d |>
        dplyr::filter(
          group == "OCS and ABX",
          copd == "0",
          chr_rhinosinusitis == "0",
          eczema == "0",
          rhinitis == "0"
        )
    },

    no_copd_any_selected_comorbidity = function(d) {
      d |>
        dplyr::filter(
          group == "OCS and ABX",
          copd == "0",
          dplyr::if_any(
            c(chr_rhinosinusitis, eczema, rhinitis),
            ~ .x == "1"
          )
        )
    },

    copd_without_selected_comorbidity = function(d) {
      d |>
        dplyr::filter(
          group == "OCS and ABX",
          copd == "1",
          chr_rhinosinusitis == "0",
          eczema == "0",
          rhinitis == "0"
        )
    }
  )

  for (subgroup_name in names(subgroup_filters)) {

    dat_subgroup <- subgroup_filters[[subgroup_name]](analysis_data)

    if (
      "treatment_failure_90days" %in% names(dat_subgroup) &&
      nrow(dat_subgroup) > 0
    ) {

      fit_subgroup <- fit_logistic_or(
        dat_subgroup,
        outcome = "treatment_failure_90days",
        exposure = "log_BEC",
        covariates = model_covariates
      )

      save_model_results(
        fit_subgroup,
        paste0("logistic_", subgroup_name, "_90days.csv")
      )
    }
  }


  # 11.4 ABX group, BEC low vs high, individual comorbidity strata.
  # The source script included the following separate filters.
  comorbidity_variables <- c(
    "copd",
    "chr_rhinosinusitis",
    "eczema",
    "gerd",
    "rhinitis"
  )

  for (comorbidity in comorbidity_variables) {

    if (comorbidity %in% names(analysis_data)) {

      dat_comorbidity <- analysis_data |>
        dplyr::filter(
          BEC_group %in% c("low", "high"),
          group == "ABX",
          .data[[comorbidity]] == "1"
        )

      if (
        "treatment_failure_14days" %in% names(dat_comorbidity) &&
        nrow(dat_comorbidity) > 0
      ) {

        fit_comorbidity <- fit_logistic_or(
          dat_comorbidity,
          outcome = "treatment_failure_14days",
          exposure = "BEC_group",
          covariates = model_covariates
        )

        save_model_results(
          fit_comorbidity,
          paste0(
            "logistic_abx_bec_by_",
            comorbidity,
            "_14days.csv"
          )
        )
      }
    }
  }


  # 11.5 OCS association with treatment failure among high-BEC patients.
  analysis_data <- analysis_data |>
    dplyr::mutate(
      OCS = as.integer(group %in% c("OCS", "OCS and ABX")),
      ABX = as.integer(group %in% c("ABX", "OCS and ABX"))
    )

  dat_high_bec_gina4 <- analysis_data |>
    dplyr::filter(
      BEC_group == "high",
      as.character(gina_step) == GINA_STEP_SUBGROUP
    )

  if (
    "treatment_failure_14days" %in% names(dat_high_bec_gina4) &&
    nrow(dat_high_bec_gina4) > 0
  ) {

    fit_ocs_high_bec <- fit_logistic_or(
      dat_high_bec_gina4,
      outcome = "treatment_failure_14days",
      exposure = "OCS",
      covariates = model_covariates
    )

    save_model_results(
      fit_ocs_high_bec,
      "logistic_ocs_high_bec_gina4_14days.csv"
    )
  }


  # 11.6 ABX association with treatment failure among high-BEC patients.
  dat_high_bec <- analysis_data |>
    dplyr::filter(BEC_group == "high")

  if (
    "treatment_failure_90days" %in% names(dat_high_bec) &&
    nrow(dat_high_bec) > 0
  ) {

    fit_abx_high_bec <- fit_logistic_or(
      dat_high_bec,
      outcome = "treatment_failure_90days",
      exposure = "ABX",
      covariates = model_covariates
    )

    save_model_results(
      fit_abx_high_bec,
      "logistic_abx_high_bec_90days.csv"
    )
  }
}


# =============================================================================
# 12. LOGISTIC REGRESSION ACROSS MULTIPLE FAILURE WINDOWS
# =============================================================================

if (RUN_FAILURE_OVER_TIME) {

  dat_time <- make_failure_by_time(
    analysis_data,
    time_var = "num_days_to_first_exacerbation_since_index",
    cut_points = FAILURE_DAYS
  ) |>
    dplyr::filter(group != "ABX")

  results_by_time <- purrr::map_dfr(
    FAILURE_DAYS,
    function(days) {

      endpoint <- paste0("failure_", days, "days")

      fit <- fit_logistic_or(
        dat_time,
        outcome = endpoint,
        exposure = "BEC_group",
        covariates = model_covariates
      )

      fit$results |>
        dplyr::mutate(days = days)
    }
  )

  save_csv(
    results_by_time,
    "logistic_bec_failure_by_time.csv"
  )

  p_time <- plot_bec_effect_over_time(results_by_time)

  ggplot2::ggsave(
    filename = file.path(
      OUTPUT_DIR,
      "bec_effect_over_time.png"
    ),
    plot = p_time,
    width = 10,
    height = 8,
    dpi = 300
  )

  print(p_time)
}


# =============================================================================
# 13. SURVIVAL ANALYSIS
# =============================================================================

if (RUN_SURVIVAL) {

  check_required_columns(
    analysis_data,
    "num_days_to_first_exacerbation_since_index",
    "survival analysis data"
  )

  survival_data <- analysis_data |>
    dplyr::filter(
      !is.na(num_days_to_first_exacerbation_since_index),
      num_days_to_first_exacerbation_since_index >= 0,
      group == SURVIVAL_GROUP
    ) |>
    dplyr::mutate(
      event_14d = as.integer(
        num_days_to_first_exacerbation_since_index <= 14
      ),
      time_14d = pmin(
        num_days_to_first_exacerbation_since_index,
        14
      )
    )

  # 13.1 Categorical BEC Cox model.
  fit_cox_category <- fit_cox_hr(
    survival_data,
    time = "time_14d",
    event = "event_14d",
    exposure = "BEC_group",
    covariates = model_covariates
  )

  save_model_results(
    fit_cox_category,
    "cox_bec_category_14days.csv"
  )

  print(summary(fit_cox_category$model))

  # 13.2 Continuous BEC Cox model.
  fit_cox_continuous <- fit_cox_hr(
    survival_data,
    time = "time_14d",
    event = "event_14d",
    exposure = "log_BEC",
    covariates = model_covariates
  )

  save_model_results(
    fit_cox_continuous,
    "cox_bec_continuous_14days.csv"
  )

  print(summary(fit_cox_continuous$model))

  # 13.3 Kaplan–Meier curve by BEC category.
  km_fit <- survival::survfit(
    survival::Surv(time_14d, event_14d) ~ BEC_group,
    data = survival_data
  )

  km_plot <- survminer::ggsurvplot(
    km_fit,
    data = survival_data,
    pval = TRUE,
    conf.int = TRUE,
    risk.table = TRUE
  )

  ggplot2::ggsave(
    filename = file.path(
      OUTPUT_DIR,
      "kaplan_meier_bec_14days.png"
    ),
    plot = km_plot$plot,
    width = 10,
    height = 8,
    dpi = 300
  )

  print(km_plot)

  # 13.4 Optional continuous raw BEC model, retained from original script.
  fit_cox_raw_bec <- fit_cox_hr(
    survival_data,
    time = "time_14d",
    event = "event_14d",
    exposure = "bec_pastyear",
    covariates = model_covariates
  )

  save_model_results(
    fit_cox_raw_bec,
    "cox_bec_raw_continuous_14days.csv"
  )

  # 13.5 Proportional hazards diagnostic.
  ph_test <- survival::cox.zph(fit_cox_category$model)

  capture.output(
    print(ph_test),
    file = file.path(OUTPUT_DIR, "cox_ph_assumption_test.txt")
  )

  print(ph_test)
}


# =============================================================================
# 14. ANALYSIS COMPLETION
# =============================================================================

cat(
  "\nAnalysis script completed.\n",
  "Results are saved in: ", normalizePath(OUTPUT_DIR), "\n",
  sep = ""
)

###############################################################################
# END OF SCRIPT
###############################################################################
