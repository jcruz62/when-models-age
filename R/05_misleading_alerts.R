# =============================================================================
# 05_misleading_alerts.R  (Phases 5-6, RQ2 + RQ3 + RQ4)
#
# PART A (built): Negative-control simulation, "gas mix changes, nothing else"
#
#   Clinical analogy: to estimate a screening test's SPECIFICITY you need
#   healthy patients. The real batches all lost performance, so they are all
#   "sick". Here we build "healthy" cases on purpose: monitoring samples drawn
#   from batch 1 itself (same sensors, same week), but with a DIFFERENT gas mix.
#   Per-gas recall should not change, so a good detector should mostly stay
#   quiet. Any alert here is a misleading alert.
#
#   Two detectors are compared:
#     1. Pooled KS (label-free): median KS D over 128 features, all gases pooled.
#        Expected to be fooled, because pooled features are a MIXTURE of the
#        per-gas distributions and the mixture weights changed.
#     2. Class-conditional KS (needs labels, so it is a retrospective audit):
#        KS D computed within each gas, then averaged. The gas mix cancels out,
#        so it should stay quiet.
#
#   Alert thresholds are calibrated on separate "same mix" draws so that each
#   detector has a ~5% false-alarm rate when nothing changes.
#
# PART B (TODO): define "meaningful drop", label real batches as
#   harmful / misleading / missed (Table 3), concentration-only scenario.
#
# Output: outputs/tables/05_mix_shift_simulation.csv
#         outputs/figures/05_mix_shift_alert_rates.png   (Figure 6 draft)
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
batch1   <- gas_data[gas_data$batch == 1, ]
gas_levels <- levels(gas_data$gas)


# ---- 1. Settings ------------------------------------------------------------

N_MONITOR     <- 150   # rows in each simulated monitoring sample
N_CALIBRATION <- 200   # "same mix" draws used only to set thresholds
N_REPLICATES  <- 100   # draws per scenario used for results
MIN_ROWS_PER_GAS <- 5  # class-conditional KS skips gases with fewer rows


# ---- 2. Split batch 1: reference half vs monitoring pool --------------------
# Stratified by gas: half of each gas goes to the reference set, so both
# halves contain every gas.

reference_rows <- integer(length = 0)
for (gas_name in gas_levels) {
  rows_of_gas <- which(batch1$gas == gas_name)
  n_take      <- floor(length(rows_of_gas) / 2)
  # sample() picks n_take row numbers at random, without replacement
  reference_rows <- c(reference_rows,
                      sample(x = rows_of_gas, size = n_take, replace = FALSE))
}

reference_df <- batch1[reference_rows, ]
pool_df      <- batch1[-reference_rows, ]
cat("Reference rows:", nrow(reference_df), " | Monitoring pool rows:", nrow(pool_df), "\n")
print(table(pool = pool_df$gas))


# ---- 3. Model trained on the reference half ---------------------------------
# lambda.1se (the largest lambda within 1 SE of the best CV error) gives a
# simpler, more stable model than lambda.min, which picked a near-zero
# penalty in script 03.

scaler  <- fit_scaler(training_x = reference_df[, FEATURE_NAMES])
x_ref   <- apply_scaler(x = reference_df[, FEATURE_NAMES], scaler = scaler)
x_pool  <- apply_scaler(x = pool_df[, FEATURE_NAMES], scaler = scaler)

lasso_model <- glmnet::cv.glmnet(x = x_ref,
                                 y = reference_df$gas,
                                 family = "multinomial",
                                 alpha = 1,
                                 standardize = FALSE,
                                 type.measure = "class",
                                 nfolds = 5)

# Predict every pool row ONCE. Each simulated sample just re-uses these
# predictions for the rows it draws, which is much faster.
pool_predictions <- predict(object = lasso_model, newx = x_pool,
                            s = "lambda.1se", type = "class")
pool_predictions <- factor(x = as.vector(pool_predictions), levels = gas_levels)


# ---- 4. Gas-mix scenarios ---------------------------------------------------
# Each scenario is a vector of target proportions (names = gas, sums to 1).

batch1_mix <- prop.table(table(batch1$gas))
batch2_mix <- prop.table(table(gas_data$gas[gas_data$batch == 2]))

no_toluene_mix <- batch1_mix
no_toluene_mix["Toluene"] <- 0
no_toluene_mix <- no_toluene_mix / sum(no_toluene_mix)

acetone_80_mix <- batch1_mix
acetone_80_mix[] <- 0.2 / (length(gas_levels) - 1)  # [] keeps the names
acetone_80_mix["Acetone"] <- 0.8

scenarios <- list(
  "Same mix as batch 1 (no change)" = batch1_mix,
  "Batch 2's real gas mix"           = batch2_mix,
  "Toluene removed (like batches 3-5)" = no_toluene_mix,
  "80% acetone (extreme)"            = acetone_80_mix
)


# ---- 5. Helper functions ----------------------------------------------------

# Draw a monitoring sample with the target gas proportions.
# Rows are drawn WITH replacement from the pool, because some gases have only
# ~15 pool rows. (Caveat for the report: repeated rows add ties.)
draw_monitoring_sample <- function(target_mix) {
  counts <- round(x = N_MONITOR * target_mix)
  sampled_rows <- integer(length = 0)
  for (gas_name in names(counts)) {
    if (counts[gas_name] > 0) {
      rows_of_gas <- which(pool_df$gas == gas_name)
      sampled_rows <- c(sampled_rows,
                        sample(x = rows_of_gas, size = counts[gas_name], replace = TRUE))
    }
  }
  return(sampled_rows)
}

# Median KS D across the 128 features (an effect size; no p-values needed).
median_ks_d <- function(x_a, x_b) {
  d_values <- numeric(length = ncol(x_a))
  for (j in seq_len(ncol(x_a))) {
    d_values[j] <- suppressWarnings(
      ks.test(x = x_a[, j], y = x_b[, j], exact = FALSE)$statistic
    )
  }
  return(median(d_values))
}

# Pooled detector: ignores gas labels.
pooled_ks <- function(sampled_rows) {
  value <- median_ks_d(x_a = reference_df[, FEATURE_NAMES],
                       x_b = pool_df[sampled_rows, FEATURE_NAMES])
  return(value)
}

# Class-conditional detector: compares each gas with the same gas in the
# reference, then averages over gases (each gas counts equally).
conditional_ks <- function(sampled_rows) {
  sample_gas <- pool_df$gas[sampled_rows]
  per_gas_d  <- c()
  for (gas_name in gas_levels) {
    in_sample <- sampled_rows[sample_gas == gas_name]
    if (length(in_sample) >= MIN_ROWS_PER_GAS) {
      d_g <- median_ks_d(
        x_a = reference_df[reference_df$gas == gas_name, FEATURE_NAMES],
        x_b = pool_df[in_sample, FEATURE_NAMES]
      )
      per_gas_d <- c(per_gas_d, d_g)
    }
  }
  return(mean(per_gas_d))
}


# ---- 6. Calibrate thresholds on "no change" draws ---------------------------
# The 95th percentile of each score under "same mix" draws = alert threshold.
# By construction, each detector then alerts ~5% of the time when nothing
# changes (false-alarm rate ~ 1 - specificity = 0.05).

cat("\nCalibrating thresholds on", N_CALIBRATION, "no-change draws...\n")
calibration_pooled      <- numeric(length = N_CALIBRATION)
calibration_conditional <- numeric(length = N_CALIBRATION)

for (r in seq_len(N_CALIBRATION)) {
  rows <- draw_monitoring_sample(target_mix = batch1_mix)
  calibration_pooled[r]      <- pooled_ks(sampled_rows = rows)
  calibration_conditional[r] <- conditional_ks(sampled_rows = rows)
}

threshold_pooled      <- quantile(x = calibration_pooled, probs = 0.95)
threshold_conditional <- quantile(x = calibration_conditional, probs = 0.95)
cat("Pooled KS threshold:", round(threshold_pooled, 3),
    " | Class-conditional KS threshold:", round(threshold_conditional, 3), "\n")


# ---- 7. Run every scenario --------------------------------------------------

result_rows <- list()

for (scenario_name in names(scenarios)) {
  cat("Scenario:", scenario_name, "\n")
  target_mix <- scenarios[[scenario_name]]

  for (r in seq_len(N_REPLICATES)) {
    rows    <- draw_monitoring_sample(target_mix = target_mix)
    metrics <- compute_metrics(truth = pool_df$gas[rows],
                               predicted = pool_predictions[rows])

    score_pooled      <- pooled_ks(sampled_rows = rows)
    score_conditional <- conditional_ks(sampled_rows = rows)

    result_rows[[length(result_rows) + 1]] <- data.frame(
      scenario = scenario_name,
      replicate = r,
      accuracy = metrics$accuracy,
      balanced_accuracy = metrics$balanced_accuracy,
      pooled_ks = score_pooled,
      conditional_ks = score_conditional,
      pooled_alert = score_pooled > threshold_pooled,
      conditional_alert = score_conditional > threshold_conditional
    )
  }
}

simulation_results <- do.call(what = rbind, args = result_rows)


# ---- 8. Summarise: alert rates with Monte Carlo standard errors -------------
# Alert rate is a proportion p over N_REPLICATES draws, so its Monte Carlo
# SE = sqrt(p * (1 - p) / N_REPLICATES).

summary_table <- simulation_results |>
  dplyr::group_by(scenario) |>
  dplyr::summarise(
    mean_accuracy          = mean(accuracy),
    mean_balanced_accuracy = mean(balanced_accuracy),
    pooled_alert_rate      = mean(pooled_alert),
    pooled_alert_mcse      = sqrt(pooled_alert_rate * (1 - pooled_alert_rate) / dplyr::n()),
    conditional_alert_rate = mean(conditional_alert),
    conditional_alert_mcse = sqrt(conditional_alert_rate * (1 - conditional_alert_rate) / dplyr::n()),
    .groups = "drop"
  )

# Keep the scenarios in the order they were defined (not alphabetical).
summary_table$scenario <- factor(x = summary_table$scenario, levels = names(scenarios))
summary_table <- summary_table[order(summary_table$scenario), ]

print(as.data.frame(summary_table), digits = 3)
readr::write_csv(x = summary_table,
                 file = file.path(path_tables, "05_mix_shift_simulation.csv"))


# ---- 9. Figure: how often each detector alerts when it should stay quiet ----

plot_data <- tidyr::pivot_longer(
  data = summary_table[, c("scenario", "pooled_alert_rate", "conditional_alert_rate")],
  cols = c("pooled_alert_rate", "conditional_alert_rate"),
  names_to = "detector",
  values_to = "alert_rate"
)
plot_data$detector <- factor(
  x = plot_data$detector,
  levels = c("pooled_alert_rate", "conditional_alert_rate"),
  labels = c("Pooled KS (label-free)", "Class-conditional KS (uses labels)")
)

figure_alerts <- ggplot2::ggplot(
  data = plot_data,
  mapping = ggplot2::aes(x = scenario, y = alert_rate, fill = detector)
) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
  ggplot2::geom_hline(yintercept = 0.05, linetype = "dashed") +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = "Only the gas mix changes: how often does each detector alert?",
    subtitle = "Every alert here is misleading (same sensors, same week). Dashed line = 5% target.",
    x = NULL, y = "Alert rate", fill = NULL
  ) +
  # label_wrap() breaks long scenario names onto several lines so they fit.
  ggplot2::scale_x_discrete(labels = scales::label_wrap(width = 18)) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")

ggplot2::ggsave(filename = file.path(path_figures, "05_mix_shift_alert_rates.png"),
                plot = figure_alerts, width = 9, height = 5.5, dpi = 150)


# =============================================================================
# PART B (TODO, next session)
# =============================================================================
# B1. Define "meaningful performance drop" BEFORE looking at results
#     (e.g., balanced accuracy more than X points below the reference CV value).
# B2. Label each real batch (script 03 + 04 outputs) as harmful / misleading /
#     missed / quiet -> Table 3.
# B3. Concentration-only scenario: same gas mix, but draw batch-1 rows
#     weighted toward low or high ppmv. Does performance drop? Do alerts fire?
