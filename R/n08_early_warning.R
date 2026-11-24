# =============================================================================
# n08_early_warning.R  (NHANES, exploratory, after the locked test)
#
# Same rolling-origin idea as UCI 11, with cycles as batches:
#   For each origin t = 1, ..., 7:
#     train      = cycles 1..t
#     validation = cycle t + 1  (harm cutoff = its AUC - 0.05)
#     monitored  = cycles t + 2 .. 9
#   -> 7 lasso timelines, 28 monitored (model, cycle) pairs.
#
# Two kinds of failure, both defined as in n04:
#   harmful        AUC below the timeline's cutoff
#   miscalibrated  observed/expected deaths outside 0.8-1.25
#
# Label-free signals (deaths are not known for 3 years, so no spot-check):
#   drift_ratio     median KS D of the 43 blood tests / size-matched threshold
#   adjusted_ratio  the same on demographic-adjusted residuals
#   output_ratio    KS D of the lasso's predicted risks / its threshold
#   risk_change     mean predicted risk now minus in the validation cycle
#
# Analyses: does a signal at cycle j predict failure at cycle j + 1 (AUC of
# the signal), how often each signal fires on cycles that are still fine,
# and Kaplan-Meier curves of years from end of training to first failure.
#
# Output: outputs/tables/n08_pairs.csv, n08_signals.csv, n08_survival.csv
#         outputs/figures/n08_time_to_failure.png
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)
ORIGINS <- 1:7
N_DRAWS <- 30

fits <- list()
for (t in ORIGINS) {
  origin_rows <- nhanes[nhanes$cycle %in% CYCLES[1:t], ]
  fits[[t]] <- fit_nhanes_model(model_name = "lasso", train_rows = origin_rows)
}
set.seed(seed = MASTER_SEED + 8)

pair_rows <- list()
for (t in ORIGINS) {
  fit <- fits[[t]]
  train_rows <- nhanes[nhanes$cycle %in% CYCLES[1:t], ]
  train_x <- transform_predictors(data = train_rows)[, BIOMARKERS]
  adjustment <- fit_demographic_adjustment(train_rows = train_rows)
  train_resid <- demographic_residuals(adjustment = adjustment, rows = train_rows)
  train_risk <- predict_risk(fit = fit, new_rows = train_rows) |>
    matrix(data = _, ncol = 1)

  validation_rows <- nhanes[nhanes$cycle == CYCLES[t + 1], ]
  validation_risk <- predict_risk(fit = fit, new_rows = validation_rows)
  cutoff <- auc_of(outcome = validation_rows$death_3y, risk = validation_risk) - 0.05

  for (j in (t + 2):9) {
    rows <- nhanes[nhanes$cycle == CYCLES[j], ]
    risk <- predict_risk(fit = fit, new_rows = rows)
    new_x <- transform_predictors(data = rows)[, BIOMARKERS]
    new_resid <- demographic_residuals(adjustment = adjustment, rows = rows)
    new_risk <- matrix(data = risk, ncol = 1)
    auc <- auc_of(outcome = rows$death_3y, risk = risk)
    oe <- observed_expected(outcome = rows$death_3y, risk = risk)

    # Each signal = observed drift / its no-drift threshold (above 1 = fires).
    # The threshold is computed right after its D, in the same order as before,
    # so the random draws (and results) are unchanged.
    drift_d <- median_ks_d(reference_x = train_x, new_x = new_x)
    drift_threshold <- size_matched_threshold(reference_x = train_x, new_size = nrow(rows), n_draws = N_DRAWS)
    adjusted_d <- median_ks_d(reference_x = train_resid, new_x = new_resid)
    adjusted_threshold <- size_matched_threshold(reference_x = train_resid, new_size = nrow(rows), n_draws = N_DRAWS)
    output_d <- median_ks_d(reference_x = train_risk, new_x = new_risk)
    output_threshold <- size_matched_threshold(reference_x = train_risk, new_size = nrow(rows), n_draws = 200)

    years_since <- cycle_year(cycle_label = CYCLES[j]) - cycle_year(cycle_label = CYCLES[t])
    pair_rows[[length(pair_rows) + 1]] <- data.frame(
      origin = t, trained_on = paste0(CYCLES[1], " to ", CYCLES[t]), cycle_index = j, cycle = CYCLES[j],
      years_since_training = years_since,
      cutoff = cutoff, auc = auc, observed_expected = oe,
      harmful = auc < cutoff, miscalibrated = oe < 0.8 | oe > 1.25,
      drift_ratio = drift_d / drift_threshold,
      adjusted_ratio = adjusted_d / adjusted_threshold,
      output_ratio = output_d / output_threshold,
      risk_change = mean(risk) - mean(validation_risk))
  }
  cat("origin", t, "done\n")
}
pairs <- dplyr::bind_rows(pair_rows) |>
  dplyr::mutate(failed = harmful | miscalibrated) |>
  dplyr::arrange(origin, cycle_index)
# The next cycle's outcome for the same timeline
pairs$next_failed <- NA
for (r in seq_len(nrow(pairs))) {
  nxt <- which(pairs$origin == pairs$origin[r] & pairs$cycle_index == pairs$cycle_index[r] + 1)
  if (length(nxt) == 1) {
    pairs$next_failed[r] <- pairs$failed[nxt]
  }
}
print(pairs[, c("origin", "cycle", "cutoff", "auc", "observed_expected", "harmful", "miscalibrated",
                "drift_ratio", "adjusted_ratio", "output_ratio", "risk_change")], digits = 3)
readr::write_csv(x = pairs, file = file.path(path_tables, "n08_pairs.csv"))
cat("\nPairs:", nrow(pairs), " harmful:", sum(pairs$harmful), " miscalibrated:", sum(pairs$miscalibrated), "\n")

# ---- Signals: false firing and next-cycle prediction -------------------------
signal_auc <- function(signal, outcome) {
  if (length(unique(outcome)) < 2) {
    return(NA)
  }
  return(auc_of(outcome = as.integer(outcome), risk = signal))
}
eligible <- pairs[!pairs$failed & !is.na(pairs$next_failed), ]
fine <- pairs[!pairs$failed, ]
signal_rows <- list()
for (s in c("drift_ratio", "adjusted_ratio", "output_ratio")) {
  signal_rows[[length(signal_rows) + 1]] <- data.frame(
    signal = s,
    fired_on_fine = mean(fine[[s]] > 1),
    fired_on_failed = mean(pairs[[s]][pairs$failed] > 1),
    auc_failed_now = signal_auc(signal = pairs[[s]], outcome = pairs$failed),
    auc_next_failure = signal_auc(signal = eligible[[s]], outcome = eligible$next_failed),
    eligible_pairs = nrow(eligible), next_failures = sum(eligible$next_failed))
}
signal_rows[[length(signal_rows) + 1]] <- data.frame(
  signal = "abs(risk_change)", fired_on_fine = NA, fired_on_failed = NA,
  auc_failed_now = signal_auc(signal = abs(pairs$risk_change), outcome = pairs$failed),
  auc_next_failure = signal_auc(signal = abs(eligible$risk_change), outcome = eligible$next_failed),
  eligible_pairs = nrow(eligible), next_failures = sum(eligible$next_failed))
signal_table <- dplyr::bind_rows(signal_rows)
print(signal_table, digits = 3)
readr::write_csv(x = signal_table, file = file.path(path_tables, "n08_signals.csv"))

# ---- Kaplan-Meier: years to first failure -----------------------------------
survival_rows <- list()
for (t in ORIGINS) {
  tl <- pairs[pairs$origin == t, ]
  for (event in c("harmful", "miscalibrated", "failed")) {
    if (any(tl[[event]])) {
      survival_rows[[length(survival_rows) + 1]] <- data.frame(
        origin = t, event_type = event, years = min(tl$years_since_training[tl[[event]]]), event = 1)
    } else {
      survival_rows[[length(survival_rows) + 1]] <- data.frame(
        origin = t, event_type = event, years = max(tl$years_since_training), event = 0)
    }
  }
}
survival_df <- dplyr::bind_rows(survival_rows)
print(survival_df)
readr::write_csv(x = survival_df, file = file.path(path_tables, "n08_survival.csv"))

km_rows <- list()
for (event in c("harmful", "miscalibrated", "failed")) {
  d <- survival_df[survival_df$event_type == event, ]
  km <- survival::survfit(formula = survival::Surv(time = years, event = event) ~ 1, data = d)
  cat("\n", event, "\n")
  print(summary(object = km))
  km_rows[[length(km_rows) + 1]] <- data.frame(event_type = event, years = c(0, km$time),
                                               still_reliable = c(1, km$surv))
}
km_df <- dplyr::bind_rows(km_rows)
km_df$event_type <- factor(x = km_df$event_type, levels = c("harmful", "miscalibrated", "failed"),
                           labels = c("AUC below cutoff", "Calibration off (O/E outside 0.8-1.25)",
                                      "Either"))
figure_km <- ggplot2::ggplot(data = km_df,
                             mapping = ggplot2::aes(x = years, y = still_reliable, colour = event_type)) +
  ggplot2::geom_step(linewidth = 1) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "How long does a mortality model stay reliable? (7 lasso timelines)",
                subtitle = "Kaplan-Meier: share of models not yet failed, by years since the end of training",
                x = "Years since end of training", y = "Share still reliable", colour = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(filename = file.path(path_figures, "n08_time_to_failure.png"), plot = figure_km,
                width = 8, height = 5, dpi = 150)
