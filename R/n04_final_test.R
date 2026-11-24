# =============================================================================
# n04_final_test.R  (NHANES: the one-time final test, choices locked)
#
# LOCKED BEFORE ANY 2011-2016 OUTCOME WAS USED (from n03 results only):
#   1. Primary model: lasso logistic regression (best mean validation AUC in
#      n03). Forest, KNN and tree are secondary.
#   2. Harmful: lasso AUC more than 0.05 below its mean validation AUC.
#   3. Also reported (secondary, fixed now): "miscalibrated" = observed/expected
#      deaths outside 0.8-1.25.
#   4. Drift alarm (label-free): median KS D over the 43 blood tests vs
#      1999-2006, above a size-matched 95th-percentile no-drift threshold.
#      Also reported: the same check on demographic-adjusted residuals.
#   5. Second step: deaths take 3 years to observe, so a labeled spot-check is
#      not possible. The second step is a MODEL-OUTPUT check instead: KS D
#      between the lasso's predicted risks in the new cycle and in 1999-2006,
#      above its size-matched 95th-percentile threshold. Two-step alert =
#      drift alarm AND model-output alarm. (Prediction-aware monitoring.)
#   6. Monitoring is judged on all 5 later cycles (2 validation + 3 test).
#
# Output: outputs/tables/n04_final_test.csv, n04_monitoring.csv
#         outputs/figures/n04_auc.png, n04_calibration.png
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)
MODELS <- c("lasso", "knn", "tree", "forest")
LATER <- c(VALIDATE_CYCLES, TEST_CYCLES)
train_df <- nhanes[nhanes$period == "train", ]

fits <- list()
for (model_name in MODELS) {
  fits[[model_name]] <- fit_nhanes_model(model_name = model_name, train_rows = train_df)
}

# ---- 1. Performance on every later cycle ---------------------------------------
result_rows <- list()
for (c_new in LATER) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  for (model_name in MODELS) {
    risk <- predict_risk(fit = fits[[model_name]], new_rows = rows)
    ci <- auc_ci(outcome = rows$death_3y, risk = risk)
    result_rows[[length(result_rows) + 1]] <- data.frame(
      model = model_name, cycle = c_new, period = rows$period[1], n = nrow(rows),
      deaths = sum(rows$death_3y), auc = auc_of(outcome = rows$death_3y, risk = risk),
      auc_low = ci[["low"]], auc_high = ci[["high"]],
      observed_expected = observed_expected(outcome = rows$death_3y, risk = risk),
      expected_deaths = sum(risk))
  }
}
results <- dplyr::bind_rows(result_rows)
lasso_validation <- results |>
  dplyr::filter(model == "lasso", period == "validate")
validation_auc <- mean(lasso_validation$auc)
harm_cutoff <- validation_auc - 0.05
results$harmful <- results$auc < harm_cutoff
results$miscalibrated <- results$observed_expected < 0.8 | results$observed_expected > 1.25
cat("Lasso mean validation AUC:", round(validation_auc, 3), " harm cutoff:", round(harm_cutoff, 3), "\n")
print(results, digits = 3)
readr::write_csv(x = results, file = file.path(path_tables, "n04_final_test.csv"))

# ---- 2. Monitoring on the 5 later cycles --------------------------------------
train_x <- transform_predictors(data = train_df)[, BIOMARKERS]
adjustment <- fit_demographic_adjustment(train_rows = train_df)
train_resid <- demographic_residuals(adjustment = adjustment, rows = train_df)
# The output check compares risk scores; ncol = 1 makes them a one-column matrix
train_risk <- predict_risk(fit = fits$lasso, new_rows = train_df) |>
  matrix(data = _, ncol = 1)

monitor_rows <- list()
for (c_new in LATER) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  new_x <- transform_predictors(data = rows)[, BIOMARKERS]
  new_resid <- demographic_residuals(adjustment = adjustment, rows = rows)
  new_risk <- predict_risk(fit = fits$lasso, new_rows = rows) |>
    matrix(data = _, ncol = 1)
  raw_d <- median_ks_d(reference_x = train_x, new_x = new_x)
  raw_thr <- size_matched_threshold(reference_x = train_x, new_size = nrow(rows))
  adj_d <- median_ks_d(reference_x = train_resid, new_x = new_resid)
  adj_thr <- size_matched_threshold(reference_x = train_resid, new_size = nrow(rows))
  risk_d <- median_ks_d(reference_x = train_risk, new_x = new_risk)
  risk_thr <- size_matched_threshold(reference_x = train_risk, new_size = nrow(rows), n_draws = 500)
  lasso_row <- results[results$model == "lasso" & results$cycle == c_new, ]
  monitor_rows[[length(monitor_rows) + 1]] <- data.frame(
    cycle = c_new, period = rows$period[1],
    raw_d = raw_d, raw_threshold = raw_thr, drift_alarm = raw_d > raw_thr,
    adjusted_d = adj_d, adjusted_threshold = adj_thr, adjusted_alarm = adj_d > adj_thr,
    risk_d = risk_d, risk_threshold = risk_thr, output_alarm = risk_d > risk_thr,
    two_step_alert = (raw_d > raw_thr) & (risk_d > risk_thr),
    mean_predicted_risk = mean(new_risk), observed_death_rate = mean(rows$death_3y),
    lasso_auc = lasso_row$auc, harmful = lasso_row$harmful, miscalibrated = lasso_row$miscalibrated)
}
monitoring <- dplyr::bind_rows(monitor_rows)
print(monitoring, digits = 3)
readr::write_csv(x = monitoring, file = file.path(path_tables, "n04_monitoring.csv"))
for (rule in c("drift_alarm", "adjusted_alarm", "output_alarm", "two_step_alert")) {
  fired <- monitoring[[rule]]
  harmful <- monitoring$harmful
  miscalibrated <- monitoring$miscalibrated
  # sprintf() fills each %d (whole number) and %-15s (text, 15 wide) in order
  message_line <- sprintf(
    fmt = "%-15s fired %d/5 | harmful caught %d/%d | fine but fired %d/%d | miscalibrated caught %d/%d\n",
    rule, sum(fired),
    sum(fired & harmful), sum(harmful),
    sum(fired & !harmful), sum(!harmful),
    sum(fired & miscalibrated), sum(miscalibrated))
  cat(message_line)
}

# ---- 3. Figures -----------------------------------------------------------------
results$year <- cycle_year(cycle_label = results$cycle)
lasso_results <- results |>
  dplyr::filter(model == "lasso")
figure_auc <- ggplot2::ggplot(data = results, mapping = ggplot2::aes(x = year, y = auc, colour = model)) +
  ggplot2::annotate(geom = "rect", xmin = 2011.4, xmax = Inf, ymin = -Inf, ymax = Inf, alpha = 0.08) +
  ggplot2::geom_hline(yintercept = harm_cutoff, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_errorbar(data = lasso_results,
                         mapping = ggplot2::aes(ymin = auc_low, ymax = auc_high), width = 0.3) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_y_continuous(limits = c(0.4, 1)) +
  ggplot2::labs(title = "NHANES: AUC for 3-year death, models trained on 1999-2006",
                subtitle = "Shaded = test cycles (scored once); dashed line = harm cutoff; bars = lasso 95% CI",
                x = "Cycle (middle year)", y = "AUC", colour = "Model") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n04_auc.png"), plot = figure_auc,
                width = 8, height = 5, dpi = 150)

figure_cal <- ggplot2::ggplot(data = lasso_results,
                              mapping = ggplot2::aes(x = year, y = observed_expected)) +
  ggplot2::annotate(geom = "rect", xmin = -Inf, xmax = Inf, ymin = 0.8, ymax = 1.25, alpha = 0.10, fill = "#2F6F8F") +
  ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_line(linewidth = 1, colour = "#14213D") +
  ggplot2::geom_point(size = 3, colour = "#14213D") +
  ggplot2::scale_y_continuous(limits = c(0, 2)) +
  ggplot2::labs(title = "Lasso calibration: observed / expected deaths",
                subtitle = "1 = predicted deaths match observed; shaded band = 0.8-1.25",
                x = "Cycle (middle year)", y = "Observed / expected") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n04_calibration.png"), plot = figure_cal,
                width = 8, height = 4.5, dpi = 150)
