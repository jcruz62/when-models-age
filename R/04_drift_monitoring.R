# =============================================================================
# 04_drift_monitoring.R  (Phase 4, RQ2: how often do drift indicators alert
#                         without meaningful performance loss?)
#
# Reference data = batch 1 (same as Setup A, so drift scores line up with the
# performance curve from script 03). For each later batch we compute:
#
#   A. Feature-by-feature KS statistic D_j = sup_x |F_ref,j(x) - F_new,j(x)|
#      - Reported as an EFFECT SIZE (median D over 128 features), plus the
#        number of features flagged after Benjamini-Hochberg correction.
#      - With n in the hundreds-thousands, almost every p-value is tiny, so
#        "significant" alone is not useful. That's the point to show.
#
#   B. Domain-classifier AUC (multivariate detector, ch 4-6 methods)
#      - Train a lasso logistic regression to tell "batch 1" from "batch b".
#      - Cross-validated AUC ~ 0.5 -> batches look alike; AUC -> 1 -> strong shift.
#      - Uses no gas labels, so it is a label-free monitor.
#
#   C. A calibrated alert threshold for median KS D
#      - Randomly split batch 1 in half many times; each split has NO drift by
#        construction. The 95th percentile of median D under these splits is
#        the alert threshold (controls the false-alarm rate at ~5%).
#
# Output: outputs/tables/04_drift_by_batch.csv
#         outputs/figures/04_alerts_vs_performance.png   (Figure 5 draft)
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))

reference_df <- gas_data[gas_data$batch %in% SETUP_A_TRAIN_BATCHES, ]
cat("Reference rows:", nrow(reference_df), "\n")


# ---- 1. Helper: KS D for every feature --------------------------------------

ks_by_feature <- function(reference_x, new_x) {
  d_values <- numeric(length = length(FEATURE_NAMES))
  p_values <- numeric(length = length(FEATURE_NAMES))

  for (j in seq_along(FEATURE_NAMES)) {
    # exact = FALSE uses the large-sample p-value (needed when there are ties).
    # suppressWarnings() hides the "ties present" warning, which is expected
    # for sensor readings.
    ks_result <- suppressWarnings(
      ks.test(x = reference_x[, j], y = new_x[, j], exact = FALSE)
    )
    d_values[j] <- unname(ks_result$statistic)
    p_values[j] <- ks_result$p.value
  }

  # Benjamini-Hochberg controls the false discovery rate across 128 tests.
  p_adjusted <- p.adjust(p = p_values, method = "BH")

  return(list(d = d_values, p_adjusted = p_adjusted))
}


# ---- 2. Helper: domain-classifier AUC ---------------------------------------

domain_classifier_auc <- function(reference_x, new_x) {
  combined_x <- rbind(as.matrix(reference_x), as.matrix(new_x))
  is_new     <- c(rep(x = 0, times = nrow(reference_x)),
                  rep(x = 1, times = nrow(new_x)))

  # type.measure = "auc" makes cv.glmnet report cross-validated AUC.
  # standardize = TRUE is fine here: this model only measures separability.
  cv_fit <- glmnet::cv.glmnet(x = combined_x,
                              y = is_new,
                              family = "binomial",
                              alpha = 1,
                              type.measure = "auc",
                              nfolds = 5)

  # cvm = mean CV metric at each lambda; take the value at lambda.min.
  best_auc <- cv_fit$cvm[cv_fit$lambda == cv_fit$lambda.min]
  return(best_auc)
}


# ---- 3. Calibrate the median-D alert threshold on "no drift" splits ---------
# Caveat for the report: the null distribution of D depends on sample size,
# and half of batch 1 (~220 rows) is smaller than most later batches.
# Refining this (e.g., matching sample sizes) is a good extension.

n_null_splits  <- 200
null_median_d  <- numeric(length = n_null_splits)
reference_x    <- reference_df[, FEATURE_NAMES]

for (s in seq_len(n_null_splits)) {
  half_rows <- sample(x = seq_len(nrow(reference_x)),
                      size = floor(nrow(reference_x) / 2))
  ks_null <- ks_by_feature(reference_x = reference_x[half_rows, ],
                           new_x = reference_x[-half_rows, ])
  null_median_d[s] <- median(ks_null$d)
}

median_d_threshold <- quantile(x = null_median_d, probs = 0.95)
cat("Alert threshold for median KS D (95th pct of no-drift splits):",
    round(x = median_d_threshold, digits = 3), "\n")


# ---- 4. Drift scores for each later batch -----------------------------------
# Batches 9-10 are included because Setup A never tunes on them. When you
# move to the primary 1-6 / 7-8 / 9-10 split, re-run with reference =
# TRAIN_BATCHES and stop at VALIDATE_BATCHES.

drift_rows <- list()
for (b in setdiff(x = 1:10, y = SETUP_A_TRAIN_BATCHES)) {
  new_x <- gas_data[gas_data$batch == b, FEATURE_NAMES]

  ks_result <- ks_by_feature(reference_x = reference_x, new_x = new_x)
  auc_value <- domain_classifier_auc(reference_x = reference_x, new_x = new_x)

  drift_rows[[length(drift_rows) + 1]] <- data.frame(
    batch = b,
    n_new = nrow(new_x),
    median_ks_d = median(ks_result$d),
    n_features_flagged_bh = sum(ks_result$p_adjusted < 0.05),
    domain_auc = auc_value,
    ks_alert = median(ks_result$d) > median_d_threshold
  )
  cat("Batch", b, "done\n")
}

drift_by_batch <- do.call(what = rbind, args = drift_rows)
drift_by_batch <- dplyr::left_join(x = drift_by_batch,
                                   y = BATCH_INFO[, c("batch", "month_mid")],
                                   by = "batch")
print(drift_by_batch)
readr::write_csv(x = drift_by_batch,
                 file = file.path(path_tables, "04_drift_by_batch.csv"))


# ---- 5. Figure 5 draft: drift scores vs measured performance ----------------
# Needs 03_temporal_baseline.R to have run first.

performance <- readr::read_csv(file = file.path(path_tables, "03_setupA_metrics.csv"),
                               show_col_types = FALSE)
lasso_performance <- performance[performance$model == "lasso",
                                 c("batch", "balanced_accuracy")]

alerts_vs_perf <- dplyr::left_join(x = drift_by_batch, y = lasso_performance,
                                   by = "batch")

plot_long <- tidyr::pivot_longer(
  data = alerts_vs_perf[, c("month_mid", "median_ks_d", "domain_auc",
                            "balanced_accuracy")],
  cols = c("median_ks_d", "domain_auc", "balanced_accuracy"),
  names_to = "measure",
  values_to = "value"
)

figure_alerts <- ggplot2::ggplot(
  data = plot_long,
  mapping = ggplot2::aes(x = month_mid, y = value, colour = measure)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::geom_hline(yintercept = median_d_threshold, linetype = "dotted") +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = "Drift scores vs measured performance (reference = batch 1)",
    subtitle = "Dotted line = calibrated alert threshold for median KS D",
    x = "Month", y = "Value", colour = NULL
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "04_alerts_vs_performance.png"),
                plot = figure_alerts, width = 8, height = 5, dpi = 150)

# Only 9 later batches -> describe the relationship; don't claim a
# significant correlation from 9 points.
