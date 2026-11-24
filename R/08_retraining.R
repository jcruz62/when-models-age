# =============================================================================
# 08_retraining.R  (RQ5 extension: once drift is detected, does retraining fix it?)
#
# Run after the locked final test (06), so it is an extension, not part of the
# pre-registered test. Every strategy respects time order: a model used on
# batch b was trained only on batches before b.
#
# Strategies (all lasso, same settings as 03b / 06):
#   never          - the batch 1-6 model is used on every later batch
#   every_batch    - after each batch is scored, retrain on ALL batches so far
#   recent_window  - after each batch, retrain on the most recent 3 batches only
#   on_alert       - after each batch, retrain on all batches so far ONLY if the
#                    two-step alert (drift alarm + labeled spot-check) fired
#
# Assumption: once a batch has been scored, its true labels become available
# for the next retraining (labels arrive late, but before the next batch).
#
# Output: outputs/tables/08_retraining_by_batch.csv
#         outputs/tables/08_retraining_summary.csv
#         outputs/figures/08_retraining.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
gas_levels <- levels(gas_data$gas)
later_batches <- c(7, 8, 9, 10)

# Harm cutoff, computed exactly as in 06 (validation level minus 0.05)
validation <- readr::read_csv(file = file.path(path_tables, "03b_primary_split_metrics.csv"),
                              show_col_types = FALSE)
harm_cutoff <- mean(validation$balanced_accuracy[validation$model == "lasso"]) - 0.05
cat("Harm cutoff:", round(harm_cutoff, 3), "\n")


# ---- 1. Fitting, with a cache so the same training set is fit only once -----

fit_cache <- new.env()

fit_lasso <- function(train_batches) {
  key <- paste(train_batches, collapse = "-")
  if (exists(x = key, envir = fit_cache)) {
    return(get(x = key, envir = fit_cache))
  }
  train_df <- gas_data[gas_data$batch %in% train_batches, ]
  scaler <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
  x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
  model <- glmnet::cv.glmnet(x = x_train, y = train_df$gas, family = "multinomial",
                             alpha = 1, standardize = FALSE,
                             type.measure = "class", nfolds = 5,
                             nlambda = 40, lambda.min.ratio = 0.001)
  fit <- list(model = model, scaler = scaler,
              train_x_raw = as.matrix(train_df[, FEATURE_NAMES]),
              batches = train_batches)
  assign(x = key, value = fit, envir = fit_cache)
  cat("  fitted lasso on batches", key, "\n")
  return(fit)
}

predict_lasso <- function(fit, rows) {
  x_new <- apply_scaler(x = rows[, FEATURE_NAMES], scaler = fit$scaler)
  predicted <- as.vector(predict(object = fit$model, newx = x_new,
                                 s = "lambda.min", type = "class"))
  return(factor(x = predicted, levels = gas_levels))
}


# ---- 2. The two-step alert, as in 06, against the CURRENT training data -----

median_ks_d <- function(reference_x, new_x) {
  d_values <- numeric(length = ncol(reference_x))
  for (j in seq_len(ncol(reference_x))) {
    d_values[j] <- ks.test(x = reference_x[, j], y = new_x[, j], exact = FALSE)$statistic
  }
  return(median(d_values))
}

two_step_alert <- function(fit, batch_df) {
  n_b <- nrow(batch_df)
  # size-matched no-drift threshold (50 draws here, to keep the run short)
  null_d <- numeric(length = 50)
  for (s in 1:50) {
    pseudo_new <- sample(x = nrow(fit$train_x_raw), size = n_b)
    null_d[s] <- median_ks_d(reference_x = fit$train_x_raw[-pseudo_new, ],
                             new_x = fit$train_x_raw[pseudo_new, ])
  }
  threshold <- quantile(x = null_d, probs = 0.95)
  observed_d <- median_ks_d(reference_x = fit$train_x_raw,
                            new_x = as.matrix(batch_df[, FEATURE_NAMES]))
  drift_alarm <- observed_d > threshold

  # labeled spot-check: up to 20 rows of each gas present
  spot_rows <- c()
  for (g in unique(as.character(batch_df$gas))) {
    rows_g <- which(as.character(batch_df$gas) == g)
    spot_rows <- c(spot_rows, rows_g[sample(x = length(rows_g), size = min(20, length(rows_g)))])
  }
  spot_df <- batch_df[spot_rows, ]
  spot_accuracy <- compute_metrics(truth = spot_df$gas,
                                   predicted = predict_lasso(fit = fit, rows = spot_df))$balanced_accuracy
  return(list(alert = drift_alarm & (spot_accuracy < harm_cutoff),
              drift_alarm = drift_alarm, spot_accuracy = spot_accuracy,
              spot_rows = length(spot_rows)))
}


# ---- 3. Run each strategy through batches 7, 8, 9, 10 in time order ---------

strategies <- c("never", "every_batch", "recent_window", "on_alert")
result_rows <- list()

for (strategy in strategies) {
  cat("Strategy:", strategy, "\n")
  training_batches <- TRAIN_BATCHES
  labels_used <- 0          # labeled rows beyond the original training data

  for (b in later_batches) {
    fit <- fit_lasso(train_batches = training_batches)
    batch_df <- gas_data[gas_data$batch == b, ]
    predicted <- predict_lasso(fit = fit, rows = batch_df)
    balanced <- compute_metrics(truth = batch_df$gas, predicted = predicted)$balanced_accuracy

    alert_fired <- NA
    if (strategy == "on_alert") {
      alert_result <- two_step_alert(fit = fit, batch_df = batch_df)
      alert_fired <- alert_result$alert
      labels_used <- labels_used + alert_result$spot_rows
    }

    result_rows[[length(result_rows) + 1]] <- data.frame(
      strategy = strategy, batch = b,
      trained_on = paste0(min(training_batches), "-", max(training_batches)),
      balanced_accuracy = balanced, harmful = balanced < harm_cutoff,
      alert_fired = alert_fired
    )

    # decide the model for the NEXT batch, using labels up to and including b
    seen_batches <- c(TRAIN_BATCHES, later_batches[later_batches <= b])
    if (b < max(later_batches)) {
      if (strategy == "every_batch") {
        training_batches <- seen_batches
        labels_used <- labels_used + nrow(batch_df)
      }
      if (strategy == "recent_window") {
        training_batches <- tail(x = seen_batches, n = 3)
        labels_used <- labels_used + nrow(batch_df)
      }
      if (strategy == "on_alert" && isTRUE(alert_fired)) {
        # retraining needs full labels for every later batch not yet labeled
        newly_needed <- setdiff(x = seen_batches, y = training_batches)
        labels_used <- labels_used + sum(gas_data$batch %in% newly_needed)
        training_batches <- seen_batches
      }
    }
  }
  result_rows[[length(result_rows)]]$labels_used <- labels_used
}

by_batch <- do.call(what = dplyr::bind_rows, args = result_rows)
by_batch <- dplyr::left_join(x = by_batch, y = BATCH_INFO[, c("batch", "month_mid")], by = "batch")
print(by_batch)
readr::write_csv(x = by_batch, file = file.path(path_tables, "08_retraining_by_batch.csv"))

# Summary over batches 8-10 (the batches where an update could already have happened)
summary_table <- dplyr::summarise(
  .data = dplyr::group_by(.data = by_batch[by_batch$batch >= 8, ], strategy),
  mean_balanced_accuracy = mean(balanced_accuracy),
  worst_batch = min(balanced_accuracy),
  harmful_batches = sum(harmful),
  .groups = "drop"
)
retrain_counts <- dplyr::summarise(
  .data = dplyr::group_by(.data = by_batch, strategy),
  retrains = length(unique(trained_on)) - 1,
  extra_labeled_rows = max(labels_used, na.rm = TRUE),
  .groups = "drop"
)
summary_table <- dplyr::left_join(x = summary_table, y = retrain_counts, by = "strategy")
print(as.data.frame(summary_table), digits = 3)
readr::write_csv(x = summary_table, file = file.path(path_tables, "08_retraining_summary.csv"))


# ---- 4. Figure ---------------------------------------------------------------

figure_retrain <- ggplot2::ggplot(
  data = by_batch,
  mapping = ggplot2::aes(x = month_mid, y = balanced_accuracy, colour = strategy)
) +
  ggplot2::geom_hline(yintercept = harm_cutoff, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "Does retraining fix drift? Lasso under four update strategies",
                subtitle = "Each model uses only earlier batches; dashed line = harm cutoff",
                x = "Month", y = "Balanced accuracy", colour = "Strategy") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "08_retraining.png"),
                plot = figure_retrain, width = 8, height = 5, dpi = 150)

cat("Retraining experiment complete.\n")
