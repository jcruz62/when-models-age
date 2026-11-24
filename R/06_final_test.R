# =============================================================================
# 06_final_test.R  (the ONE look at the locked test batches 9 and 10)
#
# LOCKED CHOICES (fixed on 2026-11-22, before this script was first run;
# chosen using batches 1-8 only):
#   1. Primary model: lasso multinomial logistic regression, trained on
#      batches 1-6 (best on validation batches 7 and 8 in 03b).
#      KNN, tree and forest are reported as secondary comparisons.
#   2. "Harmful" batch: lasso balanced accuracy more than 0.05 below its
#      mean validation balanced accuracy (batches 7-8, from 03b).
#   3. Drift alarm (label-free): median KS D over the 128 features, comparing
#      the new batch with batches 1-6, is above the 95th percentile of median D
#      under no drift. The no-drift distribution is built at the SAME sample
#      size as the batch being monitored (random training rows vs the rest of
#      the training rows), because null D depends on sample size.
#   4. Two-step alert: the drift alarm fires AND a labeled spot-check
#      (up to 20 rows per gas) shows lasso balanced accuracy below the
#      harm cutoff.
#
# Output: outputs/tables/06_final_test_metrics.csv
#         outputs/tables/06_monitoring.csv
#         outputs/tables/06_concentration_by_batch.csv
#         outputs/figures/06_performance_all_batches.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
train_df <- gas_data[gas_data$batch %in% TRAIN_BATCHES, ]
gas_levels <- levels(train_df$gas)

scaler  <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
y_train <- train_df$gas

reference_weights <- prop.table(table(y_train))
reference_weights <- setNames(object = as.numeric(reference_weights),
                              nm = names(reference_weights))


# ---- 1. Harm cutoff from the VALIDATION results (03b) ------------------------

validation <- readr::read_csv(file = file.path(path_tables, "03b_primary_split_metrics.csv"),
                              show_col_types = FALSE)
lasso_validation <- validation[validation$model == "lasso", ]
validation_level <- mean(lasso_validation$balanced_accuracy)
harm_cutoff <- validation_level - 0.05
cat("Lasso validation balanced accuracy (mean of batches 7-8):",
    round(validation_level, 3), "\nHarm cutoff:", round(harm_cutoff, 3), "\n")


# ---- 2. Fit the four models on batches 1-6 (same settings as 03b) ------------

lasso_cv <- glmnet::cv.glmnet(x = x_train, y = y_train, family = "multinomial",
                              alpha = 1, standardize = FALSE,
                              type.measure = "class", nfolds = 5,
                              nlambda = 40, lambda.min.ratio = 0.001)

fold_id <- sample(x = rep(x = 1:5, length.out = nrow(x_train)))
k_grid <- c(1, 3, 5, 7, 9, 15)
knn_cv_error <- numeric(length = length(k_grid))
for (j in seq_along(k_grid)) {
  fold_errors <- numeric(length = 5)
  for (fold in 1:5) {
    held_out <- fold_id == fold
    fold_pred <- class::knn(train = x_train[!held_out, ], test = x_train[held_out, ],
                            cl = y_train[!held_out], k = k_grid[j])
    fold_errors[fold] <- mean(fold_pred != y_train[held_out])
  }
  knn_cv_error[j] <- mean(fold_errors)
}
best_k <- k_grid[which.min(knn_cv_error)]

tree_data <- data.frame(gas = y_train, x_train)
full_tree <- rpart::rpart(formula = gas ~ ., data = tree_data, method = "class",
                          control = rpart::rpart.control(cp = 0.0005, xval = 10))
best_cp <- full_tree$cptable[which.min(full_tree$cptable[, "xerror"]), "CP"]
pruned_tree <- rpart::prune(tree = full_tree, cp = best_cp)

forest <- randomForest::randomForest(x = x_train, y = y_train, ntree = 500)

predict_model <- function(model_name, x_new) {
  if (model_name == "lasso") {
    predicted <- as.vector(predict(object = lasso_cv, newx = x_new,
                                   s = "lambda.min", type = "class"))
  }
  if (model_name == "knn") {
    predicted <- as.character(class::knn(train = x_train, test = x_new,
                                         cl = y_train, k = best_k))
  }
  if (model_name == "tree") {
    predicted <- as.character(predict(object = pruned_tree,
                                      newdata = data.frame(x_new), type = "class"))
  }
  if (model_name == "forest") {
    predicted <- as.character(predict(object = forest, newdata = x_new))
  }
  return(factor(x = predicted, levels = gas_levels))
}


# ---- 3. Score the test batches -----------------------------------------------

model_names <- c("lasso", "knn", "tree", "forest")
result_rows <- list()
per_class_rows <- list()

for (b in TEST_BATCHES) {
  test_df <- gas_data[gas_data$batch == b, ]
  x_test <- apply_scaler(x = test_df[, FEATURE_NAMES], scaler = scaler)
  for (model_name in model_names) {
    predicted <- predict_model(model_name = model_name, x_new = x_test)
    metrics <- compute_metrics(truth = test_df$gas, predicted = predicted)
    ci <- bootstrap_ci(truth = test_df$gas, predicted = predicted,
                       metric_name = "balanced_accuracy", n_boot = 200)
    result_rows[[length(result_rows) + 1]] <- data.frame(
      model = model_name, batch = b, n = metrics$n,
      accuracy = metrics$accuracy,
      balanced_accuracy = metrics$balanced_accuracy,
      bal_acc_lower = ci["lower"], bal_acc_upper = ci["upper"],
      macro_f1 = metrics$macro_f1,
      standardized_accuracy = class_standardized_accuracy(
        per_class_table = metrics$per_class, reference_weights = reference_weights)
    )
    per_class <- metrics$per_class
    per_class$model <- model_name
    per_class$batch <- b
    per_class_rows[[length(per_class_rows) + 1]] <- per_class
  }
  cat("Test batch", b, "scored\n")
}

final_results <- do.call(what = rbind, args = result_rows)
rownames(final_results) <- NULL
print(final_results)
readr::write_csv(x = final_results, file = file.path(path_tables, "06_final_test_metrics.csv"))
readr::write_csv(x = do.call(what = rbind, args = per_class_rows),
                 file = file.path(path_tables, "06_final_test_per_class.csv"))


# ---- 4. Monitoring on validation AND test batches ----------------------------

median_ks_d <- function(reference_x, new_x) {
  d_values <- numeric(length = ncol(reference_x))
  for (j in seq_len(ncol(reference_x))) {
    d_values[j] <- ks.test(x = reference_x[, j], y = new_x[, j],
                           exact = FALSE)$statistic
  }
  return(median(d_values))
}

train_x_raw <- as.matrix(train_df[, FEATURE_NAMES])
monitor_rows <- list()

for (b in c(VALIDATE_BATCHES, TEST_BATCHES)) {
  batch_df <- gas_data[gas_data$batch == b, ]
  n_b <- nrow(batch_df)

  # 4a. Size-matched no-drift distribution: n_b random training rows vs the rest
  null_d <- numeric(length = 100)
  for (s in 1:100) {
    pseudo_new <- sample(x = nrow(train_x_raw), size = n_b)
    null_d[s] <- median_ks_d(reference_x = train_x_raw[-pseudo_new, ],
                             new_x = train_x_raw[pseudo_new, ])
  }
  threshold <- quantile(x = null_d, probs = 0.95)

  # 4b. The alarm itself: batch vs all training rows
  observed_d <- median_ks_d(reference_x = train_x_raw,
                            new_x = as.matrix(batch_df[, FEATURE_NAMES]))

  # 4c. Labeled spot-check: up to 20 rows of each gas present
  spot_rows <- c()
  for (g in unique(as.character(batch_df$gas))) {
    rows_g <- which(as.character(batch_df$gas) == g)
    spot_rows <- c(spot_rows, rows_g[sample(x = length(rows_g),
                                            size = min(20, length(rows_g)))])
  }
  spot_df <- batch_df[spot_rows, ]
  spot_pred <- predict_model(model_name = "lasso",
                             x_new = apply_scaler(x = spot_df[, FEATURE_NAMES], scaler = scaler))
  spot_accuracy <- compute_metrics(truth = spot_df$gas, predicted = spot_pred)$balanced_accuracy

  # 4d. Truth: full-batch lasso balanced accuracy
  full_pred <- predict_model(model_name = "lasso",
                             x_new = apply_scaler(x = batch_df[, FEATURE_NAMES], scaler = scaler))
  full_accuracy <- compute_metrics(truth = batch_df$gas, predicted = full_pred)$balanced_accuracy

  monitor_rows[[length(monitor_rows) + 1]] <- data.frame(
    batch = b, role = ifelse(test = b %in% TEST_BATCHES, yes = "test", no = "validation"),
    n = n_b, median_ks_d = observed_d, threshold = unname(threshold),
    drift_alarm = observed_d > threshold,
    spot_check_bal_acc = spot_accuracy, spot_rows = length(spot_rows),
    confirmed = spot_accuracy < harm_cutoff,
    two_step_alert = (observed_d > threshold) & (spot_accuracy < harm_cutoff),
    lasso_bal_acc = full_accuracy, harmful = full_accuracy < harm_cutoff
  )
  cat("Monitoring done for batch", b, "\n")
}

monitoring <- do.call(what = rbind, args = monitor_rows)
print(monitoring)
readr::write_csv(x = monitoring, file = file.path(path_tables, "06_monitoring.csv"))


# ---- 5. Concentration by batch (for the confounding discussion) --------------

concentration <- dplyr::summarise(
  .data = dplyr::group_by(.data = gas_data, batch, gas),
  median_ppmv = median(concentration),
  .groups = "drop"
)
concentration_wide <- tidyr::pivot_wider(data = concentration, names_from = gas,
                                         values_from = median_ppmv)
print(concentration_wide)
readr::write_csv(x = concentration_wide,
                 file = file.path(path_tables, "06_concentration_by_batch.csv"))


# ---- 6. Figure: lasso across every batch it was scored on --------------------

lasso_all <- rbind(
  data.frame(batch = lasso_validation$batch, balanced_accuracy = lasso_validation$balanced_accuracy,
             lower = lasso_validation$bal_acc_lower, upper = lasso_validation$bal_acc_upper,
             role = "validation"),
  data.frame(batch = final_results$batch[final_results$model == "lasso"],
             balanced_accuracy = final_results$balanced_accuracy[final_results$model == "lasso"],
             lower = final_results$bal_acc_lower[final_results$model == "lasso"],
             upper = final_results$bal_acc_upper[final_results$model == "lasso"],
             role = "test")
)
lasso_all <- dplyr::left_join(x = lasso_all, y = BATCH_INFO[, c("batch", "month_mid")],
                              by = "batch")

figure_final <- ggplot2::ggplot(data = lasso_all,
                                mapping = ggplot2::aes(x = month_mid, y = balanced_accuracy,
                                                       colour = role)) +
  ggplot2::geom_hline(yintercept = harm_cutoff, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_errorbar(mapping = ggplot2::aes(ymin = lower, ymax = upper), width = 0.6) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_text(mapping = ggplot2::aes(label = paste("batch", batch)),
                     nudge_y = 0.06, size = 3.2, show.legend = FALSE) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "Lasso trained on batches 1-6: validation (7-8) and final test (9-10)",
                subtitle = "Dashed line = harm cutoff (validation level minus 0.05); CIs are row bootstrap (too narrow)",
                x = "Month", y = "Balanced accuracy", colour = NULL) +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "06_performance_all_batches.png"),
                plot = figure_final, width = 8, height = 5, dpi = 150)

cat("Final test complete.\n")
