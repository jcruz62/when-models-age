# =============================================================================
# 03_temporal_baseline.R  (Phases 2-3, RQ1: how does performance change
#                          across chronological batches?)
#
# Setup A: train on batch 1, test on each later batch (2-10).
#   - Nothing is tuned on batches 2-10, so this is a fair "model ages" curve.
# Comparator: an ordinary random 80/20 split (batches 1-8 pooled).
#   - This is the "usual" way people evaluate. If it looks much better than
#     Setup A, ordinary validation is overly optimistic under drift.
#
# Models (start with two; add tree / random forest later):
#   - Lasso multinomial logistic regression (glmnet, lambda chosen by CV)
#   - KNN (k chosen by CV inside the training data)
#
# Output: outputs/tables/03_setupA_metrics.csv
#         outputs/tables/03_random_split_metrics.csv
#         outputs/figures/03_performance_over_time.png   (Figure 3)
#         outputs/figures/03_raw_vs_standardized.png      (Figure 4 draft)
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))


# ---- 1. Model-fitting helpers -----------------------------------------------
# Each helper takes a scaled training matrix + labels and returns predictions
# for a scaled new matrix. Scaling happens OUTSIDE (training-only scaler).

fit_lasso <- function(x_train, y_train) {
  # alpha = 1 -> lasso penalty. family = "multinomial" -> 6-class logistic.
  # standardize = FALSE because we already standardized with the training
  # scaler. type.measure = "class" picks lambda by CV misclassification.
  # nfolds = 5 keeps it quick on small training sets.
  cv_fit <- glmnet::cv.glmnet(x = x_train,
                              y = y_train,
                              family = "multinomial",
                              alpha = 1,
                              standardize = FALSE,
                              type.measure = "class",
                              nfolds = 5)
  return(cv_fit)
}

predict_lasso <- function(model, x_new, gas_levels) {
  # s = "lambda.min" uses the lambda with the lowest CV error.
  predicted <- predict(object = model, newx = x_new,
                       s = "lambda.min", type = "class")
  predicted <- factor(x = as.vector(predicted), levels = gas_levels)
  return(predicted)
}

choose_k_by_cv <- function(x_train, y_train, k_grid = c(1, 3, 5, 7, 9, 15),
                           n_folds = 5) {
  # Manual K-fold CV: split rows into folds, hold each fold out once,
  # and record the error for every k.
  fold_id <- sample(x = rep(x = 1:n_folds, length.out = nrow(x_train)))
  cv_error <- numeric(length = length(k_grid))

  for (j in seq_along(k_grid)) {
    fold_errors <- numeric(length = n_folds)
    for (fold in 1:n_folds) {
      held_out <- fold_id == fold
      knn_pred <- class::knn(train = x_train[!held_out, , drop = FALSE],
                             test  = x_train[held_out, , drop = FALSE],
                             cl    = y_train[!held_out],
                             k     = k_grid[j])
      fold_errors[fold] <- mean(knn_pred != y_train[held_out])
    }
    cv_error[j] <- mean(fold_errors)
  }

  best_k <- k_grid[which.min(cv_error)]
  return(best_k)
}


# ---- 2. Setup A: train on batch 1 -------------------------------------------

train_df <- gas_data[gas_data$batch %in% SETUP_A_TRAIN_BATCHES, ]
cat("Setup A training rows:", nrow(train_df), "\n")

scaler  <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
y_train <- train_df$gas
gas_levels <- levels(y_train)

# Reference gas mix for class-standardized accuracy = training gas mix.
reference_weights <- prop.table(table(y_train))
reference_weights <- setNames(object = as.numeric(reference_weights),
                              nm = names(reference_weights))

lasso_model <- fit_lasso(x_train = x_train, y_train = y_train)
best_k      <- choose_k_by_cv(x_train = x_train, y_train = y_train)
cat("Chosen lambda (lasso):", signif(lasso_model$lambda.min, 3),
    " | chosen k (KNN):", best_k, "\n")

test_batches <- setdiff(x = 1:10, y = SETUP_A_TRAIN_BATCHES)
results_rows <- list()

for (b in test_batches) {
  test_df <- gas_data[gas_data$batch == b, ]
  x_test  <- apply_scaler(x = test_df[, FEATURE_NAMES], scaler = scaler)
  y_test  <- test_df$gas

  predictions <- list(
    lasso = predict_lasso(model = lasso_model, x_new = x_test,
                          gas_levels = gas_levels),
    knn   = class::knn(train = x_train, test = x_test, cl = y_train, k = best_k)
  )

  for (model_name in names(predictions)) {
    metrics <- compute_metrics(truth = y_test, predicted = predictions[[model_name]])
    ci <- bootstrap_ci(truth = y_test, predicted = predictions[[model_name]],
                       metric_name = "balanced_accuracy", n_boot = 200)

    results_rows[[length(results_rows) + 1]] <- data.frame(
      model = model_name,
      batch = b,
      n = metrics$n,
      n_classes_present = metrics$n_classes_present,
      accuracy = metrics$accuracy,
      balanced_accuracy = metrics$balanced_accuracy,
      bal_acc_lower = ci["lower"],
      bal_acc_upper = ci["upper"],
      macro_f1 = metrics$macro_f1,
      standardized_accuracy = class_standardized_accuracy(
        per_class_table = metrics$per_class,
        reference_weights = reference_weights)
    )
  }
}

setupA_results <- do.call(what = rbind, args = results_rows)
setupA_results <- dplyr::left_join(x = setupA_results,
                                   y = BATCH_INFO[, c("batch", "month_mid")],
                                   by = "batch")
rownames(setupA_results) <- NULL
print(setupA_results)
readr::write_csv(x = setupA_results,
                 file = file.path(path_tables, "03_setupA_metrics.csv"))


# ---- 3. Comparator: random 80/20 split --------------------------------------
# Pool batches 1-8 (test batches 9-10 stay locked), shuffle, split 80/20.
# Rows from the same time period land in both train and test, so this split
# cannot see drift. Expect it to look optimistic.

pooled_df  <- gas_data[gas_data$batch %in% c(TRAIN_BATCHES, VALIDATE_BATCHES), ]
train_flag <- runif(n = nrow(pooled_df)) < 0.8

random_scaler <- fit_scaler(training_x = pooled_df[train_flag, FEATURE_NAMES])
x_rand_train  <- apply_scaler(x = pooled_df[train_flag, FEATURE_NAMES],
                              scaler = random_scaler)
x_rand_test   <- apply_scaler(x = pooled_df[!train_flag, FEATURE_NAMES],
                              scaler = random_scaler)
y_rand_train  <- pooled_df$gas[train_flag]
y_rand_test   <- pooled_df$gas[!train_flag]

random_lasso <- fit_lasso(x_train = x_rand_train, y_train = y_rand_train)
random_k     <- choose_k_by_cv(x_train = x_rand_train, y_train = y_rand_train)

random_predictions <- list(
  lasso = predict_lasso(model = random_lasso, x_new = x_rand_test,
                        gas_levels = gas_levels),
  knn   = class::knn(train = x_rand_train, test = x_rand_test,
                     cl = y_rand_train, k = random_k)
)

random_results <- data.frame(
  model = names(random_predictions),
  balanced_accuracy = sapply(X = random_predictions, FUN = function(pred) {
    compute_metrics(truth = y_rand_test, predicted = pred)$balanced_accuracy
  })
)
print(random_results)
readr::write_csv(x = random_results,
                 file = file.path(path_tables, "03_random_split_metrics.csv"))


# ---- 4. Figure 3: balanced accuracy over time -------------------------------

figure_time <- ggplot2::ggplot(
  data = setupA_results,
  mapping = ggplot2::aes(x = month_mid, y = balanced_accuracy, colour = model)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::geom_errorbar(
    mapping = ggplot2::aes(ymin = bal_acc_lower, ymax = bal_acc_upper),
    width = 0.6
  ) +
  ggplot2::geom_hline(
    data = random_results,
    mapping = ggplot2::aes(yintercept = balanced_accuracy, colour = model),
    linetype = "dashed"
  ) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = "Trained on batch 1: balanced accuracy on later batches",
    subtitle = "Dashed lines = ordinary random 80/20 split (ignores time). Bars = bootstrap 95% CI.",
    x = "Month of data collection (batch midpoint)",
    y = "Balanced accuracy"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "03_performance_over_time.png"),
                plot = figure_time, width = 8, height = 5, dpi = 150)


# ---- 5. Figure 4 draft: raw vs class-standardized accuracy -------------------
# If the two lines separate, the gas mix (not the sensors) explains part of
# the change in raw accuracy. This is the core of RQ3.

raw_vs_std <- tidyr::pivot_longer(
  data = setupA_results[, c("model", "month_mid", "accuracy", "standardized_accuracy")],
  cols = c("accuracy", "standardized_accuracy"),
  names_to = "metric",
  values_to = "value"
)

figure_raw_std <- ggplot2::ggplot(
  data = raw_vs_std,
  mapping = ggplot2::aes(x = month_mid, y = value, linetype = metric)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::facet_wrap(facets = ggplot2::vars(model)) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = "Raw accuracy vs accuracy standardized to the batch-1 gas mix",
    x = "Month", y = "Accuracy", linetype = NULL
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "03_raw_vs_standardized.png"),
                plot = figure_raw_std, width = 9, height = 4.5, dpi = 150)
