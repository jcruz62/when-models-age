# =============================================================================
# 03b_primary_split.R  (Phases 2-3, RQ1 / H1 on the PRIMARY split)
#
# Train on batches 1-6, evaluate on the VALIDATION batches 7 and 8.
# Batches 9-10 are NOT touched here (they stay locked for 06_final_test.R).
#
# H1: balanced accuracy on later batches will be lower than the estimate
#     from inside the training data, and the gap grows with time.
#
# Two "inside the training data" estimates are reported:
#   1. Random 5-fold CV on batches 1-6 (the usual way, mixes batches)
#   2. Leave-one-batch-out CV (LOBO): hold out one whole training batch at a
#      time. This is closer to "new conditions", so it should sit between
#      random CV and the validation batches.
#
# Models: lasso multinomial logistic (glmnet), KNN (class), decision tree
#         (rpart), random forest (randomForest).
#
# Output: outputs/tables/03b_primary_split_metrics.csv
#         outputs/tables/03b_training_cv_estimates.csv
#         outputs/figures/03b_primary_split.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))

# Safety check: refuse to run if anything below would read the test batches.
stopifnot(length(intersect(x = c(TRAIN_BATCHES, VALIDATE_BATCHES),
                           y = TEST_BATCHES)) == 0)

train_df <- gas_data[gas_data$batch %in% TRAIN_BATCHES, ]
gas_levels <- levels(train_df$gas)
cat("Training rows (batches 1-6):", nrow(train_df), "\n")


# ---- 1. One function per model ----------------------------------------------
# Each takes scaled training data and returns a function that predicts
# new scaled rows. That way CV and validation use exactly the same code.

fit_and_predict <- function(model_name, x_train, y_train, x_new) {

  if (model_name == "lasso") {
    # alpha = 1 -> lasso; lambda picked by 5-fold CV misclassification.
    # nlambda = 40 and lambda.min.ratio = 0.001 stop the path before lambda
    # gets so tiny that glmnet can't converge (batches 1-6 are nearly
    # separable, see the convergence warnings in 03_temporal_baseline.R).
    cv_fit <- glmnet::cv.glmnet(x = x_train, y = y_train,
                                family = "multinomial", alpha = 1,
                                standardize = FALSE, type.measure = "class",
                                nfolds = 5, nlambda = 40,
                                lambda.min.ratio = 0.001)
    predicted <- predict(object = cv_fit, newx = x_new,
                         s = "lambda.min", type = "class")
    predicted <- as.vector(predicted)
  }

  if (model_name == "knn") {
    # k picked by 5-fold CV inside the training rows
    fold_id <- sample(x = rep(x = 1:5, length.out = nrow(x_train)))
    k_grid <- c(1, 3, 5, 7, 9, 15)
    cv_error <- numeric(length = length(k_grid))
    for (j in seq_along(k_grid)) {
      fold_errors <- numeric(length = 5)
      for (fold in 1:5) {
        held_out <- fold_id == fold
        fold_pred <- class::knn(train = x_train[!held_out, , drop = FALSE],
                                test = x_train[held_out, , drop = FALSE],
                                cl = y_train[!held_out], k = k_grid[j])
        fold_errors[fold] <- mean(fold_pred != y_train[held_out])
      }
      cv_error[j] <- mean(fold_errors)
    }
    best_k <- k_grid[which.min(cv_error)]
    predicted <- class::knn(train = x_train, test = x_new,
                            cl = y_train, k = best_k)
    predicted <- as.character(predicted)
  }

  if (model_name == "tree") {
    # Grow a full-ish tree, then prune at the cp with the lowest CV error.
    # rpart runs 10-fold CV internally (xval = 10) and stores it in cptable.
    tree_data <- data.frame(gas = y_train, x_train)
    full_tree <- rpart::rpart(formula = gas ~ ., data = tree_data,
                              method = "class",
                              control = rpart::rpart.control(cp = 0.0005,
                                                             xval = 10))
    cp_table <- full_tree$cptable
    best_cp <- cp_table[which.min(cp_table[, "xerror"]), "CP"]
    pruned_tree <- rpart::prune(tree = full_tree, cp = best_cp)
    predicted <- predict(object = pruned_tree,
                         newdata = data.frame(x_new), type = "class")
    predicted <- as.character(predicted)
  }

  if (model_name == "forest") {
    # 500 trees, default mtry = floor(sqrt(128)) = 11 features per split
    forest <- randomForest::randomForest(x = x_train, y = y_train,
                                         ntree = 500)
    predicted <- predict(object = forest, newdata = x_new)
    predicted <- as.character(predicted)
  }

  predicted <- factor(x = predicted, levels = gas_levels)
  return(predicted)
}

model_names <- c("lasso", "knn", "tree", "forest")


# ---- 2. Training-data estimates (what you'd report without time) -----------

cv_rows <- list()

# 2a. Random 5-fold CV on batches 1-6 (rows from every batch in every fold)
outer_fold <- sample(x = rep(x = 1:5, length.out = nrow(train_df)))
for (model_name in model_names) {
  fold_bal_acc <- numeric(length = 5)
  for (fold in 1:5) {
    in_fold <- outer_fold == fold
    scaler <- fit_scaler(training_x = train_df[!in_fold, FEATURE_NAMES])
    x_fit <- apply_scaler(x = train_df[!in_fold, FEATURE_NAMES], scaler = scaler)
    x_out <- apply_scaler(x = train_df[in_fold, FEATURE_NAMES], scaler = scaler)
    predicted <- fit_and_predict(model_name = model_name, x_train = x_fit,
                                 y_train = train_df$gas[!in_fold], x_new = x_out)
    fold_bal_acc[fold] <- compute_metrics(truth = train_df$gas[in_fold],
                                          predicted = predicted)$balanced_accuracy
  }
  cv_rows[[length(cv_rows) + 1]] <- data.frame(model = model_name,
                                               estimate = "random 5-fold CV",
                                               balanced_accuracy = mean(fold_bal_acc))
  cat("Random CV done:", model_name, "\n")
}

# 2b. Leave-one-batch-out CV: each training batch held out once
for (model_name in model_names) {
  batch_bal_acc <- numeric(length = length(TRAIN_BATCHES))
  for (i in seq_along(TRAIN_BATCHES)) {
    held_batch <- TRAIN_BATCHES[i]
    in_batch <- train_df$batch == held_batch
    scaler <- fit_scaler(training_x = train_df[!in_batch, FEATURE_NAMES])
    x_fit <- apply_scaler(x = train_df[!in_batch, FEATURE_NAMES], scaler = scaler)
    x_out <- apply_scaler(x = train_df[in_batch, FEATURE_NAMES], scaler = scaler)
    predicted <- fit_and_predict(model_name = model_name, x_train = x_fit,
                                 y_train = train_df$gas[!in_batch], x_new = x_out)
    batch_bal_acc[i] <- compute_metrics(truth = train_df$gas[in_batch],
                                        predicted = predicted)$balanced_accuracy
  }
  cv_rows[[length(cv_rows) + 1]] <- data.frame(model = model_name,
                                               estimate = "leave-one-batch-out CV",
                                               balanced_accuracy = mean(batch_bal_acc))
  cat("LOBO CV done:", model_name, "\n")
}

cv_estimates <- do.call(what = rbind, args = cv_rows)
print(cv_estimates)
readr::write_csv(x = cv_estimates,
                 file = file.path(path_tables, "03b_training_cv_estimates.csv"))


# ---- 3. Fit on all of 1-6, evaluate on validation batches 7 and 8 ------------

scaler <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
y_train <- train_df$gas

reference_weights <- prop.table(table(y_train))
reference_weights <- setNames(object = as.numeric(reference_weights),
                              nm = names(reference_weights))

result_rows <- list()
for (b in VALIDATE_BATCHES) {
  valid_df <- gas_data[gas_data$batch == b, ]
  x_valid <- apply_scaler(x = valid_df[, FEATURE_NAMES], scaler = scaler)

  for (model_name in model_names) {
    predicted <- fit_and_predict(model_name = model_name, x_train = x_train,
                                 y_train = y_train, x_new = x_valid)
    metrics <- compute_metrics(truth = valid_df$gas, predicted = predicted)
    ci <- bootstrap_ci(truth = valid_df$gas, predicted = predicted,
                       metric_name = "balanced_accuracy", n_boot = 200)
    result_rows[[length(result_rows) + 1]] <- data.frame(
      model = model_name, batch = b, n = metrics$n,
      n_classes_present = metrics$n_classes_present,
      accuracy = metrics$accuracy,
      balanced_accuracy = metrics$balanced_accuracy,
      bal_acc_lower = ci["lower"], bal_acc_upper = ci["upper"],
      macro_f1 = metrics$macro_f1,
      standardized_accuracy = class_standardized_accuracy(
        per_class_table = metrics$per_class,
        reference_weights = reference_weights)
    )
    cat("Validation batch", b, "done:", model_name, "\n")
  }
}

primary_results <- do.call(what = rbind, args = result_rows)
primary_results <- dplyr::left_join(x = primary_results,
                                    y = BATCH_INFO[, c("batch", "month_mid")],
                                    by = "batch")
rownames(primary_results) <- NULL
print(primary_results)
readr::write_csv(x = primary_results,
                 file = file.path(path_tables, "03b_primary_split_metrics.csv"))


# ---- 4. Figure: training estimates vs validation batches --------------------

plot_rows <- rbind(
  data.frame(model = cv_estimates$model, setting = cv_estimates$estimate,
             balanced_accuracy = cv_estimates$balanced_accuracy),
  data.frame(model = primary_results$model,
             setting = paste0("batch ", primary_results$batch,
                              " (month ", primary_results$month_mid, ")"),
             balanced_accuracy = primary_results$balanced_accuracy)
)
plot_rows$setting <- factor(x = plot_rows$setting,
                            levels = c("random 5-fold CV",
                                       "leave-one-batch-out CV",
                                       "batch 7 (month 21)",
                                       "batch 8 (month 22.5)"))

figure_primary <- ggplot2::ggplot(
  data = plot_rows,
  mapping = ggplot2::aes(x = setting, y = balanced_accuracy,
                         colour = model, group = model)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = "Trained on batches 1-6: what CV promises vs what later batches give",
    x = NULL, y = "Balanced accuracy", colour = "Model"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(filename = file.path(path_figures, "03b_primary_split.png"),
                plot = figure_primary, width = 8, height = 5, dpi = 150)
