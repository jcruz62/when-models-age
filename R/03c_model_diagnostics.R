# =============================================================================
# 03c_model_diagnostics.R  (the "course-style" plot for each method)
#
# All models are fit on the TRAINING batches 1-6 with the training-only
# scaler. Confusion matrices use VALIDATION batch 8. Batches 9-10 are not read.
#
#   Fig A  KNN: CV error vs k (random 5-fold vs leave-one-batch-out)   ch 2, 4, 5
#   Fig B  Lasso: CV misclassification vs log(lambda)                  ch 6
#   Fig C  Lasso: how many features each gas keeps at lambda.min       ch 6
#   Fig D  Decision tree: the pruned tree                              ch 8
#   Fig E  Random forest: importance summed by sensor                  ch 8
#   Fig F  Confusion matrices on batch 8 (lasso vs forest)             ch 4
#
# Output: outputs/figures/03c_*.png, outputs/tables/03c_*.csv
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
stopifnot(length(intersect(x = c(TRAIN_BATCHES, VALIDATE_BATCHES),
                           y = TEST_BATCHES)) == 0)

train_df <- gas_data[gas_data$batch %in% TRAIN_BATCHES, ]
valid_df <- gas_data[gas_data$batch == 8, ]
gas_levels <- levels(train_df$gas)

scaler  <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
y_train <- train_df$gas
x_valid <- apply_scaler(x = valid_df[, FEATURE_NAMES], scaler = scaler)
y_valid <- valid_df$gas

# Sensor number for each feature: f001-f008 = sensor 1, f009-f016 = sensor 2 ...
feature_sensor <- ceiling(x = seq_along(FEATURE_NAMES) / 8)
names(feature_sensor) <- FEATURE_NAMES


# ---- Fig A. KNN: CV error vs k ----------------------------------------------
# Random 5-fold CV mixes batches; leave-one-batch-out (LOBO) holds out one
# whole batch. If the two curves pick different k, "which k is best" depends
# on whether you expect the future to look like the past.

k_grid <- c(1, 3, 5, 7, 9, 15, 25, 41)
random_fold <- sample(x = rep(x = 1:5, length.out = nrow(x_train)))
knn_rows <- list()

for (k in k_grid) {
  # random 5-fold
  random_errors <- numeric(length = 5)
  for (fold in 1:5) {
    held_out <- random_fold == fold
    predicted <- class::knn(train = x_train[!held_out, ], test = x_train[held_out, ],
                            cl = y_train[!held_out], k = k)
    random_errors[fold] <- mean(predicted != y_train[held_out])
  }
  # leave-one-batch-out (scaler refit without the held-out batch)
  lobo_errors <- numeric(length = length(TRAIN_BATCHES))
  for (i in seq_along(TRAIN_BATCHES)) {
    held_out <- train_df$batch == TRAIN_BATCHES[i]
    fold_scaler <- fit_scaler(training_x = train_df[!held_out, FEATURE_NAMES])
    x_fit <- apply_scaler(x = train_df[!held_out, FEATURE_NAMES], scaler = fold_scaler)
    x_out <- apply_scaler(x = train_df[held_out, FEATURE_NAMES], scaler = fold_scaler)
    predicted <- class::knn(train = x_fit, test = x_out,
                            cl = y_train[!held_out], k = k)
    lobo_errors[i] <- mean(predicted != y_train[held_out])
  }
  knn_rows[[length(knn_rows) + 1]] <- data.frame(
    k = k,
    cv_type = c("random 5-fold", "leave-one-batch-out"),
    error = c(mean(random_errors), mean(lobo_errors))
  )
  cat("KNN k =", k, "done\n")
}

knn_cv <- do.call(what = rbind, args = knn_rows)
readr::write_csv(x = knn_cv, file = file.path(path_tables, "03c_knn_cv_error.csv"))

figure_knn <- ggplot2::ggplot(data = knn_cv,
                              mapping = ggplot2::aes(x = k, y = error, colour = cv_type)) +
  ggplot2::geom_line() +
  ggplot2::geom_point(size = 2) +
  ggplot2::scale_x_continuous(breaks = k_grid) +
  ggplot2::labs(title = "KNN: cross-validated error vs k (trained on batches 1-6)",
                subtitle = "Random CV looks almost perfect; holding out a whole batch shows the real error",
                x = "k (number of neighbours)", y = "Misclassification error",
                colour = "CV type") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "03c_knn_cv_error.png"),
                plot = figure_knn, width = 8, height = 5, dpi = 150)


# ---- Fig B and C. Lasso -------------------------------------------------------

lasso_cv <- glmnet::cv.glmnet(x = x_train, y = y_train, family = "multinomial",
                              alpha = 1, standardize = FALSE,
                              type.measure = "class", nfolds = 5,
                              nlambda = 40, lambda.min.ratio = 0.001)
cat("Lasso lambda.min:", signif(lasso_cv$lambda.min, 3),
    " lambda.1se:", signif(lasso_cv$lambda.1se, 3), "\n")

# Fig B: the standard cv.glmnet plot (error vs log lambda, with the two
# dotted lines at lambda.min and lambda.1se). Base graphics, so png() first.
png(filename = file.path(path_figures, "03c_lasso_cv_curve.png"),
    width = 1200, height = 750, res = 150)
plot(x = lasso_cv)
title(main = "Lasso (multinomial): CV misclassification vs log(lambda)", line = 2.5)
dev.off()

# Fig C: number of non-zero coefficients per gas at lambda.min.
# coef() returns one sparse column per gas; row 1 is the intercept.
lasso_coefs <- coef(object = lasso_cv, s = "lambda.min")
selected_rows <- list()
for (gas_name in names(lasso_coefs)) {
  gas_coef <- as.matrix(lasso_coefs[[gas_name]])[-1, 1]   # drop intercept
  kept <- names(gas_coef)[gas_coef != 0]
  selected_rows[[length(selected_rows) + 1]] <- data.frame(
    gas = gas_name,
    n_features_kept = length(kept),
    n_sensors_used = length(unique(feature_sensor[kept]))
  )
}
lasso_selection <- do.call(what = rbind, args = selected_rows)
print(lasso_selection)
readr::write_csv(x = lasso_selection,
                 file = file.path(path_tables, "03c_lasso_features_kept.csv"))

figure_lasso_sel <- ggplot2::ggplot(
  data = lasso_selection,
  mapping = ggplot2::aes(x = gas, y = n_features_kept)
) +
  ggplot2::geom_col(fill = "#2f6f8f") +
  ggplot2::geom_text(mapping = ggplot2::aes(label = n_features_kept), vjust = -0.4) +
  ggplot2::labs(title = "Lasso keeps a subset of the 128 features for each gas (lambda.min)",
                x = NULL, y = "Non-zero coefficients") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "03c_lasso_features_kept.png"),
                plot = figure_lasso_sel, width = 8, height = 4.5, dpi = 150)


# ---- Fig D. Pruned decision tree --------------------------------------------

tree_data <- data.frame(gas = y_train, x_train)
full_tree <- rpart::rpart(formula = gas ~ ., data = tree_data, method = "class",
                          control = rpart::rpart.control(cp = 0.0005, xval = 10))
cp_table <- full_tree$cptable
best_cp <- cp_table[which.min(cp_table[, "xerror"]), "CP"]
pruned_tree <- rpart::prune(tree = full_tree, cp = best_cp)
n_leaves <- sum(pruned_tree$frame$var == "<leaf>")
cat("Pruned tree leaves:", n_leaves, "\n")

# The CV-chosen tree is large, so for the slide also draw a small version
# (top 4 levels) that people can read. Same tree, just cut shallower.
small_cp <- 0.01
small_tree <- rpart::prune(tree = full_tree, cp = small_cp)

png(filename = file.path(path_figures, "03c_tree_small.png"),
    width = 1800, height = 1000, res = 150)
plot(x = small_tree, uniform = TRUE, margin = 0.05)
text(x = small_tree, use.n = FALSE, cex = 0.7)
title(main = paste0("Decision tree on batches 1-6 (readable version, cp = ", small_cp,
                    "; the CV-chosen tree has ", n_leaves, " leaves)"))
dev.off()

# Tree CV curve: relative error vs tree size (the standard plotcp view)
png(filename = file.path(path_figures, "03c_tree_cp.png"),
    width = 1200, height = 750, res = 150)
rpart::plotcp(x = full_tree)
title(main = "Decision tree: 10-fold CV error vs complexity (cp)", line = 3)
dev.off()


# ---- Fig E. Random forest variable importance, by sensor ---------------------

forest <- randomForest::randomForest(x = x_train, y = y_train, ntree = 500,
                                     importance = TRUE)
importance_matrix <- randomForest::importance(x = forest, type = 1)  # mean decrease in accuracy
importance_df <- data.frame(feature = rownames(importance_matrix),
                            importance = importance_matrix[, 1])
importance_df$sensor <- feature_sensor[importance_df$feature]

sensor_importance <- dplyr::summarise(
  .data = dplyr::group_by(.data = importance_df, sensor),
  total_importance = sum(importance)
)
# Sensor types: 1-4 TGS2600, 5-8 TGS2602, 9-12 TGS2610, 13-16 TGS2620
# (four of each, in order, per the UCI description).
sensor_type <- c("TGS2600", "TGS2602", "TGS2610", "TGS2620")
sensor_importance$type <- sensor_type[ceiling(x = sensor_importance$sensor / 4)]
readr::write_csv(x = sensor_importance,
                 file = file.path(path_tables, "03c_forest_importance_by_sensor.csv"))

figure_importance <- ggplot2::ggplot(
  data = sensor_importance,
  mapping = ggplot2::aes(x = factor(sensor), y = total_importance, fill = type)
) +
  ggplot2::geom_col() +
  ggplot2::labs(title = "Random forest: which sensors matter (importance summed over each sensor's 8 features)",
                x = "Sensor", y = "Mean decrease in accuracy (summed)", fill = "Sensor type") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "03c_forest_importance.png"),
                plot = figure_importance, width = 9, height = 5, dpi = 150)


# ---- Fig F. Confusion matrices on validation batch 8 -------------------------

lasso_pred <- predict(object = lasso_cv, newx = x_valid, s = "lambda.min", type = "class")
lasso_pred <- factor(x = as.vector(lasso_pred), levels = gas_levels)
forest_pred <- predict(object = forest, newdata = x_valid)
forest_pred <- factor(x = as.character(forest_pred), levels = gas_levels)

confusion_rows <- list()
for (model_name in c("lasso", "forest")) {
  if (model_name == "lasso") { predicted <- lasso_pred } else { predicted <- forest_pred }
  confusion <- table(truth = y_valid, predicted = predicted)
  confusion_df <- as.data.frame(x = confusion)
  # row percentages: of the true gas-g samples, what % went to each prediction
  row_totals <- tapply(X = confusion_df$Freq, INDEX = confusion_df$truth, FUN = sum)
  confusion_df$row_percent <- 100 * confusion_df$Freq / row_totals[as.character(confusion_df$truth)]
  confusion_df$model <- model_name
  confusion_rows[[length(confusion_rows) + 1]] <- confusion_df
}
confusion_all <- do.call(what = rbind, args = confusion_rows)
readr::write_csv(x = confusion_all,
                 file = file.path(path_tables, "03c_confusion_batch8.csv"))

figure_confusion <- ggplot2::ggplot(
  data = confusion_all,
  mapping = ggplot2::aes(x = predicted, y = truth, fill = row_percent)
) +
  ggplot2::geom_tile(colour = "white") +
  ggplot2::geom_text(mapping = ggplot2::aes(label = Freq), size = 3) +
  ggplot2::scale_fill_gradient(low = "#f4f1ec", high = "#c2552d", limits = c(0, 100)) +
  ggplot2::facet_wrap(facets = ggplot2::vars(model)) +
  ggplot2::labs(title = "Confusion matrices on validation batch 8 (trained on batches 1-6)",
                subtitle = "Numbers = counts; colour = % of each true gas",
                x = "Predicted gas", y = "True gas", fill = "Row %") +
  ggplot2::theme_minimal() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
ggplot2::ggsave(filename = file.path(path_figures, "03c_confusion_batch8.png"),
                plot = figure_confusion, width = 10, height = 5, dpi = 150)

cat("All diagnostic figures saved.\n")
