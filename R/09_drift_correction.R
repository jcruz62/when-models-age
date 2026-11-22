# =============================================================================
# 09_drift_correction.R  (exploratory extension, run after the locked test)
#
# Question: instead of retraining on thousands of newly labeled rows (08),
# can we CORRECT the drift using only the small labeled spot-check
# (up to 20 rows per gas) that the two-step alert already collects?
#
# Idea (clinical analogy): a lab analyzer drifts, so the lab runs QC control
# samples with known values and recalibrates. Here the spot-check rows are
# the "QC controls": we know their true gas, so we can see how far, and in
# which direction, the sensors have moved since training.
#
# The base model is always the lasso trained on batches 1-6 (same settings as
# 03b / 06). For each later batch b (7-10) we compare:
#
#   none            - no correction (the locked model as it is)
#   naive_rescale   - standardize each batch with ITS OWN mean and SD
#                     (no labels needed; model refit on per-batch-standardized
#                     training data). Expected weakness: a batch mean also moves
#                     when the gas mix changes, not only when sensors drift.
#   class_shift     - for each gas in the spot-check, how far its spot-check
#                     mean sits from that gas's training mean; average those
#                     shifts and subtract the result from batch b. Comparing
#                     gas to the SAME gas avoids the mix problem above.
#   cc_pca_1, _2    - component correction (Artursson et al. 2000): PCA on the
#                     spot-check rows' deviations from their gas's training
#                     mean finds the main drift direction(s); that direction is
#                     removed from training AND batch b, and the model refit.
#   few_shot        - add the spot-check rows to the training data with extra
#                     weight (together 25% of total weight) and refit.
#
# Fair scoring: rows used in the spot-check are NOT scored. Every method is
# scored on the same remaining rows of batch b. The spot-check is drawn
# N_REPEATS times to show how much the result depends on which rows are drawn.
#
# Output: outputs/tables/09_drift_correction_by_rep.csv
#         outputs/tables/09_drift_correction_summary.csv
#         outputs/figures/09_drift_correction.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
gas_levels <- levels(gas_data$gas)
later_batches <- c(7, 8, 9, 10)
N_REPEATS <- 3                 # number of spot-check draws per batch
SPOT_PER_GAS <- 20             # same size as the spot-check in 06 and 08
SPOT_WEIGHT_SHARE <- 0.25      # few_shot: spot rows get 25% of total weight

validation <- readr::read_csv(file = file.path(path_tables, "03b_primary_split_metrics.csv"),
                              show_col_types = FALSE)
harm_cutoff <- mean(validation$balanced_accuracy[validation$model == "lasso"]) - 0.05
cat("Harm cutoff:", round(harm_cutoff, 3), "\n")


# ---- 1. The base model: lasso on batches 1-6 ---------------------------------

train_df <- gas_data[gas_data$batch %in% TRAIN_BATCHES, ]
scaler <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
y_train <- train_df$gas

base_cv <- glmnet::cv.glmnet(x = x_train, y = y_train, family = "multinomial",
                             alpha = 1, standardize = FALSE,
                             type.measure = "class", nfolds = 5,
                             nlambda = 40, lambda.min.ratio = 0.001)
best_lambda <- base_cv$lambda.min

# Refits reuse the SAME penalty (lambda.min from the base model) so that any
# change in accuracy comes from the correction, not from new tuning.
# glmnet() is given the path from the largest lambda down to lambda.min,
# because glmnet fits most reliably along a decreasing path.
lambda_path <- base_cv$lambda[base_cv$lambda >= best_lambda]

refit_lasso <- function(x, y, weights = NULL) {
  if (is.null(weights)) {
    weights <- rep(x = 1, times = nrow(x))
  }
  model <- glmnet::glmnet(x = x, y = y, family = "multinomial",
                          alpha = 1, standardize = FALSE,
                          lambda = lambda_path, weights = weights)
  return(model)
}

predict_class <- function(model, x) {
  predicted <- as.vector(predict(object = model, newx = x,
                                 s = best_lambda, type = "class"))
  return(factor(x = predicted, levels = gas_levels))
}

# Training mean of each gas, in the scaled space (rows = gases, cols = features)
gas_means_train <- matrix(data = NA_real_, nrow = length(gas_levels), ncol = length(FEATURE_NAMES),
                          dimnames = list(gas_levels, FEATURE_NAMES))
for (g in gas_levels) {
  gas_means_train[g, ] <- colMeans(x = x_train[y_train == g, , drop = FALSE])
}


# ---- 2. naive_rescale needs one refit (training standardized batch by batch)

standardize_by_own_stats <- function(raw_x) {
  own_scaler <- fit_scaler(training_x = raw_x)
  return(apply_scaler(x = raw_x, scaler = own_scaler))
}

x_train_per_batch <- matrix(data = NA_real_, nrow = nrow(train_df), ncol = length(FEATURE_NAMES))
for (b in TRAIN_BATCHES) {
  rows_b <- which(train_df$batch == b)
  x_train_per_batch[rows_b, ] <- standardize_by_own_stats(raw_x = train_df[rows_b, FEATURE_NAMES])
}
colnames(x_train_per_batch) <- FEATURE_NAMES
naive_model <- refit_lasso(x = x_train_per_batch, y = y_train)
cat("Fitted base and naive_rescale models\n")


# ---- 3. Helper: remove k drift directions from a matrix ---------------------
# If the columns of V are the drift directions (unit length), the part of x
# along them is (x V) V^T. Subtracting it leaves the part of x that is
# orthogonal to the drift, which is the "corrected" signal.

remove_directions <- function(x, directions) {
  along_drift <- x %*% directions %*% t(directions)
  return(x - along_drift)
}


# ---- 4. Run every method on every later batch, N_REPEATS spot-check draws ---

result_rows <- list()

for (b in later_batches) {
  batch_df <- gas_data[gas_data$batch == b, ]
  x_batch <- apply_scaler(x = batch_df[, FEATURE_NAMES], scaler = scaler)
  x_batch_own <- standardize_by_own_stats(raw_x = batch_df[, FEATURE_NAMES])

  for (rep in seq_len(N_REPEATS)) {
    # 4a. Draw the spot-check: up to 20 labeled rows of each gas present
    spot_rows <- c()
    for (g in unique(as.character(batch_df$gas))) {
      rows_g <- which(as.character(batch_df$gas) == g)
      chosen <- rows_g[sample(x = length(rows_g), size = min(SPOT_PER_GAS, length(rows_g)))]
      spot_rows <- c(spot_rows, chosen)
    }
    score_rows <- setdiff(x = seq_len(nrow(batch_df)), y = spot_rows)
    truth <- batch_df$gas[score_rows]
    x_spot <- x_batch[spot_rows, , drop = FALSE]
    y_spot <- batch_df$gas[spot_rows]

    # 4b. Each spot row's deviation from its own gas's training mean
    deviations <- x_spot - gas_means_train[as.character(y_spot), , drop = FALSE]

    balanced <- list()

    # none
    predicted <- predict_class(model = base_cv$glmnet.fit, x = x_batch[score_rows, ])
    balanced$none <- compute_metrics(truth = truth, predicted = predicted)$balanced_accuracy

    # naive_rescale (no labels used)
    predicted <- predict_class(model = naive_model, x = x_batch_own[score_rows, ])
    balanced$naive_rescale <- compute_metrics(truth = truth, predicted = predicted)$balanced_accuracy

    # class_shift: average the per-gas shifts, so each gas counts equally
    shift_by_gas <- matrix(data = NA_real_, nrow = 0, ncol = length(FEATURE_NAMES))
    for (g in unique(as.character(y_spot))) {
      shift_g <- colMeans(x = deviations[as.character(y_spot) == g, , drop = FALSE])
      shift_by_gas <- rbind(shift_by_gas, shift_g)
    }
    average_shift <- colMeans(x = shift_by_gas)
    x_shifted <- sweep(x = x_batch[score_rows, ], MARGIN = 2, STATS = average_shift, FUN = "-")
    predicted <- predict_class(model = base_cv$glmnet.fit, x = x_shifted)
    balanced$class_shift <- compute_metrics(truth = truth, predicted = predicted)$balanced_accuracy

    # cc_pca with 1 and 2 drift directions.
    # center = FALSE: the average shift itself is drift, so it should count
    # toward the first direction instead of being subtracted away.
    drift_pca <- prcomp(x = deviations, center = FALSE, scale. = FALSE)
    for (k in c(1, 2)) {
      directions <- drift_pca$rotation[, 1:k, drop = FALSE]
      cc_model <- refit_lasso(x = remove_directions(x = x_train, directions = directions), y = y_train)
      predicted <- predict_class(model = cc_model,
                                 x = remove_directions(x = x_batch[score_rows, ], directions = directions))
      balanced[[paste0("cc_pca_", k)]] <- compute_metrics(truth = truth, predicted = predicted)$balanced_accuracy
    }

    # few_shot: spot rows together carry SPOT_WEIGHT_SHARE of the total weight
    spot_weight <- (SPOT_WEIGHT_SHARE / (1 - SPOT_WEIGHT_SHARE)) * nrow(x_train) / nrow(x_spot)
    few_shot_model <- refit_lasso(x = rbind(x_train, x_spot),
                                  y = factor(x = c(as.character(y_train), as.character(y_spot)),
                                             levels = gas_levels),
                                  weights = c(rep(x = 1, times = nrow(x_train)),
                                              rep(x = spot_weight, times = nrow(x_spot))))
    predicted <- predict_class(model = few_shot_model, x = x_batch[score_rows, ])
    balanced$few_shot <- compute_metrics(truth = truth, predicted = predicted)$balanced_accuracy

    for (method in names(balanced)) {
      result_rows[[length(result_rows) + 1]] <- data.frame(
        batch = b, rep = rep, method = method,
        labeled_rows_used = ifelse(test = method %in% c("none", "naive_rescale"),
                                   yes = 0, no = length(spot_rows)),
        balanced_accuracy = balanced[[method]]
      )
    }
    cat("  batch", b, "rep", rep, "done\n")
  }
}

by_rep <- do.call(what = dplyr::bind_rows, args = result_rows)
by_rep <- dplyr::left_join(x = by_rep, y = BATCH_INFO[, c("batch", "month_mid")], by = "batch")
readr::write_csv(x = by_rep, file = file.path(path_tables, "09_drift_correction_by_rep.csv"))

summary_table <- dplyr::summarise(
  .data = dplyr::group_by(.data = by_rep, method, batch, month_mid),
  mean_balanced_accuracy = mean(balanced_accuracy),
  lowest = min(balanced_accuracy),
  highest = max(balanced_accuracy),
  labeled_rows_used = max(labeled_rows_used),
  above_cutoff = mean(balanced_accuracy) >= harm_cutoff,
  .groups = "drop"
)
print(as.data.frame(summary_table), digits = 3)
readr::write_csv(x = summary_table, file = file.path(path_tables, "09_drift_correction_summary.csv"))


# ---- 5. Figure ---------------------------------------------------------------

figure_correction <- ggplot2::ggplot(
  data = summary_table,
  mapping = ggplot2::aes(x = month_mid, y = mean_balanced_accuracy, colour = method)
) +
  ggplot2::geom_hline(yintercept = harm_cutoff, linetype = "dashed", colour = "grey40") +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::geom_errorbar(mapping = ggplot2::aes(ymin = lowest, ymax = highest), width = 0.6) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "Can the spot-check rows correct drift? Batch 1-6 lasso, corrected per batch",
                subtitle = "Mean of 3 spot-check draws (bars: lowest to highest); dashed line = harm cutoff",
                x = "Month", y = "Balanced accuracy (rows not in the spot-check)", colour = "Method") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "09_drift_correction.png"),
                plot = figure_correction, width = 8, height = 5, dpi = 150)
