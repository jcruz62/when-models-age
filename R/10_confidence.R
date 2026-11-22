# =============================================================================
# 10_confidence.R  (exploratory extension, run after the locked test)
#
# Two questions about the lasso's predicted probabilities:
#
#   (a) Label-free warning sign: does the model's average confidence (its top
#       predicted probability) fall when its accuracy falls? Confidence needs
#       no labels, so if it tracks accuracy it is a cheap early clue.
#
#   (b) "I'm not sure" option (abstention): if the model flags its least
#       confident predictions for review instead of reporting them, are the
#       predictions it keeps more accurate?
#
# The confidence cutoff is set on the validation batches 7-8 (the design
# allows monitoring thresholds to be calibrated there): the cutoff that flags
# 10% of validation rows. It is then applied unchanged to batches 9-10.
#
# Output: outputs/tables/10_confidence_by_batch.csv
#         outputs/figures/10_confidence.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
gas_levels <- levels(gas_data$gas)
later_batches <- c(7, 8, 9, 10)
FLAG_SHARE_VALIDATION <- 0.10   # flag 10% of validation rows


# ---- 1. The locked base model: lasso on batches 1-6 --------------------------

train_df <- gas_data[gas_data$batch %in% TRAIN_BATCHES, ]
scaler <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
base_cv <- glmnet::cv.glmnet(x = x_train, y = train_df$gas, family = "multinomial",
                             alpha = 1, standardize = FALSE,
                             type.measure = "class", nfolds = 5,
                             nlambda = 40, lambda.min.ratio = 0.001)

# Predicted probabilities for one batch. predict(type = "response") returns a
# 3-D array (rows x gases x lambda); [, , 1] keeps the single lambda asked for.
# The top probability of a row is the model's confidence in its chosen gas.
score_batch <- function(batch_df) {
  x_new <- apply_scaler(x = batch_df[, FEATURE_NAMES], scaler = scaler)
  probabilities <- predict(object = base_cv, newx = x_new,
                           s = "lambda.min", type = "response")[, , 1]
  top_probability <- apply(X = probabilities, MARGIN = 1, FUN = max)
  predicted_index <- apply(X = probabilities, MARGIN = 1, FUN = which.max)
  predicted <- factor(x = colnames(probabilities)[predicted_index], levels = gas_levels)
  return(data.frame(batch = batch_df$batch, truth = batch_df$gas,
                    predicted = predicted, confidence = top_probability))
}

scored <- list()
for (b in later_batches) {
  scored[[as.character(b)]] <- score_batch(batch_df = gas_data[gas_data$batch == b, ])
}


# ---- 2. Confidence cutoff from validation batches 7-8 ------------------------

validation_confidence <- c(scored[["7"]]$confidence, scored[["8"]]$confidence)
confidence_cutoff <- quantile(x = validation_confidence, probs = FLAG_SHARE_VALIDATION)
cat("Confidence cutoff (flags 10% of validation rows):", round(confidence_cutoff, 3), "\n")


# ---- 3. Per batch: confidence, accuracy, and what abstaining does ------------

result_rows <- list()
for (b in later_batches) {
  s <- scored[[as.character(b)]]
  flagged <- s$confidence < confidence_cutoff
  kept <- s[!flagged, ]

  # Balanced accuracy needs the kept rows' gases; levels are kept so absent
  # gases are handled the same way as in every other script.
  all_rows <- compute_metrics(truth = s$truth, predicted = s$predicted)
  kept_rows <- compute_metrics(truth = kept$truth, predicted = kept$predicted)

  result_rows[[length(result_rows) + 1]] <- data.frame(
    batch = b,
    role = ifelse(test = b %in% c(7, 8), yes = "validation (cutoff set here)", no = "test"),
    mean_confidence = mean(s$confidence),
    balanced_accuracy_all = all_rows$balanced_accuracy,
    share_flagged = mean(flagged),
    accuracy_of_flagged = mean(s$truth[flagged] == s$predicted[flagged]),
    accuracy_of_kept = mean(kept$truth == kept$predicted),
    balanced_accuracy_kept = kept_rows$balanced_accuracy,
    wrong_and_confident = mean(s$truth != s$predicted & !flagged)
  )
}

by_batch <- do.call(what = dplyr::bind_rows, args = result_rows)
by_batch <- dplyr::left_join(x = by_batch, y = BATCH_INFO[, c("batch", "month_mid")], by = "batch")
print(by_batch, digits = 3)
readr::write_csv(x = by_batch, file = file.path(path_tables, "10_confidence_by_batch.csv"))

# Toluene in batch 9 (recall 0 in 06): was the model at least unsure?
toluene_9 <- scored[["9"]][scored[["9"]]$truth == "Toluene", ]
cat("Batch 9 toluene: mean confidence", round(mean(toluene_9$confidence), 3),
    "; flagged", round(mean(toluene_9$confidence < confidence_cutoff), 3), "\n")


# ---- 4. Figure: confidence vs accuracy by batch ------------------------------

plot_df <- tidyr::pivot_longer(
  data = by_batch[, c("month_mid", "mean_confidence", "balanced_accuracy_all", "balanced_accuracy_kept")],
  cols = c("mean_confidence", "balanced_accuracy_all", "balanced_accuracy_kept"),
  names_to = "measure", values_to = "value"
)
plot_df$measure <- factor(x = plot_df$measure,
                          levels = c("mean_confidence", "balanced_accuracy_all", "balanced_accuracy_kept"),
                          labels = c("Mean confidence (no labels needed)",
                                     "Balanced accuracy, all rows",
                                     "Balanced accuracy, unsure rows set aside"))

figure_confidence <- ggplot2::ggplot(
  data = plot_df,
  mapping = ggplot2::aes(x = month_mid, y = value, colour = measure)
) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "Does the model know when it is struggling?",
                subtitle = "Batch 1-6 lasso; cutoff flags 10% of validation rows (batches 7-8)",
                x = "Month", y = NULL, colour = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom", legend.direction = "vertical")
ggplot2::ggsave(filename = file.path(path_figures, "10_confidence.png"),
                plot = figure_confidence, width = 8, height = 5, dpi = 150)
