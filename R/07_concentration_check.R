# =============================================================================
# 07_concentration_check.R  (EXPLORATORY, RQ3 / H3: does concentration matter?)
#
# Run AFTER the final test, so it is labeled exploratory: it changes none of
# the locked choices in 06 and its results are reported as post hoc.
#
# Idea: compare lasso recall for LOW vs HIGHER concentration rows of the same
# gas WITHIN the same batch. Same batch = same sensor age, so a gap between
# low and high concentration rows points to concentration, not aging.
#
# Output: outputs/tables/07_recall_by_concentration.csv
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
train_df <- gas_data[gas_data$batch %in% TRAIN_BATCHES, ]

scaler  <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)

# Same lasso settings as 03b and 06
lasso_cv <- glmnet::cv.glmnet(x = x_train, y = train_df$gas, family = "multinomial",
                              alpha = 1, standardize = FALSE,
                              type.measure = "class", nfolds = 5,
                              nlambda = 40, lambda.min.ratio = 0.001)

# How low were training concentrations? (for context)
cat("Share of TRAINING rows at <= 25 ppmv, by gas:\n")
print(round(tapply(X = train_df$concentration <= 25, INDEX = train_df$gas, FUN = mean), 2))

later_df <- gas_data[gas_data$batch %in% 7:10, ]
x_later <- apply_scaler(x = later_df[, FEATURE_NAMES], scaler = scaler)
later_df$predicted <- as.vector(predict(object = lasso_cv, newx = x_later,
                                        s = "lambda.min", type = "class"))
later_df$correct <- later_df$predicted == as.character(later_df$gas)
later_df$concentration_band <- ifelse(test = later_df$concentration <= 25,
                                      yes = "low (<= 25 ppmv)", no = "higher (> 25 ppmv)")

recall_table <- dplyr::summarise(
  .data = dplyr::group_by(.data = later_df, batch, gas, concentration_band),
  n = dplyr::n(),
  recall = mean(correct),
  .groups = "drop"
)
recall_wide <- tidyr::pivot_wider(data = recall_table,
                                  names_from = concentration_band,
                                  values_from = c(n, recall))
print(as.data.frame(recall_wide), digits = 3)
readr::write_csv(x = recall_wide, file = file.path(path_tables, "07_recall_by_concentration.csv"))

# Pooled over batches 7-10: within-batch comparison only uses gas/batch cells
# that have BOTH bands, so the comparison is at the same sensor age.
both_bands <- recall_table |>
  dplyr::group_by(batch, gas) |>
  dplyr::filter(dplyr::n() == 2) |>
  dplyr::ungroup()
pooled <- dplyr::summarise(.data = dplyr::group_by(.data = both_bands, concentration_band),
                           cells = dplyr::n(), rows = sum(n),
                           mean_recall = mean(recall), .groups = "drop")
cat("\nWithin-batch comparison (gas/batch cells that have both bands):\n")
print(as.data.frame(pooled), digits = 3)
