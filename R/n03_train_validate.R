# =============================================================================
# n03_train_validate.R  (NHANES: everything allowed BEFORE the final test)
#
#   1. Cross-validation inside the training years 1999-2006:
#      random 5-fold vs leave-one-cycle-out (the "LOBO" analogue)
#   2. Validation cycles 2007-2008 and 2009-2010: AUC (DeLong 95% CI) and
#      observed/expected deaths, for the 4 models fitted on 1999-2006
#   3. Label-free drift checks on EVERY later cycle (no outcomes used):
#      raw median KS D, and the demographic-adjusted (residual) version,
#      each against a size-matched no-drift threshold from the training years
#   4. PCA of the blood tests, fitted on training years
#
# Test-cycle OUTCOMES (2011-2016) are not touched here.
#
# Output: outputs/tables/n03_cv.csv, n03_validation.csv, n03_drift.csv,
#         n03_marker_drift.csv; outputs/figures/n03_pca.png
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)
MODELS <- c("lasso", "knn", "tree", "forest")

train_df <- nhanes[nhanes$period == "train", ]

# ---- 1. Cross-validation inside training --------------------------------------
cv_rows <- list()
folds_random <- sample(x = rep(x = 1:5, length.out = nrow(train_df)))
for (model_name in MODELS) {
  risk_random <- numeric(length = nrow(train_df))
  for (f in 1:5) {
    in_fold <- folds_random == f
    fit <- fit_nhanes_model(model_name = model_name, train_rows = train_df[!in_fold, ])
    risk_random[in_fold] <- predict_risk(fit = fit, new_rows = train_df[in_fold, ])
  }
  risk_cycle <- numeric(length = nrow(train_df))
  for (c_out in TRAIN_CYCLES) {
    in_cycle <- train_df$cycle == c_out
    fit <- fit_nhanes_model(model_name = model_name, train_rows = train_df[!in_cycle, ])
    risk_cycle[in_cycle] <- predict_risk(fit = fit, new_rows = train_df[in_cycle, ])
  }
  cv_rows[[length(cv_rows) + 1]] <- data.frame(
    model = model_name,
    random_cv_auc = auc_of(outcome = train_df$death_3y, risk = risk_random),
    leave_cycle_out_auc = auc_of(outcome = train_df$death_3y, risk = risk_cycle))
  cat(model_name, "CV done\n")
}
cv_table <- dplyr::bind_rows(cv_rows)
print(cv_table, digits = 3)
readr::write_csv(x = cv_table, file = file.path(path_tables, "n03_cv.csv"))

# ---- 2. Validation cycles -----------------------------------------------------
fits <- list()
for (model_name in MODELS) {
  fits[[model_name]] <- fit_nhanes_model(model_name = model_name, train_rows = train_df)
}
validation_rows <- list()
for (c_val in VALIDATE_CYCLES) {
  rows <- nhanes[nhanes$cycle == c_val, ]
  for (model_name in MODELS) {
    risk <- predict_risk(fit = fits[[model_name]], new_rows = rows)
    ci <- auc_ci(outcome = rows$death_3y, risk = risk)
    validation_rows[[length(validation_rows) + 1]] <- data.frame(
      model = model_name, cycle = c_val, n = nrow(rows), deaths = sum(rows$death_3y),
      auc = auc_of(outcome = rows$death_3y, risk = risk), auc_low = ci[["low"]], auc_high = ci[["high"]],
      observed_expected = observed_expected(outcome = rows$death_3y, risk = risk))
  }
}
validation_table <- dplyr::bind_rows(validation_rows)
print(validation_table, digits = 3)
readr::write_csv(x = validation_table, file = file.path(path_tables, "n03_validation.csv"))
cat("\nMean validation AUC by model:\n")
validation_table |>
  dplyr::group_by(model) |>
  dplyr::summarise(mean_auc = round(mean(auc), 3)) |>
  print()
if ("lasso" %in% MODELS) {
  coefs <- as.matrix(coef(object = fits$lasso$model, s = "lambda.min"))
  # drop = FALSE keeps the one-column matrix a matrix
  kept <- coefs[coefs[, 1] != 0, , drop = FALSE]
  cat("\nLasso keeps", nrow(kept) - 1, "of", length(PREDICTORS), "predictors:\n")
  largest_first <- order(-abs(kept[, 1]))
  print(round(kept[largest_first, , drop = FALSE], 3))
}

# ---- 3. Label-free drift checks on every later cycle --------------------------
train_x <- transform_predictors(data = train_df)[, BIOMARKERS]
adjustment <- fit_demographic_adjustment(train_rows = train_df)
train_resid <- demographic_residuals(adjustment = adjustment, rows = train_df)

drift_rows <- list()
marker_rows <- list()
for (c_new in c(VALIDATE_CYCLES, TEST_CYCLES)) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  new_x <- transform_predictors(data = rows)[, BIOMARKERS]
  new_resid <- demographic_residuals(adjustment = adjustment, rows = rows)
  raw_d <- median_ks_d(reference_x = train_x, new_x = new_x)
  raw_threshold <- size_matched_threshold(reference_x = train_x, new_size = nrow(rows))
  adj_d <- median_ks_d(reference_x = train_resid, new_x = new_resid)
  adj_threshold <- size_matched_threshold(reference_x = train_resid, new_size = nrow(rows))
  drift_rows[[length(drift_rows) + 1]] <- data.frame(
    cycle = c_new, n = nrow(rows), raw_median_d = raw_d, raw_threshold = raw_threshold,
    raw_alarm = raw_d > raw_threshold, adjusted_median_d = adj_d,
    adjusted_threshold = adj_threshold, adjusted_alarm = adj_d > adj_threshold)
  for (m in BIOMARKERS) {
    raw_ks <- suppressWarnings(ks.test(x = train_x[, m], y = new_x[, m], exact = FALSE))
    adjusted_ks <- suppressWarnings(ks.test(x = train_resid[, m], y = new_resid[, m], exact = FALSE))
    marker_rows[[length(marker_rows) + 1]] <- data.frame(
      cycle = c_new, marker = m,
      raw_d = unname(raw_ks$statistic),
      adjusted_d = unname(adjusted_ks$statistic))
  }
  cat(c_new, "drift done\n")
}
drift_table <- dplyr::bind_rows(drift_rows)
print(drift_table, digits = 3)
readr::write_csv(x = drift_table, file = file.path(path_tables, "n03_drift.csv"))
marker_table <- dplyr::bind_rows(marker_rows)
readr::write_csv(x = marker_table, file = file.path(path_tables, "n03_marker_drift.csv"))
cat("\nLargest adjusted drift per cycle (top 4 markers):\n")
for (c_new in unique(marker_table$cycle)) {
  top_markers <- marker_table |>
    dplyr::filter(cycle == c_new) |>
    dplyr::arrange(dplyr::desc(adjusted_d)) |>
    utils::head(n = 4)
  cat(c_new, ":", paste0(top_markers$marker, " ", round(top_markers$adjusted_d, 2), collapse = ", "), "\n")
}

# ---- 4. PCA of the blood tests, fitted on training years ---------------------
scaler <- fit_scaler(training_x = train_x)
train_scaled <- apply_scaler(x = train_x, scaler = scaler)
pca <- prcomp(x = train_scaled, center = FALSE, scale. = FALSE)
share <- pca$sdev^2 / sum(pca$sdev^2)
cat("PC1, PC2 share:", round(share[1:2], 3), "; components for 80%:", which(cumsum(share) >= 0.8)[1], "\n")
all_biomarkers <- transform_predictors(data = nhanes)[, BIOMARKERS]
all_x <- apply_scaler(x = all_biomarkers, scaler = scaler)
# %*% is matrix multiplication: each person's scores on PC1 and PC2
scores <- data.frame(all_x %*% pca$rotation[, 1:2], cycle = nhanes$cycle)
cycle_means <- scores |>
  dplyr::group_by(cycle) |>
  dplyr::summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop") |>
  dplyr::mutate(year = cycle_year(cycle_label = cycle))
figure_pca <- ggplot2::ggplot(data = cycle_means, mapping = ggplot2::aes(x = PC1, y = PC2)) +
  ggplot2::geom_path(colour = "grey60") +
  ggplot2::geom_point(mapping = ggplot2::aes(colour = year), size = 4) +
  ggplot2::geom_text(mapping = ggplot2::aes(label = cycle), nudge_y = 0.06, size = 3) +
  ggplot2::scale_colour_viridis_c() +
  ggplot2::labs(title = "Average blood-test profile of each NHANES cycle (PCA fit on 1999-2006)",
                subtitle = paste0("PC1 ", round(100 * share[1]), "%, PC2 ", round(100 * share[2]),
                                  "% of training variance"), colour = "Year") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n03_pca.png"), plot = figure_pca,
                width = 8, height = 5.5, dpi = 150)
