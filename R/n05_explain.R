# =============================================================================
# n05_explain.R  (NHANES, exploratory, after the locked test)  -- H3
#
# The lasso dipped a little (AUC) and over-predicted deaths in 2011-12
# (O/E 0.79). Which change explains it?
#
#   A. WHO was sampled: re-weight each later cycle to the 1999-2006 mix of
#      age group x sex x race/ethnicity (like direct age standardization),
#      then recompute AUC and O/E.
#   B. HOW the labs measured: remove each blood test's demographic-adjusted
#      mean shift (later cycle minus training), a label-free correction,
#      then rescore.
#   C. Did people simply die less? Death rates directly standardized to the
#      1999-2006 age x sex mix.
#   D. Which inputs moved the risk score? The average change in the lasso's
#      linear predictor, split into each predictor's share:
#        coefficient_j x (mean of standardized predictor j, later - training)
#
# Output: outputs/tables/n05_counterfactual.csv, n05_standardized_deaths.csv,
#         n05_score_shift.csv; outputs/figures/n05_score_shift.png
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)
LATER <- c(VALIDATE_CYCLES, TEST_CYCLES)
train_df <- nhanes[nhanes$period == "train", ]
lasso_fit <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)

# cut() turns age into 3 groups; interaction() makes one label per
# age group x sex x race/ethnicity combination (drop = TRUE skips empty ones)
nhanes$age_group <- cut(x = nhanes$age, breaks = c(19, 39, 59, 79), labels = c("20-39", "40-59", "60-79"))
nhanes$stratum <- interaction(nhanes$age_group, nhanes$female, nhanes$race_eth, drop = TRUE)
train_df <- nhanes[nhanes$period == "train", ]
train_share <- train_df$stratum |>
  table() |>
  prop.table()

# Weighted AUC: the chance that a randomly chosen death outranks a randomly
# chosen survivor, with each pair counted by the product of their weights.
weighted_auc <- function(outcome, risk, weights) {
  dead <- which(outcome == 1)
  alive <- which(outcome == 0)
  numerator <- 0
  for (i in dead) {
    wins <- (risk[i] > risk[alive]) + 0.5 * (risk[i] == risk[alive])
    numerator <- numerator + weights[i] * sum(weights[alive] * wins)
  }
  return(numerator / (sum(weights[dead]) * sum(weights[alive])))
}

# ---- A and B: counterfactual rescoring --------------------------------------
adjustment <- fit_demographic_adjustment(train_rows = train_df)
train_resid_mean <- colMeans(demographic_residuals(adjustment = adjustment, rows = train_df))

counter_rows <- list()
for (c_new in LATER) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  risk <- predict_risk(fit = lasso_fit, new_rows = rows)

  # A: weight = training share / this cycle's share of the person's stratum
  new_share <- rows$stratum |>
    table() |>
    prop.table()
  person_stratum <- as.character(rows$stratum)
  w <- as.numeric(train_share[person_stratum] / new_share[person_stratum])
  # A stratum with no training people gets weight 0
  w[is.na(w)] <- 0

  # B: shift each (transformed) blood test back by its adjusted mean drift
  new_resid_mean <- demographic_residuals(adjustment = adjustment, rows = rows) |>
    colMeans()
  resid_shift <- new_resid_mean - train_resid_mean
  corrected <- rows
  for (m in BIOMARKERS) {
    if (m %in% LOG_MARKERS) {
      corrected[[m]] <- exp(log(rows[[m]] + 0.1) - resid_shift[[m]]) - 0.1
    } else {
      corrected[[m]] <- rows[[m]] - resid_shift[[m]]
    }
  }
  risk_corrected <- predict_risk(fit = lasso_fit, new_rows = corrected)

  counter_rows[[length(counter_rows) + 1]] <- data.frame(
    cycle = c_new, period = rows$period[1],
    auc_as_observed = auc_of(outcome = rows$death_3y, risk = risk),
    oe_as_observed = observed_expected(outcome = rows$death_3y, risk = risk),
    auc_training_mix = weighted_auc(outcome = rows$death_3y, risk = risk, weights = w),
    oe_training_mix = sum(w * rows$death_3y) / sum(w * risk),
    auc_labs_corrected = auc_of(outcome = rows$death_3y, risk = risk_corrected),
    oe_labs_corrected = observed_expected(outcome = rows$death_3y, risk = risk_corrected))
}
counter_table <- dplyr::bind_rows(counter_rows)
print(counter_table, digits = 3)
readr::write_csv(x = counter_table, file = file.path(path_tables, "n05_counterfactual.csv"))

# ---- C: age x sex standardized 3-year death rate ----------------------------
nhanes$age_sex <- interaction(nhanes$age_group, nhanes$female, drop = TRUE)
standard_mix <- nhanes$age_sex[nhanes$period == "train"] |>
  table() |>
  prop.table()
death_rows <- list()
for (c_all in CYCLES) {
  rows <- nhanes[nhanes$cycle == c_all, ]
  # tapply() takes the mean death rate within each age x sex group
  rates <- tapply(X = rows$death_3y, INDEX = rows$age_sex, FUN = mean)
  death_rows[[length(death_rows) + 1]] <- data.frame(
    cycle = c_all, crude_rate = mean(rows$death_3y),
    standardized_rate = sum(standard_mix[names(rates)] * rates))
}
death_table <- dplyr::bind_rows(death_rows)
print(death_table, digits = 3)
readr::write_csv(x = death_table, file = file.path(path_tables, "n05_standardized_deaths.csv"))

# ---- D: which inputs moved the risk score? -----------------------------------
coefficient_matrix <- coef(object = lasso_fit$model, s = "lambda.min") |>
  as.matrix()
# [-1, 1] drops the intercept row and keeps the one column of coefficients
coefficients <- coefficient_matrix[-1, 1]
shift_rows <- list()
for (c_new in LATER) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  x_new <- rows |>
    transform_predictors(data = _) |>
    apply_scaler(x = _, scaler = lasso_fit$scaler)
  mean_change <- colMeans(x_new)   # training means are 0 after scaling
  contribution <- coefficients[names(mean_change)] * mean_change
  shift_rows[[length(shift_rows) + 1]] <- data.frame(cycle = c_new, predictor = names(contribution),
                                                     coefficient = coefficients[names(contribution)],
                                                     mean_change_sd = mean_change,
                                                     contribution = contribution)
}
shift_table <- dplyr::bind_rows(shift_rows)
readr::write_csv(x = shift_table, file = file.path(path_tables, "n05_score_shift.csv"))
cat("\nTotal change in the linear predictor, and the 5 largest contributions:\n")
for (c_new in LATER) {
  one_cycle <- shift_table |>
    dplyr::filter(cycle == c_new) |>
    dplyr::arrange(dplyr::desc(abs(contribution)))
  top_five <- one_cycle[1:5, ]
  cat(c_new, "total", round(sum(one_cycle$contribution), 3), "|",
      paste0(top_five$predictor, " ", round(top_five$contribution, 3), collapse = ", "), "\n")
}

# The 8 predictors with the largest contribution in any later cycle
top_predictors <- shift_table |>
  dplyr::group_by(predictor) |>
  dplyr::summarise(largest = max(abs(contribution))) |>
  dplyr::arrange(dplyr::desc(largest)) |>
  utils::head(n = 8) |>
  dplyr::pull(predictor)
plot_df <- shift_table |>
  dplyr::filter(predictor %in% top_predictors) |>
  dplyr::mutate(year = cycle_year(cycle_label = cycle))
figure_shift <- ggplot2::ggplot(data = plot_df,
                                mapping = ggplot2::aes(x = year, y = contribution, colour = predictor)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_point(size = 2) +
  ggplot2::labs(title = "Which inputs moved the lasso's risk score? (log-odds change vs 1999-2006)",
                subtitle = "Contribution = coefficient x average change of the standardized predictor",
                x = "Cycle (middle year)", y = "Change in log-odds", colour = "Predictor") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "n05_score_shift.png"), plot = figure_shift,
                width = 8, height = 5, dpi = 150)
