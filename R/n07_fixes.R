# =============================================================================
# n07_fixes.R  (NHANES, exploratory, after the locked test)
#
# Fixes for the lasso on each test cycle (2011-12, 2013-14, 2015-16):
#   none               locked 1999-2006 lasso
#   lab_correction     LABEL-FREE: shift each blood test back by its
#                      demographic-adjusted mean drift (from n05, part B)
#   recal_intercept    keep the model; re-estimate only the intercept on the
#                      previous cycle's outcomes ("recalibration in the large")
#   recal_slope        re-estimate intercept AND slope of the linear predictor
#                      on the previous cycle (logistic recalibration)
#   retrain_all        refit the lasso on every cycle up to the previous one
#   retrain_recent     refit the lasso on the two previous cycles only
#
# Assumption (optimistic): the previous cycle's 3-year outcomes are known when
# the new cycle is scored. In reality they arrive about 3 years later.
#
# Output: outputs/tables/n07_fixes.csv
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)
train_df <- nhanes[nhanes$period == "train", ]
lasso_fit <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)
adjustment <- fit_demographic_adjustment(train_rows = train_df)
train_resid_mean <- colMeans(demographic_residuals(adjustment = adjustment, rows = train_df))

# Linear predictor (log-odds) from a predicted probability
logit <- function(p) {
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  return(log(p / (1 - p)))
}
inverse_logit <- function(z) {
  return(1 / (1 + exp(-z)))
}

lab_corrected <- function(rows) {
  resid_shift <- colMeans(demographic_residuals(adjustment = adjustment, rows = rows)) - train_resid_mean
  for (m in BIOMARKERS) {
    if (m %in% LOG_MARKERS) {
      rows[[m]] <- exp(log(rows[[m]] + 0.1) - resid_shift[[m]]) - 0.1
    } else {
      rows[[m]] <- rows[[m]] - resid_shift[[m]]
    }
  }
  return(rows)
}

fix_rows <- list()
for (c_test in TEST_CYCLES) {
  i <- match(x = c_test, table = CYCLES)
  rows <- nhanes[nhanes$cycle == c_test, ]
  previous <- nhanes[nhanes$cycle == CYCLES[i - 1], ]
  risks <- list()

  risks$none <- predict_risk(fit = lasso_fit, new_rows = rows)
  risks$lab_correction <- predict_risk(fit = lasso_fit, new_rows = lab_corrected(rows = rows))

  lp_previous <- logit(p = predict_risk(fit = lasso_fit, new_rows = previous))
  lp_new <- logit(p = risks$none)
  # Intercept only: the old linear predictor enters as a fixed offset
  recal_1 <- glm(formula = death_3y ~ 1, family = binomial(link = "logit"),
                 data = data.frame(death_3y = previous$death_3y), offset = lp_previous)
  risks$recal_intercept <- inverse_logit(z = coef(recal_1)[1] + lp_new)
  # Intercept and slope
  recal_2 <- glm(formula = death_3y ~ lp, family = binomial(link = "logit"),
                 data = data.frame(death_3y = previous$death_3y, lp = lp_previous))
  risks$recal_slope <- inverse_logit(z = coef(recal_2)[1] + coef(recal_2)[2] * lp_new)

  retrain_all <- fit_nhanes_model(model_name = "lasso",
                                  train_rows = nhanes[nhanes$cycle %in% CYCLES[1:(i - 1)], ])
  risks$retrain_all <- predict_risk(fit = retrain_all, new_rows = rows)
  retrain_recent <- fit_nhanes_model(model_name = "lasso",
                                     train_rows = nhanes[nhanes$cycle %in% CYCLES[(i - 2):(i - 1)], ])
  risks$retrain_recent <- predict_risk(fit = retrain_recent, new_rows = rows)

  for (method in names(risks)) {
    fix_rows[[length(fix_rows) + 1]] <- data.frame(
      cycle = c_test, method = method,
      needs_labels = !(method %in% c("none", "lab_correction")),
      auc = auc_of(outcome = rows$death_3y, risk = risks[[method]]),
      observed_expected = observed_expected(outcome = rows$death_3y, risk = risks[[method]]))
  }
  cat(c_test, "done\n")
}
fix_table <- do.call(what = rbind, args = fix_rows)
fix_table$abs_log_oe <- abs(log(fix_table$observed_expected))
print(fix_table, digits = 3)
readr::write_csv(x = fix_table, file = file.path(path_tables, "n07_fixes.csv"))

summary_table <- dplyr::summarise(
  .data = dplyr::group_by(.data = fix_table, method, needs_labels),
  mean_auc = mean(auc), min_oe = min(observed_expected), max_oe = max(observed_expected),
  mean_abs_log_oe = mean(abs_log_oe), .groups = "drop")
summary_table <- summary_table[order(summary_table$mean_abs_log_oe), ]
print(as.data.frame(summary_table), digits = 3)
readr::write_csv(x = summary_table, file = file.path(path_tables, "n07_fixes_summary.csv"))
