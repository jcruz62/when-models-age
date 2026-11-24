# =============================================================================
# n11_app_bundle.R
# Saves what the interactive Shiny app (app/app.R) needs for its "Try it" tab:
# the training lasso, the training blood tests and the training risk scores.
# Fitting the lasso once here keeps the app fast to open.
#
# Run after n04_final_test.R (the app also reads its outputs/tables files).
# Output: data/processed/app_bundle.rds
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))

train_df <- nhanes[nhanes$period == "train", ]

# Same model as the locked final test: fit_nhanes_model() sets its own seed,
# so this lasso is identical to the one scored in n04_final_test.R
lasso_fit <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)

# The reference data the two alarms compare against
train_x <- transform_predictors(data = train_df)[, BIOMARKERS]
train_risk <- predict_risk(fit = lasso_fit, new_rows = train_df) |>
  matrix(data = _, ncol = 1)

app_bundle <- list(
  lasso_fit = lasso_fit,
  train_x = train_x,
  train_risk = train_risk
)
saveRDS(object = app_bundle, file = here::here("data", "processed", "app_bundle.rds"))

# Check: the app's starting point should match the final-test table
check_rows <- nhanes[nhanes$cycle == "2011-2012", ]
check_risk <- predict_risk(fit = lasso_fit, new_rows = check_rows)
check_auc <- auc_of(outcome = check_rows$death_3y, risk = check_risk)
cat("Saved app bundle. 2011-2012 lasso AUC:", round(check_auc, 3),
    "(n04_final_test.csv says 0.824)\n")
