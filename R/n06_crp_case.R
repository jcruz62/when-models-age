# =============================================================================
# n06_crp_case.R  (NHANES, exploratory)  -- a biomarker that changes test
#
# CRP (inflammation) was measured in mg/dL in 1999-2010, NOT measured in
# 2011-2014, and came back in 2015-16 as high-sensitivity CRP in mg/L on a
# different analyzer. 1 mg/dL = 10 mg/L.
#
# A lasso is fitted on 1999-2006 WITH log CRP added to the 45 predictors,
# then scored on 2015-16 three ways:
#   correct units   hsCRP (mg/L) / 10, so it is in mg/dL like training
#   naive pipeline  hsCRP fed in as if it were mg/dL (10x too large)
#   CRP missing     CRP replaced by the training median (what a pipeline might
#                   do in 2011-2014, when it was not measured)
# and on 2007-2010 (validation, same CRP test) for reference.
# For each: AUC, observed/expected deaths, and the KS distance of CRP alone.
#
# Output: outputs/tables/n06_crp_case.csv
# =============================================================================

# local = TRUE defines the setup helpers (fit_nhanes_model, transform_predictors)
# in THIS script's environment, so they see the CRP-augmented PREDICTORS below.
# Without it, run_all.R puts the helpers in the global environment and they
# silently use the original PREDICTORS (no "crp" column).
source(file = here::here("R", "n00_nhanes_setup.R"), local = TRUE)
set.seed(seed = MASTER_SEED)

# Training and validation CRP is in mg/dL already
nhanes$crp <- nhanes$crp_mg_dl
train_df <- nhanes[nhanes$period == "train" & !is.na(nhanes$crp), ]

# Add log CRP to the predictor set for this script only (originals kept)
PREDICTORS_WITHOUT_CRP <- PREDICTORS
LOG_MARKERS_WITHOUT_CRP <- LOG_MARKERS
PREDICTORS <- c(PREDICTORS, "crp")
LOG_MARKERS <- c(LOG_MARKERS, "crp")
crp_fit <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)
crp_coefficients <- coef(object = crp_fit$model, s = "lambda.min") |>
  as.matrix()
crp_coef <- crp_coefficients["crp", 1]
cat("Lasso coefficient on log CRP (per training SD):", round(crp_coef, 3), "\n")
training_median_crp <- median(train_df$crp)

score_scenario <- function(rows, label) {
  risk <- predict_risk(fit = crp_fit, new_rows = rows)
  crp_ks <- suppressWarnings(ks.test(x = log(train_df$crp + 0.1), y = log(rows$crp + 0.1),
                                     exact = FALSE))
  crp_d <- crp_ks$statistic
  return(data.frame(scenario = label, n = nrow(rows), deaths = sum(rows$death_3y),
                    median_crp_used = median(rows$crp),
                    auc = auc_of(outcome = rows$death_3y, risk = risk),
                    observed_expected = observed_expected(outcome = rows$death_3y, risk = risk),
                    crp_ks_d = unname(crp_d)))
}

out <- list()
validation_rows <- nhanes[nhanes$period == "validate" & !is.na(nhanes$crp), ]
out[[1]] <- score_scenario(rows = validation_rows, label = "2007-2010, same CRP test")

rows_2015 <- nhanes[nhanes$cycle == "2015-2016" & !is.na(nhanes$hscrp_mg_l), ]
correct <- rows_2015
correct$crp <- correct$hscrp_mg_l / 10
out[[2]] <- score_scenario(rows = correct, label = "2015-2016, hsCRP converted to mg/dL")
naive <- rows_2015
naive$crp <- naive$hscrp_mg_l
out[[3]] <- score_scenario(rows = naive, label = "2015-2016, hsCRP fed in as mg/dL (10x)")
missing_rows <- nhanes[nhanes$cycle %in% c("2011-2012", "2013-2014"), ]
missing_rows$crp <- training_median_crp
out[[4]] <- score_scenario(rows = missing_rows, label = "2011-2014, CRP missing -> training median")

crp_table <- bind_rows(out)
print(crp_table, digits = 3)
# How the median-KS alarm sees the 10x unit error: CRP is 1 of 44 tests, so
# the median over tests barely moves even when CRP alone has D = 0.6.
write_csv(x = crp_table, file = file.path(path_tables, "n06_crp_case.csv"))

# Same people (2015-16), the lasso WITHOUT CRP, for comparison
PREDICTORS <- PREDICTORS_WITHOUT_CRP
LOG_MARKERS <- LOG_MARKERS_WITHOUT_CRP
base_fit <- fit_nhanes_model(model_name = "lasso", train_rows = nhanes[nhanes$period == "train", ])
base_risk <- predict_risk(fit = base_fit, new_rows = rows_2015)
base_auc <- auc_of(outcome = rows_2015$death_3y, risk = base_risk)
cat("2015-16 lasso without CRP: AUC", round(base_auc, 3), "\n")
