# =============================================================================
# n00_nhanes_setup.R  (shared settings and helpers for the NHANES scripts)
# Sourced at the top of n03 onward.
# =============================================================================

source(file = here::here("R", "00_setup.R"))

nhanes <- readRDS(file = file.path(path_processed_data, "nhanes.rds"))
BIOMARKERS <- attr(x = nhanes, which = "biomarkers")
PREDICTORS <- c("age", "female", BIOMARKERS)

# ---- Split (agreed and locked on Nov 22, before any model was fit) -----------
CYCLES <- c("1999-2000", "2001-2002", "2003-2004", "2005-2006", "2007-2008",
            "2009-2010", "2011-2012", "2013-2014", "2015-2016")
TRAIN_CYCLES <- CYCLES[1:4]
VALIDATE_CYCLES <- CYCLES[5:6]
TEST_CYCLES <- CYCLES[7:9]
# case_when() checks each condition in order and uses the first one that is TRUE
nhanes <- nhanes |>
  dplyr::mutate(period = dplyr::case_when(
    cycle %in% TRAIN_CYCLES    ~ "train",
    cycle %in% VALIDATE_CYCLES ~ "validate",
    cycle %in% TEST_CYCLES     ~ "test"
  ))
# Mid-point year of each cycle, for plots
cycle_year <- function(cycle_label) {
  return(as.numeric(substr(x = cycle_label, start = 1, stop = 4)) + 1)
}

# ---- Skewed markers are log-transformed (fixed list, chosen from biology) ---
# log(x + 0.1): the 0.1 keeps zero counts (e.g. basophils) finite.
LOG_MARKERS <- c("alt", "ast", "ggt", "triglycerides", "bilirubin", "glucose", "creatinine",
                 "bun", "wbc", "neut_n", "lymph_n", "mono_n", "eos_n", "baso_n",
                 "eos_pct", "baso_pct")
transform_predictors <- function(data) {
  x <- as.matrix(data[, PREDICTORS])
  for (m in LOG_MARKERS) {
    x[, m] <- log(x[, m] + 0.1)
  }
  return(x)
}

# ---- Models: each returns predicted probability of death within 3 years ----
fit_nhanes_model <- function(model_name, train_rows, seed = MASTER_SEED) {
  set.seed(seed = seed)
  x_raw <- transform_predictors(data = train_rows)
  scaler <- fit_scaler(training_x = x_raw)
  x <- apply_scaler(x = x_raw, scaler = scaler)
  y <- train_rows$death_3y
  model <- NULL

  if (model_name == "lasso") {
    model <- glmnet::cv.glmnet(x = x, y = y, family = "binomial", alpha = 1,
                               standardize = FALSE, type.measure = "auc", nfolds = 5)
  } else if (model_name == "forest") {
    model <- randomForest::randomForest(x = x, y = factor(y), ntree = 500, nodesize = 5)
  } else if (model_name == "tree") {
    # With 2-3% deaths, an ordinary tree prunes back to "nobody dies".
    # Equal priors (parms = list(prior = ...)) make a death count as much as a
    # survival when choosing splits; then prune at the CV minimum.
    tree_data <- data.frame(y = factor(y), x)
    full_tree <- rpart::rpart(formula = y ~ ., data = tree_data,
                              method = "class", parms = list(prior = c(0.5, 0.5)),
                              control = rpart::rpart.control(cp = 0.001, minbucket = 20, xval = 10))
    # cptable has one row per tree size; pick the row with the smallest CV error
    cp_table <- full_tree$cptable
    best_row <- which.min(cp_table[, "xerror"])
    best_cp <- cp_table[best_row, "CP"]
    model <- rpart::prune(tree = full_tree, cp = best_cp)
  } else if (model_name == "knn") {
    model <- list(x = x, y = y, k = 50)
  }

  return(list(name = model_name, model = model, scaler = scaler, x_raw = x_raw))
}

predict_risk <- function(fit, new_rows) {
  # |> passes the left side into the next function; "_" marks where it goes
  x <- new_rows |>
    transform_predictors(data = _) |>
    apply_scaler(x = _, scaler = fit$scaler)
  risk <- NULL

  if (fit$name == "lasso") {
    risk <- predict(object = fit$model, newx = x, s = "lambda.min", type = "response")
  } else if (fit$name == "forest") {
    probabilities <- predict(object = fit$model, newdata = x, type = "prob")
    risk <- probabilities[, "1"]
  } else if (fit$name == "tree") {
    probabilities <- predict(object = fit$model, newdata = data.frame(x), type = "prob")
    risk <- probabilities[, "1"]
  } else if (fit$name == "knn") {
    # Share of the k nearest training adults who died (FNN finds neighbours fast).
    # nn.index has one row per new person and k columns of neighbour row numbers.
    neighbours <- FNN::get.knnx(data = fit$model$x, query = x, k = fit$model$k)$nn.index
    neighbour_died <- matrix(data = fit$model$y[neighbours], nrow = nrow(x))
    risk <- rowMeans(neighbour_died)
  }

  return(as.vector(risk))
}

# ---- Metrics --------------------------------------------------------------------
auc_of <- function(outcome, risk) {
  auc_value <- pROC::auc(response = outcome, predictor = risk, quiet = TRUE,
                         levels = c(0, 1), direction = "<")
  return(as.numeric(auc_value))
}
auc_ci <- function(outcome, risk) {
  roc_curve <- pROC::roc(response = outcome, predictor = risk, quiet = TRUE,
                         levels = c(0, 1), direction = "<")
  ci <- pROC::ci.auc(roc_curve, method = "delong")
  return(c(low = ci[1], high = ci[3]))
}
# Observed / expected deaths: 1 = calibrated, below 1 = model over-predicts
observed_expected <- function(outcome, risk) {
  return(sum(outcome) / sum(risk))
}

# ---- Drift checks (label-free) -------------------------------------------------
median_ks_d <- function(reference_x, new_x) {
  d_values <- numeric(length = ncol(reference_x))
  for (k in seq_len(ncol(reference_x))) {
    # suppressWarnings() hides the "ties" warning; D is still correct
    ks_result <- suppressWarnings(ks.test(x = reference_x[, k], y = new_x[, k], exact = FALSE))
    d_values[k] <- ks_result$statistic
  }
  return(median(d_values))
}
size_matched_threshold <- function(reference_x, new_size, n_draws = 100) {
  pseudo_size <- min(new_size, floor(nrow(reference_x) / 2))
  null_d <- numeric(length = n_draws)
  for (s in seq_len(n_draws)) {
    pseudo <- sample(x = nrow(reference_x), size = pseudo_size)
    # drop = FALSE keeps a one-column matrix (the risk score) a matrix
    null_d[s] <- median_ks_d(reference_x = reference_x[-pseudo, , drop = FALSE],
                             new_x = reference_x[pseudo, , drop = FALSE])
  }
  return(quantile(x = null_d, probs = 0.95))
}

# Demographic-adjusted check: for each blood test, a linear regression on age
# (quadratic), sex and race/ethnicity is fitted in the TRAINING years; the drift
# check is then run on the residuals. A change in WHO was sampled moves the raw
# values but not the residuals; a change in HOW the test measures moves both.
fit_demographic_adjustment <- function(train_rows) {
  x <- transform_predictors(data = train_rows)[, BIOMARKERS]
  models <- list()
  for (m in BIOMARKERS) {
    marker_data <- data.frame(value = x[, m], age = train_rows$age,
                              female = train_rows$female, race_eth = train_rows$race_eth)
    models[[m]] <- lm(formula = value ~ poly(age, 2, raw = TRUE) * female + race_eth,
                      data = marker_data)
  }
  return(models)
}
demographic_residuals <- function(adjustment, rows) {
  x <- transform_predictors(data = rows)[, BIOMARKERS]
  out <- matrix(data = NA_real_, nrow = nrow(rows), ncol = length(BIOMARKERS),
                dimnames = list(NULL, BIOMARKERS))
  new_data <- data.frame(age = rows$age, female = rows$female, race_eth = rows$race_eth)
  for (m in BIOMARKERS) {
    out[, m] <- x[, m] - predict(object = adjustment[[m]], newdata = new_data)
  }
  return(out)
}
