# =============================================================================
# n13_other_workarounds.R  (NHANES, exploratory, after the locked test)
#
# Two more ways around the 3-year outcome delay (plan: Addendum 2 in
# report/delay_workarounds_plan.md, written before these results):
#
#   A. Shorter outcome: refit the lasso to predict death within 12 months, so
#      the previous cycle's outcomes are known when a new cycle starts.
#   B. Label-free estimation (confidence-based, like NannyML CBPE): estimate
#      AUC and expected deaths from the predicted risks alone, then compare
#      with what really happened.
#
# Output: outputs/tables/n13_one_year_outcome.csv
#         outputs/tables/n13_label_free_estimates.csv
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)

LATER_CYCLES <- c(VALIDATE_CYCLES, TEST_CYCLES)
nhanes$death_1y <- as.integer(nhanes$mortstat == 1 & nhanes$permth_exm <= 12)

# Same timing rules as n12: exam at the cycle midpoint, scored at its start
cycle_start_year <- function(cycle_label) {
  return(as.numeric(substr(x = cycle_label, start = 1, stop = 4)))
}
exam_time <- function(cycle_label) {
  return(cycle_start_year(cycle_label = cycle_label) + 1)
}
scoring_time <- function(cycle_label) {
  return(cycle_start_year(cycle_label = cycle_label))
}
logit <- function(prob) {
  prob <- pmax(prob, 1e-6)
  prob <- pmin(prob, 1 - 1e-6)
  return(log(prob / (1 - prob)))
}
inverse_logit <- function(z) {
  return(1 / (1 + exp(-z)))
}


# ---- A. One-year outcome ------------------------------------------------------

train_df <- nhanes[nhanes$period == "train", ]
# fit_nhanes_model() reads the outcome from the death_3y column, so pass a
# copy where that column holds the 1-year outcome instead
train_1y <- train_df
train_1y$death_3y <- train_1y$death_1y
lasso_1y <- fit_nhanes_model(model_name = "lasso", train_rows = train_1y)

# Age-matched CDC WONDER rates (built and saved by n12)
matched_rates <- read_csv(file = file.path(path_tables, "n12_wonder_matched_rates.csv"),
                          show_col_types = FALSE)
# Reference: rates over the training cycles' 1-year outcome windows
training_rate <- mean(matched_rates$age_adjusted_death_rate[
  match(x = exam_time(cycle_label = TRAIN_CYCLES), table = matched_rates$year)
])

one_year_rows <- list()
for (c_new in LATER_CYCLES) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  frozen_risk <- predict_risk(fit = lasso_1y, new_rows = rows)
  score_at <- scoring_time(cycle_label = c_new)

  # full_followup: post-training people whose 12 months are already observed
  known_cycles <- LATER_CYCLES[exam_time(cycle_label = LATER_CYCLES) + 1 <= score_at]
  k <- 1
  n_known_deaths <- 0
  if (length(known_cycles) > 0) {
    known <- nhanes[nhanes$cycle %in% known_cycles, ]
    known_lp <- logit(prob = predict_risk(fit = lasso_1y, new_rows = known))
    # Intercept-only recalibration: the old log-odds enter as a fixed offset
    recal <- glm(formula = death_1y ~ 1, family = binomial(link = "logit"),
                 data = known, offset = known_lp)
    k <- coef(recal)[[1]]
    n_known_deaths <- sum(known$death_1y)
  }

  # wonder_latest: same rule as n12 (rates published 3 years later)
  latest_published <- score_at - 3
  recent <- matched_rates[matched_rates$year >= latest_published - 1 &
                            matched_rates$year <= latest_published, ]
  rate_shift <- log(mean(recent$age_adjusted_death_rate) / training_rate)

  risks <- list(
    frozen = frozen_risk,
    full_followup = inverse_logit(z = logit(prob = frozen_risk) + k),
    wonder_latest = inverse_logit(z = logit(prob = frozen_risk) + rate_shift)
  )
  for (strategy in names(risks)) {
    oe <- observed_expected(outcome = rows$death_1y, risk = risks[[strategy]])
    one_year_rows[[length(one_year_rows) + 1]] <- data.frame(
      cycle = c_new,
      period = ifelse(test = c_new %in% TEST_CYCLES, yes = "test", no = "validate"),
      strategy = strategy,
      deaths_1y = sum(rows$death_1y),
      known_cycles = paste(known_cycles, collapse = " + "),
      known_deaths = n_known_deaths,
      observed_expected = oe,
      abs_log_oe = abs(log(oe)),
      auc = auc_of(outcome = rows$death_1y, risk = risks[[strategy]])
    )
  }
}
one_year <- bind_rows(one_year_rows)
print(as.data.frame(one_year), digits = 3)
write_csv(x = one_year, file = file.path(path_tables, "n13_one_year_outcome.csv"))

one_year_summary <- one_year |>
  filter(period == "test") |>
  group_by(strategy) |>
  summarise(mean_abs_log_oe = mean(abs_log_oe), min_oe = min(observed_expected),
            max_oe = max(observed_expected), test_deaths = sum(deaths_1y), .groups = "drop") |>
  arrange(mean_abs_log_oe)
print(as.data.frame(one_year_summary), digits = 3)


# ---- B. Label-free estimation (3-year model) ----------------------------------
# If the predicted risks were exactly right, then
#   expected deaths = sum of risks          -> estimated O/E is always 1
#   expected AUC    = P(risk_i > risk_j | i dies, j survives), where person i
#                     "dies" with probability p_i and j "survives" with 1 - p_j

expected_auc <- function(risk) {
  # Sort by risk; for each person, the expected number of "survivors" with a
  # lower risk is the running sum of (1 - p) below them
  order_index <- order(risk)
  p <- risk[order_index]
  survivors_below <- cumsum(1 - p) - (1 - p)
  numerator <- sum(p * survivors_below)
  denominator <- sum(p) * sum(1 - p) - sum(p * (1 - p))
  return(numerator / denominator)
}

lasso_3y <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)
label_free_rows <- list()
for (c_new in LATER_CYCLES) {
  rows <- nhanes[nhanes$cycle == c_new, ]
  risk <- predict_risk(fit = lasso_3y, new_rows = rows)
  label_free_rows[[length(label_free_rows) + 1]] <- data.frame(
    cycle = c_new,
    estimated_auc = expected_auc(risk = risk),
    real_auc = auc_of(outcome = rows$death_3y, risk = risk),
    estimated_observed_expected = 1,
    real_observed_expected = observed_expected(outcome = rows$death_3y, risk = risk),
    expected_deaths = sum(risk),
    real_deaths = sum(rows$death_3y)
  )
}
label_free <- bind_rows(label_free_rows)
print(as.data.frame(label_free), digits = 3)
write_csv(x = label_free, file = file.path(path_tables, "n13_label_free_estimates.csv"))
