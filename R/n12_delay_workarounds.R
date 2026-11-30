# =============================================================================
# n12_delay_workarounds.R  (NHANES, exploratory, after the locked test)
#
# Deaths take 3 years to observe, so a calibration fix based on the model's
# own outcomes arrives about two cycles late. This script tries two ways to
# correct calibration SOONER, using only information available when each new
# cycle starts. Plan written first: report/delay_workarounds_plan.md
#
# Strategies (all keep the lasso's coefficients; only the intercept moves):
#   frozen             the 1999-2006 lasso, nothing changed
#   full_followup      intercept fix from people with all 36 months observed
#   partial_followup   intercept fix from everyone examined so far, each with
#                      the follow-up observed by scoring time (up to 36 months)
#   death_rate_latest  shift by CDC US death rates: 2 latest published years
#                      vs the training period
#   death_rate_trend   same, but extrapolating the 1999-on trend to the new
#                      cycle's 3-year outcome window
#
#   wonder_latest      SENSITIVITY (added after the primary results): same as
#   wonder_trend       death_rate_*, but with CDC WONDER death rates for ages
#                      20-79 only, standardized to the training sample's
#                      age and sex mix
#
# Input:  data/external/cdc_age_adjusted_death_rates.csv
#         (CDC/NCHS "Death rates and life expectancy at birth", data.cdc.gov,
#          dataset w9j2-ggv5; age-adjusted deaths per 100,000)
#         data/external/cdc_wonder_deaths_by_year_age_sex.csv
#         (CDC WONDER Underlying Cause of Death 1999-2020, D76, national,
#          deaths and population by year, 5-year age group and sex)
# Output: outputs/tables/n12_delay_workarounds.csv
#         outputs/tables/n12_delay_workarounds_summary.csv
# =============================================================================

source(file = here::here("R", "n00_nhanes_setup.R"))
set.seed(seed = MASTER_SEED)

PUBLICATION_LAG_YEARS <- 3   # primary; the sensitivity run uses 2
N_BOOTSTRAP <- 1000
LATER_CYCLES <- c(VALIDATE_CYCLES, TEST_CYCLES)

train_df <- nhanes[nhanes$period == "train", ]
# fit_nhanes_model() sets its own seed, so this is the same lasso as n04
lasso_fit <- fit_nhanes_model(model_name = "lasso", train_rows = train_df)

death_rates <- read_csv(
  file = here::here("data", "external", "cdc_age_adjusted_death_rates.csv"),
  show_col_types = FALSE
)

# ---- CDC WONDER rates for ages 20-79, matched to the training sample --------
# Each year's rate is a weighted average of the 5-year age x sex rates, with
# weights = share of the TRAINING sample in each age x sex group. Only the year
# changes, so the series tracks mortality for "our kind of people".
wonder <- read_csv(
  file = here::here("data", "external", "cdc_wonder_deaths_by_year_age_sex.csv"),
  show_col_types = FALSE
) |>
  mutate(age_group = trimws(age_group),
         deaths = suppressWarnings(as.numeric(deaths)),
         population = suppressWarnings(as.numeric(population)),
         age_low = suppressWarnings(as.numeric(sub(pattern = "-.*", replacement = "", x = age_group)))) |>
  filter(!is.na(age_low), age_low >= 20, age_low <= 75)

train_groups <- train_df |>
  mutate(age_low = 5 * floor(age / 5),
         sex = ifelse(test = female == 1, yes = "Female", no = "Male")) |>
  count(age_low, sex, name = "n_people") |>
  mutate(weight = n_people / sum(n_people))

matched_rates <- wonder |>
  inner_join(y = train_groups, by = c("age_low", "sex")) |>
  group_by(year) |>
  summarise(age_adjusted_death_rate = sum(weight * deaths / population) * 1e5,
            .groups = "drop")


# ---- 1. Timing helpers -------------------------------------------------------

# First calendar year of a cycle: "2011-2012" -> 2011
cycle_start_year <- function(cycle_label) {
  return(as.numeric(substr(x = cycle_label, start = 1, stop = 4)))
}

# Exam date, in years, set to the middle of the cycle (Jan 1 of its second
# year). Public NHANES only gives a 6-month exam window, not the date.
exam_time <- function(cycle_label) {
  return(cycle_start_year(cycle_label = cycle_label) + 1)
}

# A cycle is scored at the start of its first year (Jan 1)
scoring_time <- function(cycle_label) {
  return(cycle_start_year(cycle_label = cycle_label))
}

# Calendar years covered by a cycle's 3-year outcome window
outcome_years <- function(cycle_label) {
  first_year <- exam_time(cycle_label = cycle_label)
  return(first_year:(first_year + 2))
}


# ---- 2. Risk helpers -----------------------------------------------------------

logit <- function(prob) {
  # Keep prob away from exactly 0 or 1, where log-odds would be infinite
  prob <- pmax(prob, 1e-6)
  prob <- pmin(prob, 1 - 1e-6)
  return(log(prob / (1 - prob)))
}
inverse_logit <- function(z) {
  return(1 / (1 + exp(-z)))
}

# Scale the hazard by k: a 3-year risk p becomes 1 - (1 - p)^k
scale_hazard <- function(risk, k) {
  return(1 - (1 - risk)^k)
}

brier_score <- function(outcome, risk) {
  return(mean((risk - outcome)^2))
}


# ---- 3. Method: intercept fix from follow-up observed so far -----------------
# Poisson model  deaths ~ 1 + offset(log(expected hazard)).
# Expected cumulative hazard over the observed months, assuming a constant
# hazard over the 3 years:  -log(1 - p) * months_observed / 36.
# exp(intercept) = k, how much higher (k > 1) or lower (k < 1) the real
# death rate is than the model expects.

followup_factor <- function(new_cycle, partial_allowed) {
  score_at <- scoring_time(cycle_label = new_cycle)

  # Update data: post-training people examined before scoring time
  candidate_cycles <- LATER_CYCLES[exam_time(cycle_label = LATER_CYCLES) < score_at]
  if (length(candidate_cycles) == 0) {
    return(list(k = 1, n_people = 0, n_deaths = 0, cycles_used = ""))
  }
  rows <- nhanes[nhanes$cycle %in% candidate_cycles, ]

  # Months of follow-up visible at scoring time, capped at 36
  months_visible <- (score_at - exam_time(cycle_label = rows$cycle)) * 12
  months_observed <- pmin(months_visible, 36)
  if (!partial_allowed) {
    # Only people whose full 36 months are already observed
    keep <- months_visible >= 36
    rows <- rows[keep, ]
    months_observed <- months_observed[keep]
  }
  if (nrow(rows) == 0) {
    return(list(k = 1, n_people = 0, n_deaths = 0, cycles_used = ""))
  }

  # A death counts only if it happened within the observed months
  died_observed <- as.integer(rows$mortstat == 1 & rows$permth_exm <= months_observed)
  risk <- predict_risk(fit = lasso_fit, new_rows = rows)
  expected_hazard <- -log(1 - risk) * months_observed / 36

  poisson_fit <- glm(formula = died_observed ~ 1,
                     family = poisson(link = "log"),
                     offset = log(expected_hazard))
  k <- exp(coef(poisson_fit)[[1]])

  return(list(k = k, n_people = nrow(rows), n_deaths = sum(died_observed),
              cycles_used = paste(unique(rows$cycle), collapse = " + ")))
}


# ---- 4. Method: shift by published US death rates -------------------------------

# Reference: mean rate over the training cycles' 3-year outcome windows
training_years <- unlist(lapply(X = TRAIN_CYCLES, FUN = outcome_years))
training_rate_of <- function(rate_table) {
  return(mean(rate_table$age_adjusted_death_rate[
    match(x = training_years, table = rate_table$year)
  ]))
}
training_rate <- training_rate_of(rate_table = death_rates)

death_rate_shift <- function(new_cycle, method, lag_years, rate_table = death_rates) {
  latest_published <- scoring_time(cycle_label = new_cycle) - lag_years
  published <- rate_table[rate_table$year >= 1999 & rate_table$year <= latest_published, ]

  target_rate <- NULL
  if (method == "latest") {
    # Mean of the 2 most recent published years
    recent <- published[published$year >= latest_published - 1, ]
    target_rate <- mean(recent$age_adjusted_death_rate)
  } else if (method == "trend") {
    # Log-linear trend over the published years, extrapolated to the
    # new cycle's outcome window
    trend_fit <- lm(formula = log(age_adjusted_death_rate) ~ year, data = published)
    future <- data.frame(year = outcome_years(cycle_label = new_cycle))
    target_rate <- mean(exp(predict(object = trend_fit, newdata = future)))
  }

  # With about 2% deaths, an odds ratio and a rate ratio are nearly equal,
  # so the log-odds are shifted by the log of the rate ratio
  return(list(shift = log(target_rate / training_rate_of(rate_table = rate_table)),
              target_rate = target_rate, latest_published = latest_published))
}


# ---- 5. Score every later cycle with every strategy ------------------------------

bootstrap_oe_ci <- function(outcome, risk) {
  oe_values <- numeric(length = N_BOOTSTRAP)
  for (b in seq_len(N_BOOTSTRAP)) {
    picked <- sample(x = length(outcome), size = length(outcome), replace = TRUE)
    oe_values[b] <- observed_expected(outcome = outcome[picked], risk = risk[picked])
  }
  return(quantile(x = oe_values, probs = c(0.025, 0.975)))
}

run_all_strategies <- function(lag_years) {
  result_rows <- list()
  for (c_new in LATER_CYCLES) {
    rows <- nhanes[nhanes$cycle == c_new, ]
    frozen_risk <- predict_risk(fit = lasso_fit, new_rows = rows)

    full <- followup_factor(new_cycle = c_new, partial_allowed = FALSE)
    partial <- followup_factor(new_cycle = c_new, partial_allowed = TRUE)
    latest <- death_rate_shift(new_cycle = c_new, method = "latest", lag_years = lag_years)
    trend <- death_rate_shift(new_cycle = c_new, method = "trend", lag_years = lag_years)
    w_latest <- death_rate_shift(new_cycle = c_new, method = "latest", lag_years = lag_years,
                                 rate_table = matched_rates)
    w_trend <- death_rate_shift(new_cycle = c_new, method = "trend", lag_years = lag_years,
                                rate_table = matched_rates)

    risks <- list(
      frozen = frozen_risk,
      full_followup = scale_hazard(risk = frozen_risk, k = full$k),
      partial_followup = scale_hazard(risk = frozen_risk, k = partial$k),
      death_rate_latest = inverse_logit(z = logit(prob = frozen_risk) + latest$shift),
      death_rate_trend = inverse_logit(z = logit(prob = frozen_risk) + trend$shift),
      wonder_latest = inverse_logit(z = logit(prob = frozen_risk) + w_latest$shift),
      wonder_trend = inverse_logit(z = logit(prob = frozen_risk) + w_trend$shift)
    )
    adjustment <- c(frozen = 1, full_followup = full$k, partial_followup = partial$k,
                    death_rate_latest = exp(latest$shift), death_rate_trend = exp(trend$shift),
                    wonder_latest = exp(w_latest$shift), wonder_trend = exp(w_trend$shift))
    information <- c(
      frozen = "none",
      full_followup = paste0(full$cycles_used, " (", full$n_deaths, " deaths)"),
      partial_followup = paste0(partial$cycles_used, " (", partial$n_deaths, " deaths)"),
      death_rate_latest = paste0("CDC rates to ", latest$latest_published),
      death_rate_trend = paste0("CDC trend 1999-", trend$latest_published),
      wonder_latest = paste0("WONDER ages 20-79 to ", w_latest$latest_published),
      wonder_trend = paste0("WONDER ages 20-79 trend 1999-", w_trend$latest_published)
    )

    for (strategy in names(risks)) {
      oe <- observed_expected(outcome = rows$death_3y, risk = risks[[strategy]])
      oe_ci <- bootstrap_oe_ci(outcome = rows$death_3y, risk = risks[[strategy]])
      result_rows[[length(result_rows) + 1]] <- data.frame(
        lag_years = lag_years,
        cycle = c_new,
        period = ifelse(test = c_new %in% TEST_CYCLES, yes = "test", no = "validate"),
        strategy = strategy,
        information_used = information[[strategy]],
        risk_multiplier = adjustment[[strategy]],
        observed_expected = oe,
        oe_low = oe_ci[[1]],
        oe_high = oe_ci[[2]],
        abs_log_oe = abs(log(oe)),
        miscalibrated = (oe < 0.8) | (oe > 1.25),
        brier = brier_score(outcome = rows$death_3y, risk = risks[[strategy]]),
        auc = auc_of(outcome = rows$death_3y, risk = risks[[strategy]])
      )
    }
    cat("lag", lag_years, "|", c_new, "done\n")
  }
  return(bind_rows(result_rows))
}

primary <- run_all_strategies(lag_years = PUBLICATION_LAG_YEARS)
sensitivity <- run_all_strategies(lag_years = 2)
by_cycle <- bind_rows(primary, sensitivity)
write_csv(x = by_cycle, file = file.path(path_tables, "n12_delay_workarounds.csv"))

# Summary over the 3 test cycles (primary measure: mean |log O/E|)
summary_table <- by_cycle |>
  filter(period == "test") |>
  group_by(lag_years, strategy) |>
  summarise(
    mean_abs_log_oe = mean(abs_log_oe),
    min_oe = min(observed_expected),
    max_oe = max(observed_expected),
    cycles_miscalibrated = sum(miscalibrated),
    mean_brier = mean(brier),
    mean_auc = mean(auc),
    .groups = "drop"
  ) |>
  arrange(lag_years, mean_abs_log_oe)
print(as.data.frame(summary_table), digits = 3)
write_csv(x = summary_table, file = file.path(path_tables, "n12_delay_workarounds_summary.csv"))
cat("Training-period US death rate (per 100,000):", round(training_rate, 1), "\n")
cat("Training-period matched rate, ages 20-79 (per 100,000):",
    round(training_rate_of(rate_table = matched_rates), 1), "\n")
write_csv(x = matched_rates, file = file.path(path_tables, "n12_wonder_matched_rates.csv"))

# ---- Figure: matched death rate over time (used on talk slide 3) -----------
# One line: CDC WONDER deaths per 100,000 for ages 20-79, weighted to the
# training sample's age and sex mix. The dashed line marks where the model
# stops learning (end of 2006) and starts being used.
rate_first <- matched_rates |> filter(year == min(year))
rate_2011 <- matched_rates |> filter(year == 2011)
figure_rates <- ggplot(data = matched_rates,
                       mapping = aes(x = year, y = age_adjusted_death_rate)) +
  geom_vline(xintercept = 2006.5, linetype = "dashed", colour = "grey50") +
  annotate(geom = "text", x = 2006.2, y = 1000, label = "model built",
           hjust = 1, size = 4.5, colour = "grey35") +
  annotate(geom = "text", x = 2006.8, y = 1000, label = "model used",
           hjust = 0, size = 4.5, colour = "grey35") +
  geom_line(linewidth = 1.2, colour = "#14213D") +
  geom_point(data = bind_rows(rate_first, rate_2011), size = 3, colour = "#14213D") +
  geom_text(data = bind_rows(rate_first, rate_2011),
            mapping = aes(label = round(x = age_adjusted_death_rate, digits = 0)),
            vjust = -1, size = 4.5, colour = "#14213D") +
  scale_x_continuous(breaks = c(1999, 2003, 2007, 2011, 2016)) +
  scale_y_continuous(limits = c(700, 1020)) +
  labs(x = NULL, y = "Deaths per 100,000 adults, ages 20-79",
       caption = "Source: CDC WONDER, weighted to the age and sex mix of the 1999-2006 sample") +
  theme_minimal(base_size = 15) +
  theme(panel.grid.minor = element_blank(),
        plot.caption = element_text(colour = "grey45", size = 10, hjust = 0))
ggsave(filename = file.path(path_figures, "n12_matched_death_rates.png"),
       plot = figure_rates, width = 8, height = 4.5, dpi = 150)
