# =============================================================================
# 11_early_warning.R  (exploratory extension, run after the locked test)
#
# Question: can we see harmful drift COMING, one batch before accuracy falls
# below the harm cutoff?
#
# Problem: one model (trained on batches 1-6) is followed for only 4 batches,
# too few to measure how early a warning comes. So we use a "rolling origin"
# design, like following a cohort of patients who enter a study at different
# times:
#
#   For each origin t = 1, ..., 8:
#     train      = batches 1..t          (all data up to that point)
#     validation = batch t + 1           (sets this model's harm cutoff:
#                                         its balanced accuracy minus 0.05,
#                                         as in 06)
#     monitored  = batches t + 2 .. 10   (followed forward in time)
#
# That gives 8 model timelines and 36 monitored (model, batch) pairs.
#
# Signals measured at each monitored batch j (higher = more worrying):
#   drift_ratio  median KS D (batch j vs training) divided by the
#                size-matched 95th-percentile no-drift threshold (as in 06).
#                Label-free.
#   conf_drop    mean top predicted probability on the validation batch minus
#                the same on batch j. Label-free.
#   spot_drop    validation balanced accuracy minus spot-check balanced
#                accuracy on batch j (up to 20 labeled rows per gas).
#   trend_gap    harm cutoff minus the accuracy PROJECTED for the next batch,
#                from a straight line through the validation accuracy and
#                every spot-check accuracy so far (accuracy vs month).
#
# Warning rules, fixed before this script was first run:
#   W_drift  drift_ratio > 1           (the drift alarm from 06)
#   W_conf   conf_drop   > 0.05
#   W_spot   spot_drop   > 0.025       (halfway from validation level to harm)
#   W_trend  trend_gap   > 0           (projected to cross the cutoff next batch)
#   W_two    W_drift and W_spot        (two-step style)
#
# Analyses:
#   A. Next-batch prediction. Among pairs where batch j is NOT yet harmful
#      and batch j + 1 is monitored, does a warning at j predict that j + 1
#      is harmful? Sensitivity, specificity, and AUC of each signal.
#   B. Correlation. Across all pairs with a next batch, Spearman correlation
#      between each signal at j and the accuracy drop at j + 1.
#   C. Lead time. For each timeline, the first harmful batch (the "event")
#      and the first warning; months of warning before the event.
#   D. Time to failure. Kaplan-Meier curve of months from the end of
#      training to the first harmful batch (right-censored if none).
#
# Caveats: the 8 timelines reuse the same batches, so pairs are not
# independent; validation batches 4 and 5 are small, so some cutoffs are
# noisy; every result here is exploratory.
#
# Output: outputs/tables/11_early_warning_pairs.csv
#         outputs/tables/11_early_warning_rules.csv
#         outputs/tables/11_early_warning_correlation.csv
#         outputs/tables/11_early_warning_lead_time.csv
#         outputs/figures/11_early_warning_timelines.png
#         outputs/figures/11_time_to_failure.png
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

gas_data <- readRDS(file = file.path(path_processed_data, "gas_sensor.rds"))
gas_levels <- levels(gas_data$gas)

ORIGINS <- 1:8
N_SPOT_DRAWS <- 5        # repeat the random spot-check, since it is noisy
N_NULL_DRAWS <- 30       # draws for the size-matched no-drift threshold
SPOT_PER_GAS <- 20
HARM_MARGIN <- 0.05      # same as 06

month_of <- function(batch_number) {
  return(BATCH_INFO$month_mid[BATCH_INFO$batch == batch_number])
}

cache_dir <- file.path(path_processed_data, "cache_11")
dir.create(path = cache_dir, showWarnings = FALSE)


# ---- 1. Helpers ---------------------------------------------------------------

# Fit the lasso on batches 1..t (same settings as 03b / 06). Fits are saved
# to disk, so re-running the script does not refit.
fit_origin <- function(t) {
  cache_file <- file.path(cache_dir, paste0("lasso_origin_", t, ".rds"))
  if (file.exists(cache_file)) {
    return(readRDS(file = cache_file))
  }
  train_df <- gas_data[gas_data$batch %in% 1:t, ]
  scaler <- fit_scaler(training_x = train_df[, FEATURE_NAMES])
  x_train <- apply_scaler(x = train_df[, FEATURE_NAMES], scaler = scaler)
  # droplevels(): a gas absent from training (none here, but safe) is dropped
  model <- glmnet::cv.glmnet(x = x_train, y = droplevels(train_df$gas),
                             family = "multinomial", alpha = 1, standardize = FALSE,
                             type.measure = "class", nfolds = 5,
                             nlambda = 40, lambda.min.ratio = 0.001)
  fit <- list(model = model, scaler = scaler,
              train_x_raw = as.matrix(train_df[, FEATURE_NAMES]))
  saveRDS(object = fit, file = cache_file)
  cat("  fitted origin", t, "\n")
  return(fit)
}

# Predicted gas and confidence (top probability) for some rows
predict_rows <- function(fit, rows) {
  x_new <- apply_scaler(x = rows[, FEATURE_NAMES], scaler = fit$scaler)
  # Probabilities from the linear scores, computed the stable way: subtract
  # each row's largest score before exp(). type = "response" can overflow to
  # NaN when a reading sits thousands of SDs from the training mean (this
  # happens for one batch 2 row under the batch-1-only model).
  scores <- predict(object = fit$model, newx = x_new,
                    s = "lambda.min", type = "link")[, , 1]
  shifted <- sweep(x = scores, MARGIN = 1, STATS = apply(X = scores, MARGIN = 1, FUN = max), FUN = "-")
  probabilities <- exp(shifted) / rowSums(exp(shifted))
  colnames(probabilities) <- fit$model$glmnet.fit$classnames
  predicted_index <- apply(X = probabilities, MARGIN = 1, FUN = which.max)
  predicted <- factor(x = colnames(probabilities)[predicted_index], levels = gas_levels)
  confidence <- apply(X = probabilities, MARGIN = 1, FUN = max)
  return(list(predicted = predicted, confidence = confidence))
}

balanced_accuracy <- function(truth, predicted) {
  return(compute_metrics(truth = truth, predicted = predicted)$balanced_accuracy)
}

median_ks_d <- function(reference_x, new_x) {
  d_values <- numeric(length = ncol(reference_x))
  for (k in seq_len(ncol(reference_x))) {
    d_values[k] <- ks.test(x = reference_x[, k], y = new_x[, k], exact = FALSE)$statistic
  }
  return(median(d_values))
}

# Size-matched no-drift threshold. A pseudo "new batch" of the same size is
# drawn from the training rows. When the training set is small (origin 1 has
# 445 rows), the pseudo batch is capped at half the training rows.
drift_threshold <- function(fit, new_size) {
  n_train <- nrow(fit$train_x_raw)
  pseudo_size <- min(new_size, floor(n_train / 2))
  null_d <- numeric(length = N_NULL_DRAWS)
  for (s in seq_len(N_NULL_DRAWS)) {
    pseudo_rows <- sample(x = n_train, size = pseudo_size)
    null_d[s] <- median_ks_d(reference_x = fit$train_x_raw[-pseudo_rows, ],
                             new_x = fit$train_x_raw[pseudo_rows, ])
  }
  return(quantile(x = null_d, probs = 0.95))
}

draw_spot_rows <- function(batch_df) {
  spot_rows <- c()
  for (g in unique(as.character(batch_df$gas))) {
    rows_g <- which(as.character(batch_df$gas) == g)
    chosen <- rows_g[sample(x = length(rows_g), size = min(SPOT_PER_GAS, length(rows_g)))]
    spot_rows <- c(spot_rows, chosen)
  }
  return(spot_rows)
}


# ---- 2. Follow each model timeline forward -----------------------------------

# Fit (or load) every model first, then reset the seed, so the spot-check and
# no-drift draws below are the same whether or not the fits came from cache.
fits <- list()
for (t in ORIGINS) {
  fits[[as.character(t)]] <- fit_origin(t = t)
}
set.seed(seed = MASTER_SEED + 11)

pair_rows <- list()

for (t in ORIGINS) {
  fit <- fits[[as.character(t)]]
  v <- t + 1
  validation_df <- gas_data[gas_data$batch == v, ]
  validation_pred <- predict_rows(fit = fit, rows = validation_df)
  validation_accuracy <- balanced_accuracy(truth = validation_df$gas,
                                           predicted = validation_pred$predicted)
  validation_confidence <- mean(validation_pred$confidence)
  cutoff <- validation_accuracy - HARM_MARGIN
  monitored <- (t + 2):10
  if (t + 2 > 10) {
    monitored <- c()
  }

  # Label-free signals and the full-batch truth do not depend on the spot draw
  batch_level <- list()
  for (j in monitored) {
    batch_df <- gas_data[gas_data$batch == j, ]
    pred <- predict_rows(fit = fit, rows = batch_df)
    observed_d <- median_ks_d(reference_x = fit$train_x_raw,
                              new_x = as.matrix(batch_df[, FEATURE_NAMES]))
    batch_level[[as.character(j)]] <- list(
      accuracy = balanced_accuracy(truth = batch_df$gas, predicted = pred$predicted),
      drift_ratio = observed_d / drift_threshold(fit = fit, new_size = nrow(batch_df)),
      conf_drop = validation_confidence - mean(pred$confidence),
      batch_df = batch_df
    )
  }

  for (draw in seq_len(N_SPOT_DRAWS)) {
    trend_months <- month_of(batch_number = v)
    trend_accuracy <- validation_accuracy
    for (j in monitored) {
      info <- batch_level[[as.character(j)]]
      spot_rows <- draw_spot_rows(batch_df = info$batch_df)
      spot_df <- info$batch_df[spot_rows, ]
      spot_accuracy <- balanced_accuracy(truth = spot_df$gas,
                                         predicted = predict_rows(fit = fit, rows = spot_df)$predicted)

      # Straight-line trend through validation + spot-checks so far,
      # projected to the next batch's month (if there is a next batch)
      trend_months <- c(trend_months, month_of(batch_number = j))
      trend_accuracy <- c(trend_accuracy, spot_accuracy)
      projected_next <- NA
      next_accuracy <- NA
      if (j < 10) {
        trend_fit <- lm(formula = accuracy ~ month,
                        data = data.frame(month = trend_months, accuracy = trend_accuracy))
        projected_next <- predict(object = trend_fit,
                                  newdata = data.frame(month = month_of(batch_number = j + 1)))
        if ((j + 1) %in% monitored) {
          next_accuracy <- batch_level[[as.character(j + 1)]]$accuracy
        }
      }

      pair_rows[[length(pair_rows) + 1]] <- data.frame(
        origin = t, validation_batch = v, batch = j, draw = draw,
        months_since_training = month_of(batch_number = j) - month_of(batch_number = t),
        validation_accuracy = validation_accuracy, cutoff = cutoff,
        accuracy = info$accuracy, harmful = info$accuracy < cutoff,
        next_accuracy = next_accuracy, next_harmful = next_accuracy < cutoff,
        drift_ratio = info$drift_ratio, conf_drop = info$conf_drop,
        spot_accuracy = spot_accuracy,
        spot_drop = validation_accuracy - spot_accuracy,
        trend_gap = cutoff - projected_next
      )
    }
  }
  cat("origin", t, "done\n")
}

pairs <- do.call(what = dplyr::bind_rows, args = pair_rows)
pairs$W_drift <- pairs$drift_ratio > 1
pairs$W_conf <- pairs$conf_drop > 0.05
pairs$W_spot <- pairs$spot_drop > 0.025
pairs$W_trend <- pairs$trend_gap > 0
pairs$W_two <- pairs$W_drift & pairs$W_spot
readr::write_csv(x = pairs, file = file.path(path_tables, "11_early_warning_pairs.csv"))

cat("\nPer timeline (draw 1):\n")
print(pairs[pairs$draw == 1, c("origin", "batch", "months_since_training", "cutoff",
                               "accuracy", "harmful", "drift_ratio", "conf_drop",
                               "spot_drop", "trend_gap")], digits = 3)


# ---- 3. A. Does a warning now predict harm at the next batch? ----------------

# AUC = chance that a randomly chosen "next batch harmful" pair has a higher
# signal than a randomly chosen "next batch fine" pair (ties count half).
# This is the Wilcoxon / Mann-Whitney form of the AUC.
auc_of <- function(signal, outcome) {
  positives <- signal[outcome]
  negatives <- signal[!outcome]
  if (length(positives) == 0 || length(negatives) == 0) {
    return(NA)
  }
  wins <- 0
  for (p in positives) {
    wins <- wins + sum(p > negatives) + 0.5 * sum(p == negatives)
  }
  return(wins / (length(positives) * length(negatives)))
}

eligible <- pairs[!pairs$harmful & !is.na(pairs$next_harmful), ]
signals <- c(drift = "drift_ratio", confidence = "conf_drop",
             spot_check = "spot_drop", trend = "trend_gap")
rules <- c(drift = "W_drift", confidence = "W_conf", spot_check = "W_spot",
           trend = "W_trend", two_step = "W_two")

rule_rows <- list()
for (rule_name in names(rules)) {
  for (draw in seq_len(N_SPOT_DRAWS)) {
    e <- eligible[eligible$draw == draw, ]
    warned <- e[[rules[[rule_name]]]]
    auc <- NA
    if (rule_name %in% names(signals)) {
      auc <- auc_of(signal = e[[signals[[rule_name]]]], outcome = e$next_harmful)
    }
    rule_rows[[length(rule_rows) + 1]] <- data.frame(
      rule = rule_name, draw = draw, pairs = nrow(e),
      next_harmful = sum(e$next_harmful),
      sensitivity = sum(warned & e$next_harmful) / sum(e$next_harmful),
      specificity = sum(!warned & !e$next_harmful) / sum(!e$next_harmful),
      auc = auc
    )
  }
}
rule_table <- dplyr::summarise(
  .data = dplyr::group_by(.data = do.call(what = dplyr::bind_rows, args = rule_rows), rule),
  pairs = mean(pairs), next_harmful = mean(next_harmful),
  sensitivity = mean(sensitivity), specificity = mean(specificity),
  auc = mean(auc), .groups = "drop"
)
cat("\nA. Next-batch prediction (pairs not yet harmful; mean of", N_SPOT_DRAWS, "draws):\n")
print(as.data.frame(rule_table), digits = 3)
readr::write_csv(x = rule_table, file = file.path(path_tables, "11_early_warning_rules.csv"))


# ---- 4. B. Signal now vs accuracy drop at the next batch ---------------------

with_next <- pairs[!is.na(pairs$next_accuracy), ]
with_next$next_drop <- with_next$validation_accuracy - with_next$next_accuracy
correlation_rows <- list()
for (signal_name in names(signals)) {
  rho_by_draw <- numeric(length = N_SPOT_DRAWS)
  for (draw in seq_len(N_SPOT_DRAWS)) {
    w <- with_next[with_next$draw == draw, ]
    rho_by_draw[draw] <- cor(x = w[[signals[[signal_name]]]], y = w$next_drop,
                             method = "spearman")
  }
  correlation_rows[[length(correlation_rows) + 1]] <- data.frame(
    signal = signal_name, pairs = nrow(with_next) / N_SPOT_DRAWS,
    spearman_rho = mean(rho_by_draw)
  )
}
correlation_table <- do.call(what = dplyr::bind_rows, args = correlation_rows)
cat("\nB. Spearman correlation, signal at j vs accuracy drop at j + 1:\n")
print(correlation_table, digits = 3)
readr::write_csv(x = correlation_table, file = file.path(path_tables, "11_early_warning_correlation.csv"))


# ---- 5. C. Lead time per timeline --------------------------------------------
# event = first monitored batch below the cutoff. A warning is "early" if it
# fires at a batch BEFORE the event. Lead time = months between them.

lead_rows <- list()
for (t in unique(pairs$origin)) {
  for (draw in seq_len(N_SPOT_DRAWS)) {
    timeline <- pairs[pairs$origin == t & pairs$draw == draw, ]
    timeline <- timeline[order(timeline$batch), ]
    harmful_batches <- timeline$batch[timeline$harmful]
    event_batch <- ifelse(test = length(harmful_batches) > 0, yes = min(harmful_batches), no = NA)
    for (rule_name in names(rules)) {
      # %in% TRUE treats NA (no next batch to project to) as "no warning"
      warned_batches <- timeline$batch[timeline[[rules[[rule_name]]]] %in% TRUE]
      first_warning <- ifelse(test = length(warned_batches) > 0, yes = min(warned_batches), no = NA)
      early <- !is.na(event_batch) && !is.na(first_warning) && first_warning < event_batch
      lead_rows[[length(lead_rows) + 1]] <- data.frame(
        origin = t, draw = draw, rule = rule_name,
        event_batch = event_batch, first_warning = first_warning,
        could_be_early = !is.na(event_batch) && event_batch > min(timeline$batch),
        early = early,
        lead_months = ifelse(test = early,
                             yes = month_of(batch_number = event_batch) - month_of(batch_number = first_warning),
                             no = NA),
        false_warning_before_any_harm = is.na(event_batch) & !is.na(first_warning)
      )
    }
  }
}
lead_table <- do.call(what = dplyr::bind_rows, args = lead_rows)
readr::write_csv(x = lead_table, file = file.path(path_tables, "11_early_warning_lead_time.csv"))

lead_summary <- dplyr::summarise(
  .data = dplyr::group_by(.data = lead_table[lead_table$could_be_early, ], rule),
  timelines = dplyr::n() / N_SPOT_DRAWS,
  share_warned_early = mean(early),
  median_lead_months = median(lead_months, na.rm = TRUE),
  .groups = "drop"
)
cat("\nC. Lead time (timelines whose event is not the first monitored batch):\n")
print(as.data.frame(lead_summary), digits = 3)

event_by_origin <- lead_table[lead_table$draw == 1 & lead_table$rule == "drift",
                              c("origin", "event_batch", "could_be_early")]
print(event_by_origin)


# ---- 6. D. Time to failure (Kaplan-Meier) -------------------------------------
# Time = months from the end of training to the first harmful batch.
# A timeline with no harmful batch is censored at its last monitored batch.

survival_rows <- list()
for (t in unique(pairs$origin)) {
  timeline <- pairs[pairs$origin == t & pairs$draw == 1, ]
  timeline <- timeline[order(timeline$batch), ]
  if (any(timeline$harmful)) {
    first_harm <- timeline[timeline$harmful, ][1, ]
    survival_rows[[length(survival_rows) + 1]] <- data.frame(
      origin = t, months = first_harm$months_since_training, failed = 1)
  } else {
    survival_rows[[length(survival_rows) + 1]] <- data.frame(
      origin = t, months = max(timeline$months_since_training), failed = 0)
  }
}
survival_df <- do.call(what = dplyr::bind_rows, args = survival_rows)
print(survival_df)
km_fit <- survival::survfit(formula = survival::Surv(time = months, event = failed) ~ 1,
                            data = survival_df)
print(summary(object = km_fit))

km_df <- data.frame(months = c(0, km_fit$time), still_reliable = c(1, km_fit$surv))
# Place each censoring mark ON the curve: the survival level at that time
censored_df <- survival_df[survival_df$failed == 0, ]
censored_df$still_reliable <- summary(object = km_fit, times = censored_df$months)$surv
figure_km <- ggplot2::ggplot(data = km_df, mapping = ggplot2::aes(x = months, y = still_reliable)) +
  ggplot2::geom_step(linewidth = 1, colour = "#2F6F8F") +
  ggplot2::geom_point(data = censored_df,
                      mapping = ggplot2::aes(x = months, y = still_reliable), shape = 3, size = 4) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(title = "How long does a model stay reliable? (8 model timelines)",
                subtitle = "Kaplan-Meier: share of models not yet below their harm cutoff; + marks censored timelines",
                x = "Months since end of training", y = "Share still reliable") +
  ggplot2::theme_minimal()
ggplot2::ggsave(filename = file.path(path_figures, "11_time_to_failure.png"),
                plot = figure_km, width = 8, height = 5, dpi = 150)


# ---- 7. Figure: each timeline, accuracy and warnings --------------------------

draw_one <- pairs[pairs$draw == 1, ]
draw_one$month <- draw_one$months_since_training + sapply(X = draw_one$origin, FUN = month_of)
draw_one$timeline <- factor(x = paste0("Trained on 1-", draw_one$origin),
                            levels = paste0("Trained on 1-", ORIGINS))
warning_points <- tidyr::pivot_longer(
  data = draw_one[, c("timeline", "month", "W_drift", "W_spot", "W_trend")],
  cols = c("W_drift", "W_spot", "W_trend"), names_to = "warning", values_to = "fired")
# %in% TRUE drops the NA rows (no trend projection after the last batch)
warning_points <- warning_points[warning_points$fired %in% TRUE, ]
warning_points$y <- c(W_drift = 0.08, W_spot = 0.16, W_trend = 0.24)[warning_points$warning]
warning_points$warning <- factor(x = warning_points$warning,
                                 levels = c("W_drift", "W_spot", "W_trend"),
                                 labels = c("Drift alarm", "Spot-check slipping", "Trend crosses cutoff"))

figure_timelines <- ggplot2::ggplot(data = draw_one, mapping = ggplot2::aes(x = month, y = accuracy)) +
  ggplot2::geom_hline(mapping = ggplot2::aes(yintercept = cutoff), linetype = "dashed", colour = "grey40") +
  ggplot2::geom_line(linewidth = 0.9, colour = "#14213D") +
  ggplot2::geom_point(mapping = ggplot2::aes(colour = harmful), size = 2.2) +
  ggplot2::geom_point(data = warning_points,
                      mapping = ggplot2::aes(x = month, y = y, shape = warning), size = 2) +
  ggplot2::scale_colour_manual(values = c(`FALSE` = "#2F6F8F", `TRUE` = "#B04A25"),
                               labels = c("Above cutoff", "Harmful"), name = NULL) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::facet_wrap(facets = ggplot2::vars(timeline), ncol = 4) +
  ggplot2::labs(title = "Eight model timelines: accuracy, harm and warnings (spot-check draw 1)",
                subtitle = "Dashed line = each model's harm cutoff; symbols at the bottom = warnings fired at that batch",
                x = "Month", y = "Balanced accuracy", shape = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(filename = file.path(path_figures, "11_early_warning_timelines.png"),
                plot = figure_timelines, width = 11, height = 6, dpi = 150)
