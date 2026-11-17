# =============================================================================
# utils.R
# Helper functions used by more than one script.
#   1. read_batch_file()        - parse one UCI .dat file
#   2. fit_scaler() / apply_scaler() - training-only standardization
#   3. classification metrics   - accuracy, balanced accuracy, macro-F1,
#                                 per-class recall, class-standardized accuracy
#   4. bootstrap_ci()           - percentile bootstrap CI for any metric
# =============================================================================


# ---- 1. Reading one batch file ----------------------------------------------
# Each line of a .dat file looks like:
#   1;10.000000 1:15596.16 2:1.868 ... 128:-2.65
# meaning: gas code ; concentration (ppmv), then feature_index:value pairs.

read_batch_file <- function(file_path, batch_number) {

  # readLines() returns a character vector, one element per line of the file.
  raw_lines <- readLines(con = file_path)

  # Drop blank lines (some files end with an empty line).
  raw_lines <- raw_lines[nchar(raw_lines) > 0]

  n_rows <- length(raw_lines)

  # Pre-allocate storage. Filling a pre-made matrix is much faster than
  # growing a data frame row by row.
  feature_matrix <- matrix(data = NA_real_, nrow = n_rows, ncol = 128)
  gas_code       <- integer(length = n_rows)
  concentration  <- numeric(length = n_rows)

  for (i in seq_len(n_rows)) {
    # strsplit() splits a string on a pattern; [[1]] pulls out the pieces.
    # "\\s+" means "one or more spaces".
    pieces <- strsplit(x = trimws(raw_lines[i]), split = "\\s+")[[1]]

    # pieces[1] is "label;concentration"
    label_and_conc <- strsplit(x = pieces[1], split = ";")[[1]]
    gas_code[i]      <- as.integer(label_and_conc[1])
    concentration[i] <- as.numeric(label_and_conc[2])

    # pieces[-1] are the "index:value" pairs
    for (pair in pieces[-1]) {
      index_and_value <- strsplit(x = pair, split = ":")[[1]]
      column_index    <- as.integer(index_and_value[1])
      feature_matrix[i, column_index] <- as.numeric(index_and_value[2])
    }
  }

  colnames(feature_matrix) <- FEATURE_NAMES

  batch_df <- data.frame(
    batch         = batch_number,
    gas_code      = gas_code,
    gas           = factor(x = GAS_LABELS[as.character(gas_code)],
                           levels = GAS_LABELS),
    concentration = concentration,
    feature_matrix
  )

  return(batch_df)
}


# ---- 2. Training-only standardization ---------------------------------------
# z = (x - mean_train) / sd_train
# The mean and SD come ONLY from the training rows. Using test rows here
# would leak future information into the model (data leakage).

fit_scaler <- function(training_x) {
  column_means <- apply(X = training_x, MARGIN = 2, FUN = mean)
  column_sds   <- apply(X = training_x, MARGIN = 2, FUN = sd)

  # Guard: a constant column has SD 0, and dividing by 0 gives Inf.
  # Setting its SD to 1 leaves the centred column at 0.
  column_sds[column_sds == 0] <- 1

  scaler <- list(means = column_means, sds = column_sds)
  return(scaler)
}

apply_scaler <- function(x, scaler) {
  # sweep() subtracts / divides column by column.
  # MARGIN = 2 means "apply STATS to each column".
  centred <- sweep(x = as.matrix(x), MARGIN = 2, STATS = scaler$means, FUN = "-")
  scaled  <- sweep(x = centred,      MARGIN = 2, STATS = scaler$sds,   FUN = "/")
  return(scaled)
}


# ---- 3. Classification metrics ----------------------------------------------
# truth and predicted are factors with the same levels (the six gases).
#
# IMPORTANT: some gases are missing from some batches (toluene in 3-5).
# Recall for an absent gas is undefined (0 / 0), so balanced accuracy and
# macro-F1 average over the gases PRESENT in the test batch. The function
# also returns how many gases were present, so the report can state coverage.

compute_metrics <- function(truth, predicted) {

  gas_levels <- levels(truth)

  # Confusion table: rows = true gas, columns = predicted gas.
  confusion <- table(truth = truth, predicted = predicted)

  per_class <- data.frame(gas = gas_levels, n_true = NA, recall = NA,
                          precision = NA, f1 = NA)

  for (k in seq_along(gas_levels)) {
    gas_k <- gas_levels[k]

    true_positives  <- confusion[gas_k, gas_k]
    n_true_k        <- sum(confusion[gas_k, ])   # row total: truly gas k
    n_predicted_k   <- sum(confusion[, gas_k])   # column total: predicted gas k

    per_class$n_true[k] <- n_true_k

    if (n_true_k > 0) {
      per_class$recall[k] <- true_positives / n_true_k
    }
    if (n_predicted_k > 0) {
      per_class$precision[k] <- true_positives / n_predicted_k
    } else if (n_true_k > 0) {
      # Gas is present but never predicted: precision is 0 by convention.
      per_class$precision[k] <- 0
    }

    recall_k    <- per_class$recall[k]
    precision_k <- per_class$precision[k]
    if (!is.na(recall_k) && !is.na(precision_k)) {
      if (recall_k + precision_k > 0) {
        per_class$f1[k] <- 2 * precision_k * recall_k / (precision_k + recall_k)
      } else {
        per_class$f1[k] <- 0
      }
    }
  }

  present <- per_class$n_true > 0

  summary_metrics <- list(
    accuracy          = mean(truth == predicted),
    balanced_accuracy = mean(per_class$recall[present]),
    macro_f1          = mean(per_class$f1[present]),
    n_classes_present = sum(present),
    n                 = length(truth),
    per_class         = per_class,
    confusion         = confusion
  )
  return(summary_metrics)
}


# Class-standardized accuracy (reference doc, Section 9):
#   A_std = sum over gases g of  w_g * recall_g
# The weights w_g are a FIXED reference mix (e.g. the training-set gas mix),
# so every batch is scored as if it had the same gas composition.
# Gases absent from the test batch are dropped and the remaining weights are
# rescaled to sum to 1. Report this alongside raw accuracy: if raw accuracy
# falls but standardized accuracy does not, the gas mix (label shift) is
# driving the drop, not the sensors.

class_standardized_accuracy <- function(per_class_table, reference_weights) {
  # reference_weights: named numeric vector, names = gas, sums to 1.
  present <- !is.na(per_class_table$recall)
  gases   <- per_class_table$gas[present]
  recalls <- per_class_table$recall[present]

  weights <- reference_weights[gases]
  weights <- weights / sum(weights)

  standardized <- sum(weights * recalls)
  return(standardized)
}


# ---- 4. Bootstrap confidence interval ---------------------------------------
# Resample test rows with replacement, recompute the metric, and take the
# 2.5th and 97.5th percentiles. Caveat: rows within a batch share lab
# conditions, so this CI is probably too narrow. Mention it in the report.

bootstrap_ci <- function(truth, predicted, metric_name, n_boot = 500,
                         conf_level = 0.95) {
  n <- length(truth)
  boot_values <- numeric(length = n_boot)

  for (b in seq_len(n_boot)) {
    resampled_rows <- sample(x = seq_len(n), size = n, replace = TRUE)
    boot_metrics   <- compute_metrics(truth = truth[resampled_rows],
                                      predicted = predicted[resampled_rows])
    boot_values[b] <- boot_metrics[[metric_name]]
  }

  alpha  <- 1 - conf_level
  limits <- quantile(x = boot_values, probs = c(alpha / 2, 1 - alpha / 2),
                     na.rm = TRUE)
  return(c(lower = unname(limits[1]), upper = unname(limits[2])))
}
