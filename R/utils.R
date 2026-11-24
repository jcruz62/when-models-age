# =============================================================================
# utils.R
# Helper functions used by more than one script.
#   fit_scaler() / apply_scaler() - training-only standardization
# =============================================================================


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

