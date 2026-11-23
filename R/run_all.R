# =============================================================================
# run_all.R  -- rebuild every output from the raw data, in order.
# (06_final_test.R is left out on purpose: run it by hand, once, at the end.)
# =============================================================================

scripts_in_order <- c(
  "01_load_audit.R",
  "02_eda_pca.R",
  "03_temporal_baseline.R",
  "03b_primary_split.R",
  "03c_model_diagnostics.R",
  "04_drift_monitoring.R",
  "05_misleading_alerts.R",
  "06_final_test.R",           # the locked, one-time final test
  # Exploratory extensions, run after the locked test:
  "07_concentration_check.R",
  "08_retraining.R",
  "09_drift_correction.R",
  "10_confidence.R",
  "11_early_warning.R"         # slowest: about 10-20 minutes on first run
)

for (script_name in scripts_in_order) {
  cat("\n=====", script_name, "=====\n")
  # local = new.env() runs each script in a fresh environment, so leftover
  # objects from one script can't silently affect the next.
  source(file = here::here("R", script_name), local = new.env())
}

# Record package versions for reproducibility.
writeLines(text = capture.output(sessionInfo()),
           con = here::here("outputs", "session_info.txt"))
