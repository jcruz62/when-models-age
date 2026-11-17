# =============================================================================
# run_all.R  -- rebuild every output from the raw data, in order.
# (06_final_test.R is left out on purpose: run it by hand, once, at the end.)
# =============================================================================

scripts_in_order <- c(
  "01_load_audit.R",
  "02_eda_pca.R",
  "03_temporal_baseline.R",
  "04_drift_monitoring.R"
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
