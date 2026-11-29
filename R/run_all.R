# =============================================================================
# run_all.R  -- rebuild every NHANES output from the raw data, in order.
# n04_final_test.R is the locked, one-time final test. It is in the list so the
# pipeline reproduces, but its choices were committed before it was first run.
# Total run time is about 50 minutes; n01 downloads about 100 MB from cdc.gov.
# =============================================================================

scripts_in_order <- c(
  "n01_download_nhanes.R",   # download 9 NHANES cycles + 2019 mortality files
  "n02_build_nhanes.R",      # build the cohort and the 3-year death outcome
  "n03_train_validate.R",    # training CV, validation, label-free drift checks
  "n04_final_test.R",        # the locked final test + monitoring
  # Exploratory extensions, run after the locked test:
  "n05_explain.R",           # sample-mix re-weighting, lab shifts, score shift
  "n06_crp_case.R",          # CRP unit-change case study
  "n07_fixes.R",             # lab correction, recalibration, retraining
  "n08_early_warning.R",     # rolling-origin time to failure (slowest)
  "n09_figures.R",           # sample-mix figure
  "n10_course_methods.R",    # course-method diagnostics (ROC, PCA, k-means...)
  "n11_app_bundle.R",        # saves the model the Shiny app's "Try it" tab uses
  "n12_delay_workarounds.R", # partial follow-up and CDC death-rate recalibration
  "n13_other_workarounds.R", # 1-year outcome; label-free performance estimation
  "n14_diagrams.R"           # participant flow (STROBE) and design workflow diagrams
)

# ---- Resume option ----------------------------------------------------------
# To pick up after a failure without redoing earlier scripts, set start_from in
# the console before sourcing this file, e.g.
#   start_from <- "n06_crp_case.R"
#   source(file = here::here("R", "run_all.R"))
# If start_from is not set, the full pipeline runs from n01.
if (!exists(x = "start_from")) {
  start_from <- scripts_in_order[1]
}
start_position <- match(x = start_from, table = scripts_in_order)
if (is.na(start_position)) {
  stop("start_from must be one of: ", paste(scripts_in_order, collapse = ", "))
}
scripts_to_run <- scripts_in_order[start_position:length(scripts_in_order)]

for (script_name in scripts_to_run) {
  cat("\n=====", script_name, "=====\n")
  # local = new.env() runs each script in a fresh environment, so leftover
  # objects from one script can't silently affect the next.
  source(file = here::here("R", script_name), local = new.env())
}

# Record package versions for reproducibility.
writeLines(text = capture.output(sessionInfo()),
           con = here::here("outputs", "session_info.txt"))
