# =============================================================================
# 06_final_test.R  -- run ONCE, at the very end
#
# Primary split: train batches 1-6, validate 7-8, test 9-10 (see 00_setup.R).
# Only run this after the model, hyperparameter grid, metrics, and alert
# thresholds are frozen using batches 1-8. Whatever it shows goes in the
# report, good or bad. Re-tuning after seeing these numbers = leakage.
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

# TODO 1. Fit the frozen model(s) on TRAIN_BATCHES (training-only scaling).
# TODO 2. Evaluate on TEST_BATCHES: balanced accuracy (bootstrap CI),
#         macro-F1, per-class recall, confusion matrix.
# TODO 3. Apply the frozen alert rules to TEST_BATCHES and record alerts.
# TODO 4. Save to outputs/tables/06_final_test_*.csv.

# Optional RQ5 extension (retraining: never / scheduled / on-alert) also
# belongs at this stage, using only information available at each time point.
