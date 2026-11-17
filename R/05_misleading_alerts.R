# =============================================================================
# 05_misleading_alerts.R  (Phases 5-6, RQ3 + RQ4)  -- OUTLINE, fill in together
#
# Goal: for each alert from script 04, decide whether it was
#   (a) a HARMFUL alert   - drift AND a meaningful performance drop, or
#   (b) a MISLEADING alert - drift but performance held up, or the drop is
#                            explained by gas mix / concentration, or
#   (c) a MISSED event    - performance dropped but no alert fired.
# =============================================================================

source(file = here::here("R", "00_setup.R"))
set.seed(seed = MASTER_SEED)

# TODO 1. Define "meaningful performance drop" BEFORE looking at results.
#   e.g. balanced accuracy falls more than X points below the batch-1 CV
#   estimate. Write the rule and the reason for X here.

# TODO 2. Read 03_setupA_metrics.csv and 04_drift_by_batch.csv; label each
#   batch as harmful / misleading / missed / no-alert-no-drop.
#   This becomes Table 3 (monitoring).

# TODO 3. Composition check (RQ3): compare raw vs class-standardized accuracy
#   per batch. A big gap = gas mix explains part of the raw change.

# TODO 4. Concentration check: stratify per-class recall by concentration
#   band (e.g. <= 50 ppmv vs > 50 ppmv) where both bands have enough rows.
#   Report n per cell; skip cells with tiny n.

# TODO 5. (Optional, Figure 6) Controlled composition shifts:
#   resample batch-1 holdout rows to a different gas mix (no sensor change)
#   and check whether KS / domain-AUC alert. They shouldn't need to, if the
#   per-gas feature distributions haven't changed - but label shift alone
#   changes the pooled feature distribution, so they may. Repeat many times
#   to estimate the false-alarm rate.
