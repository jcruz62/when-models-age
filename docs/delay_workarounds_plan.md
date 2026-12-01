# Delay workarounds: analysis plan

*Written before any results for these methods existed. Exploratory extension, run after the locked test.*

## Question

Deaths take 3 years to observe, so a calibration fix based on the model's own outcomes arrives about two cycles late. Can we correct the model's calibration **sooner**, using information that really is available when each new cycle starts?

## Timing rules (no future information)

- Each person's exam date is set to the middle of their cycle (Jan 1 of the cycle's second year; public NHANES gives only a 6-month exam window).
- A cycle is scored at the **start** of its first year (2011-12 is scored on Jan 1, 2011).
- Only people from **after** the training years (2007-08 onward) are used to update. The lasso was fitted on 1999-2006, so those people would make it look better than it is.
- Published death rates are assumed to be available **3 years** after the year they describe (primary), or 2 years (sensitivity).

## Strategies compared (all keep the lasso's coefficients; only the intercept moves)

| Strategy | Information used at scoring time |
|---|---|
| **frozen** | Nothing; the 1999-2006 lasso as is |
| **full_followup** | People with the full 36 months of follow-up observed. Equals intercept recalibration with realistic delay |
| **partial_followup** | Everyone examined before scoring time, each with whatever follow-up (up to 36 months) is observed by then |
| **death_rate_latest** | CDC US age-adjusted death rates: mean of the 2 latest published years vs the training-period rate |
| **death_rate_trend** | Same CDC rates: log-linear trend from 1999 to the latest published year, extrapolated to the new cycle's 3-year outcome window |

### How each one works

- **full_followup and partial_followup** fit a Poisson model `deaths ~ 1 + offset(log(expected hazard))`. Each person's expected cumulative hazard is `-log(1 - p) * months_observed / 36`, where `p` is the lasso's 3-year risk; this assumes a constant hazard over the 3 years. The fitted factor `k = exp(intercept)` scales the hazard: new risk `= 1 - (1 - p)^k`.
- **death_rate methods** shift the log-odds by `log(target rate / training rate)`. The training rate is the mean CDC rate over the training cycles' 3-year outcome windows (2000-2008). With about 2% deaths, odds ratios and rate ratios are nearly equal.

## Measures

- **Primary:** mean |log(observed/expected deaths)| across the 3 test cycles (2011-12, 2013-14, 2015-16). 0 = perfect calibration.
- **Secondary:** observed/expected per cycle with bootstrap 95% CIs (1,000 resamples of people), number of test cycles with observed/expected outside 0.8-1.25, Brier score, AUC.
- AUC cannot change: every strategy keeps the ranking of people.
- Validation cycles (2007-08, 2009-10) are also reported, as a check only. Nothing is tuned.

## Interpretation rules

- A strategy "helps" if its primary measure is lower than **both** frozen and full_followup.
- With 3 test cycles, results are descriptive. No significance tests.
- All strategies are reported, including ones that do worse.

## Known limitations (stated in advance)

- National age-adjusted death rates cover all ages and the whole US, not the NHANES sample aged 20-79.
- The constant-hazard assumption for partial follow-up is approximate.
- Exam dates within a cycle are approximated by the cycle midpoint.

## Addendum (added after the primary results)

**Sensitivity analysis: age-matched death rates.** The primary death-rate methods use national age-adjusted rates for all ages. After seeing the primary results, we added `wonder_latest` and `wonder_trend`. They use CDC WONDER deaths and population by year, 5-year age group and sex, restricted to ages 20-79 and weighted to the training sample's age and sex mix. The timing rules and formulas are otherwise identical. This analysis was not pre-specified and is reported as a sensitivity check only.

Data source: Centers for Disease Control and Prevention, National Center for Health Statistics. Underlying Cause of Death 1999-2020 on CDC WONDER Online Database, released 2021. Data are from the Multiple Cause of Death Files, 1999-2020, as compiled from data provided by the 57 vital statistics jurisdictions through the Vital Statistics Cooperative Program. Accessed at http://wonder.cdc.gov/ucd-icd10.html (national data via the WONDER API, Nov 27, 2026).

## Addendum 2: other workarounds (planned before running)

**A. Shorter outcome (1 year).** Each cycle is scored about 12 months after the previous cycle's exams. So a 2-year outcome gains nothing over 3 years under our timing rules: the previous cycle still isn't fully observed. Only a 1-year outcome lets the previous cycle's results be used. We refit the same lasso on 1999-2006 with death within 12 months as the outcome. Then we compare frozen, full_followup (12 months observed) and wonder_latest on the test cycles. With about a third as many deaths, the estimates are expected to be noisier. Because this changes the outcome, it answers a different question ("predict 1-year death") and is reported as exploratory.

**B. Label-free performance estimation (confidence-based, as in NannyML CBPE).** For each later cycle, we estimate the AUC and the expected number of deaths from the model's own predicted risks, assuming they are calibrated. Then we compare them with the real values. Prediction: the estimated observed/expected is 1 by construction, so this method cannot see calibration drift; the estimated AUC may or may not track the real AUC.

Same primary measure as above for A (mean |log O/E| over test cycles). B is descriptive.
