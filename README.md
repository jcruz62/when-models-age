# When Models Age

**Does a blood-test death-risk model still work years later, and can we tell when it stops working?**

PHB 227 (Statistical Learning & Multivariate Analysis), UC San Diego, Fall 2026 · Jade Cruz and Yiyi (Chloe)

---

## The question

Detecting that data has changed is not the same as showing that a prediction model has become less accurate.

> **Main research question:** Can statistical monitoring distinguish input changes that genuinely harm a clinical risk model from changes that produce misleading drift alerts?

| ID | Hypothesis |
|---|---|
| H1 | A model trained on 1999–2006 discriminates (AUC) and calibrates (observed/expected deaths) worse in later cycles. |
| H2 | A label-free drift alarm on the blood tests fires in cycles where the model still performs well. |
| H3 | Changes in who was sampled and in how labs measured explain part of any performance change. |
| H4 | Checking the model's own predicted risks gives fewer false alarms than checking its inputs. |
| Exploratory | Which fixes restore performance; how long a model stays reliable (time to failure). |

## Data

[NHANES](https://wwwn.cdc.gov/nchs/nhanes/) (CDC/NCHS), 9 two-year cycles from 1999–2000 to 2015–2016, linked to the [NCHS 2019 public-use Linked Mortality Files](https://www.cdc.gov/nchs/data-linkage/mortality-public.htm) (deaths through Dec 31, 2019).

- **Sample:** 39,364 examined adults aged 20–79 with all 43 blood tests; 900 deaths within 3 years (2.3%).
- **Outcome:** death within 36 months of the exam.
- **Predictors:** age, sex and 43 routine blood tests (23 chemistry, 20 blood count), in SI units; 16 skewed tests log-transformed.
- **Known changes:** the 2011–12 Asian American oversample, lab analyzer changes across cycles, and CRP (missing 2011–2014, back in 2015–16 in different units).

The raw data is **not** stored in this repo. `R/n01_download_nhanes.R` downloads it from cdc.gov (see [`data/raw/README.md`](data/raw/README.md)).

## Evaluation design

| Purpose | Cycles | Adults (deaths) | Rule |
|---|---|---|---|
| Train | 1999–2006 | 15,160 (369) | Fit transforms, scaling, models and alarm thresholds; CV only |
| Validate | 2007–2010 | 10,075 (230) | Choose the model (lasso) and the harm cutoff (AUC 0.820) |
| Final test | 2011–2016 | 14,129 (301) | **Locked**: scored once, after the choices were committed in `n04_final_test.R` |

- **Harmful:** lasso AUC more than 0.05 below its validation mean. **Miscalibrated:** observed/expected deaths outside 0.8–1.25.
- **Input alarm:** median KS D across the 43 blood tests, against a size-matched 95th-percentile no-drift threshold.
- **Output check:** KS test on the lasso's predicted risks. **Two-step alert:** both fire. (Deaths take 3 years to observe, so a labeled spot-check isn't possible.)

## Main results

| | Sensitivity (2 failed cycles) | Specificity (3 fine cycles) |
|---|---|---|
| Input alarm | 2/2 | **0/3** |
| Two-step alert | 2/2 | **2/3** |

- Lasso test AUC 0.82–0.86; 2011–12 was miscalibrated (O/E 0.79) and 2013–14 fell just below the harm cutoff.
- The blood-test alarm fired every cycle; checking the model's own risk scores cut false alarms from 3 to 1.
- Lab shifts (e.g. RDW) explained part of the calibration drift; re-weighting to the training sample mix barely changed anything.
- Best fixes: retraining on all previous cycles or recalibrating the intercept. Kaplan–Meier: 86% of models still reliable at 4 years, 51% at 6.

### Fixing calibration in time (exploratory, after the locked test)

Deaths take 3 years to observe, so a fix based on the model's own outcomes arrives about two cycles late. `n12` and `n13` compare ways to correct the model's intercept using only information available when each new cycle starts (plan written first: `report/delay_workarounds_plan.md`). Mean |log(observed/expected)| over the 3 test cycles, where lower is better:

| Strategy | Error | Test cycles outside 0.8–1.25 |
|---|---|---|
| Frozen model | 0.145 | 1 |
| Wait for full 3-year follow-up | 0.117 | 1 |
| Partial follow-up (Poisson, person-time) | 0.099 | 0 |
| CDC age-adjusted death rates, all ages | 0.074 | 0 |
| CDC WONDER rates, ages 20–79, age/sex-matched (sensitivity) | **0.059** | 0 |

- Waiting for full follow-up made 2011–12 worse: the only fully observed cycle (2007–08) showed under-prediction, so the fix pushed the wrong way.
- A 1-year outcome was too noisy (about 28 deaths per cycle). Label-free (confidence-based) estimation cannot detect calibration drift by construction.
- Intercept fixes leave AUC unchanged. With 3 test cycles, these results are descriptive.

Every number comes from `outputs/tables/`.

## Repo structure

```
when-models-age/
├── R/
│   ├── 00_setup.R               # packages, paths, seed
│   ├── utils.R                  # training-only scaler
│   ├── n00_nhanes_setup.R       # predictors, cycle split, model fitting, metrics, drift helpers
│   ├── n01_download_nhanes.R    # download 9 cycles + mortality files from cdc.gov
│   ├── n02_build_nhanes.R       # build the cohort and the 3-year death outcome
│   ├── n03_train_validate.R     # training CV, validation, label-free drift checks, PCA
│   ├── n04_final_test.R         # LOCKED final test + monitoring (H1, H2, H4)
│   ├── n05_explain.R            # H3: re-weighting, lab-shift correction, standardization, score shift
│   ├── n06_crp_case.R           # CRP unit-change case study
│   ├── n07_fixes.R              # lab correction, recalibration, retraining
│   ├── n08_early_warning.R      # rolling-origin time to failure, Kaplan–Meier
│   ├── n09_figures.R            # sample-mix figure
│   ├── n10_course_methods.R     # ROC, confusion matrix, bootstrap, ridge/LDA/KNN, tree, PCA, k-means
│   ├── n11_app_bundle.R         # saves the model used by the Shiny app
│   ├── n12_delay_workarounds.R  # partial follow-up and CDC death-rate recalibration
│   ├── n13_other_workarounds.R  # 1-year outcome; label-free performance estimation
│   ├── n14_diagrams.R           # CONSORT sample flow and design workflow (ggplot2)
│   └── run_all.R                # runs n01–n14 in order and saves sessionInfo()
├── app/
│   └── app.R                    # interactive Shiny app
├── data/
│   ├── raw/                     # downloaded NHANES files (git-ignored)
│   ├── external/                # CDC death rates used by n12-n13 (small, tracked)
│   └── processed/               # .rds files made by the scripts (git-ignored)
├── outputs/
│   ├── figures/
│   └── tables/
├── report/
│   ├── when_models_age_report.md    # draft report (Markdown, figures linked from outputs/)
│   ├── when_models_age_report.docx  # same draft, figures embedded
│   ├── figures/                     # sample-flow and workflow diagrams
│   └── delay_workarounds_plan.md    # n12-n13 analysis plan, written before results
└── python/                      # planned Python port (after the course)
```

## How to run

1. Install R (version 4.3 or later) and RStudio.
2. Clone this repo and open `when-models-age.Rproj`.
3. Run everything in order:
   ```r
   source("R/run_all.R")
   ```
   The first run installs any missing packages and downloads about 100 MB from cdc.gov. The whole pipeline takes about 50 minutes; `n08` is the slowest. When it finishes, package versions are saved to `outputs/session_info.txt`.
4. To resume after a failure without redoing earlier scripts, set `start_from` first:
   ```r
   start_from <- "n06_crp_case.R"
   source("R/run_all.R")
   ```

### Reproducibility check (Nov 28, 2026)

A full rerun of `run_all.R` reproduced every lasso result exactly (n03-n13). Random-forest AUCs moved by up to 0.01 and the size-matched drift thresholds in the 4th decimal (both rely on random draws); no conclusion or alarm changed. The rerun also fixed `n06`, which now sources `n00_nhanes_setup.R` with `local = TRUE` so the helpers see the CRP-augmented predictor list when run through `run_all.R`.

## Interactive app

`app/app.R` is an R Shiny app for exploring the results. After the pipeline has run (it needs `outputs/tables/` and `data/processed/app_bundle.rds` from `n11`), open it with:

```r
shiny::runApp(appDir = "app")
```

| Tab | What it shows |
|---|---|
| Timeline | AUC and observed/expected deaths by cycle, for each model |
| Alarms | Each alarm rule as a diagnostic test of model failure (confusion matrix) |
| Why | Which blood tests shifted, how that moved predicted risk, and the sample mix |
| Fixes | Observed/expected and AUC after recalibration, retraining or lab correction |
| Time to failure | Kaplan–Meier curve of how long models stay reliable |
| Try it | Add a measurement error to any blood test and watch AUC, O/E and both alarms react |

## Methods (PHB 227 tie-ins)

| Method | Chapter | Used for |
|---|---|---|
| Logistic regression, LDA | 4 | Baseline risk models |
| ROC/AUC, confusion matrix | 4 | Discrimination; screening at the top 10% of risk |
| KNN | 2, 4 | Distance-based model (k chosen by CV) |
| Cross-validation, bootstrap | 5 | Tuning; random vs leave-one-cycle-out CV; AUC CIs |
| Lasso and ridge logistic regression | 6 | Primary model and comparator |
| Decision tree, random forest | 8 | Nonlinear models; variable importance |
| PCA, k-means | 10 | Structure of the blood tests; drift in patient clusters |
| KS test, size-matched thresholds | — | Label-free drift alarms |
| Logistic recalibration, Kaplan–Meier | — | Fixes; time to model failure |

## Citations

- National Center for Health Statistics. National Health and Nutrition Examination Survey, 1999–2016. Hyattsville, MD: CDC.
- National Center for Health Statistics. 2019 Public-Use Linked Mortality Files. Hyattsville, MD: CDC.
- National Center for Health Statistics. Death rates and life expectancy at birth (data.cdc.gov, dataset w9j2-ggv5).
- Centers for Disease Control and Prevention, National Center for Health Statistics. Underlying Cause of Death 1999-2020 on CDC WONDER Online Database, released 2021. Data are from the Multiple Cause of Death Files, 1999-2020, as compiled from data provided by the 57 vital statistics jurisdictions through the Vital Statistics Cooperative Program. Accessed at http://wonder.cdc.gov/ucd-icd10.html on Nov 27, 2026.
