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
│   └── run_all.R                # runs n01–n11 in order and saves sessionInfo()
├── app/
│   └── app.R                    # interactive Shiny app
├── data/
│   ├── raw/                     # downloaded NHANES files (git-ignored)
│   └── processed/               # .rds files made by the scripts (git-ignored)
├── outputs/
│   ├── figures/
│   └── tables/
├── report/                      # course report notes
└── python/                      # planned Python port (after the course)
```

## How to run

1. Install R (version 4.3 or later) and RStudio.
2. Clone this repo and open `when-models-age.Rproj`.
3. Run everything in order:
   ```r
   source("R/run_all.R")
   ```
   The first run installs any missing packages and downloads about 100 MB from cdc.gov. The whole pipeline takes about 50 minutes; `n08` is the slowest.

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
