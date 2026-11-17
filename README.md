# When Models Age

**Detecting misleading drift alerts and evaluating machine learning reliability over time**

PHB 227 (Statistical Learning & Multivariate Analysis), UC San Diego, Fall 2026 · Jade Cruz

---

## The question

Detecting that data has changed is not the same as showing that a model has become less accurate.

> **Main research question:** Can statistical monitoring methods tell apart changes that really hurt model performance from changes that only set off misleading drift alerts?

| ID | Question |
|---|---|
| RQ1 | How does classification performance change across chronological batches? |
| RQ2 | How often do drift indicators alert without a meaningful drop in performance? |
| RQ3 | Can changes in gas mix or concentration explain apparent accuracy changes? |
| RQ4 | Can standardized metrics and prediction-aware monitoring make alerts easier to interpret? |
| RQ5 *(extension)* | Does retraining triggered by monitoring beat fixed or scheduled retraining? |

## Data

[UCI Gas Sensor Array Drift at Different Concentrations](https://archive.ics.uci.edu/dataset/270/gas+sensor+array+drift+dataset+at+different+concentrations): 13,910 measurements from 16 metal-oxide sensors (128 features), 6 gases, 10 batches collected over about 36 months at UCSD.

The raw data is **not** stored in this repo. To download it, follow [`data/raw/README.md`](data/raw/README.md).

Known issues (details in `01_load_audit.R` output):
- The gas mix changes a lot between batches, and toluene is missing from batches 3–5.
- The batches are unevenly spaced in time, so plots use the month, not the batch number.
- Concentrations shift between batches, which confounds "sensor aging."
- UCI's per-gas count table has its gas columns in the wrong order. We trust the label codes in the files.

## Evaluation design

| Purpose | Batches | Rule |
|---|---|---|
| Setup A (performance-over-time curve) | train 1 → test 2–10 | No tuning on later batches |
| Train | 1–6 | Fit scaling, PCA and models; internal CV only |
| Validate | 7–8 | Choose the model; calibrate alert thresholds |
| Final test | 9–10 | **Locked** until every choice is frozen (`06_final_test.R`) |

All preprocessing (standardization, PCA) is fit on training rows only. A random 80/20 split is reported only as a comparator.

## Repo structure

```
when-models-age/
├── R/
│   ├── 00_setup.R              # packages, paths, gas labels, batch timeline, split
│   ├── utils.R                 # file reader, training-only scaler, metrics, bootstrap CI
│   ├── 01_load_audit.R         # Phase 1: counts, gas mix, concentration → Table 1, Fig 1
│   ├── 02_eda_pca.R            # PCA fit on training batches → Fig 2
│   ├── 03_temporal_baseline.R  # RQ1: lasso + KNN over time vs random split → Fig 3, 4
│   ├── 04_drift_monitoring.R   # RQ2: KS D (BH), domain-classifier AUC, calibrated threshold → Fig 5
│   ├── 05_misleading_alerts.R  # RQ3–4: harmful vs misleading alerts (outline)
│   ├── 06_final_test.R         # run once at the end on batches 9–10 (outline)
│   └── run_all.R               # runs 01–04 in order and saves sessionInfo()
├── data/
│   ├── raw/                    # downloaded .dat files (git-ignored)
│   └── processed/              # .rds files made by the scripts (git-ignored)
├── outputs/
│   ├── figures/
│   └── tables/
├── report/                     # course report draft
└── python/                     # Portfolio+ port and Streamlit dashboard (after the course)
```

## How to run

1. Install R (version 4.3 or later) and RStudio.
2. Clone this repo and open `when-models-age.Rproj`.
3. Download the data into `data/raw/` (see [`data/raw/README.md`](data/raw/README.md)).
4. Run the scripts in order, or all at once:
   ```r
   source("R/run_all.R")
   ```
   The first time it runs, `00_setup.R` installs any missing packages.

## Methods (PHB 227 tie-ins)

| Method | Chapter | Used for |
|---|---|---|
| Standardization (training-only) | 2, 6 | KNN, lasso, PCA |
| KNN | 2, 4 | Distance-based baseline |
| Lasso multinomial logistic regression | 4, 6 | Regularized linear classifier |
| Cross-validation | 5 | Choosing λ and k inside the training data |
| PCA | 10 | Exploring structure and visualizing drift |
| Decision tree / random forest | 8 | Nonlinear baselines *(to add)* |
| KS test + Benjamini–Hochberg | — | Feature-level drift effect sizes |
| Domain-classifier AUC | 4–6 | Multivariate, label-free drift detector |

## Status

- [x] Repo structure and starter code
- [ ] Phase 1: audit (run `01`)
- [ ] Phase 2–3: models over time (`02`, `03`; add tree/RF)
- [ ] Phase 4: drift monitoring (`04`)
- [ ] Phase 5–6: misleading-alert analysis (`05`)
- [ ] Final test (`06`) and report
- [ ] Portfolio+: Python port and Streamlit "ML Reliability Lab"

## Citations

- Vergara, A., et al. (2012). Chemical gas sensor drift compensation using classifier ensembles. *Sensors and Actuators B: Chemical*, 166–167, 320–329.
- Rodríguez-Luján, I., et al. (2014). On the calibration of sensor arrays for pattern recognition using the minimal number of experiments. *Chemometrics and Intelligent Laboratory Systems*, 130, 123–134.

The dataset is used for research purposes, as required by its UCI terms.
