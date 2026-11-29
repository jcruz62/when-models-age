# When Models Age: Drift Alarms and a Blood-Test Mortality Model in NHANES 1999–2016

> Exported from the Claude doc "When Models Age: Drift Alarms and a Blood-Test Mortality Model in NHANES 1999–2016 (draft report)" on Nov 28, 2026. The doc is the working copy; `when_models_age_report.docx` is the same export with figures embedded.

Jade Cruz, Yiyi (Chloe) Zhu · PHB 227 final project draft · Nov 22, 2026

## Abstract

**Background.** Clinical risk models are trained on past patients and used for years, while laboratory methods, the patients served and outcome rates change. Statistical drift monitors flag changes in a model's inputs, but a change in the inputs does not always mean the model has become less accurate.

**Methods.** We fitted four course models (lasso logistic regression, random forest, decision tree, KNN; ridge, unpenalized logistic regression and LDA as supplementary comparisons) to predict death within 3 years from age, sex and 43 routine blood tests in 15,160 adults from NHANES 1999–2006, chose the model and a harm cutoff on 2007–2010, and scored 2011–2016 once after locking all choices. Deaths came from the NCHS public-use Linked Mortality Files. We judged a label-free input drift alarm (median Kolmogorov–Smirnov distance over the blood tests) and a second step that checks the model's own predicted risks.

**Results.** The lasso kept its ranking ability: AUC 0.82, 0.82 and 0.86 in the three test cycles versus 0.89 and 0.85 in validation, with overlapping confidence intervals. Calibration drifted: in 2011–2012 it predicted about 25% more deaths than occurred (observed/expected 0.79). The input drift alarm fired in all five later cycles, three of which were fine; the output check stayed quiet in 2007–2010 and fired in all three test cycles. Re-weighting to the training population changed little; a jump in one laboratory measure (red-cell distribution width) inflated predicted risk in 2013–2016, and an unusually low death rate explained 2011–2012. Recalibration and a label-free laboratory correction repaired most of the calibration drift when the previous cycle's deaths were assumed known. With realistic outcome delay, fixes based on the model's own outcomes came too late, whereas shifting the intercept by published CDC death rates kept all three test cycles within 0.8–1.25 (error 0.074, or 0.059 with age-matched rates, versus 0.145 for the frozen model).

**Conclusions.** Input drift alarms on a clinical model behave like a sensitive but non-specific screening test. Monitoring should check the model's predictions and calibration before acting, and should watch key biomarkers individually. When outcomes take years to arrive, published vital statistics can correct calibration before the model's own outcomes do.

## Background

Prediction models in medicine are built from one period's patients and then used on later ones. Between development and use, laboratories replace analyzers and methods, the population served changes, and outcome rates themselves move. Each of these can make a model less accurate, a problem studied as dataset shift or calibration drift (Davis et al., 2017). Because outcomes such as death arrive years after a prediction, deployed models are usually monitored by testing whether incoming *inputs* still look like the training data.

An input change is not the same as harm. A model can remain accurate after its inputs change, and an alarm that fires whenever inputs move may lead teams to distrust the monitor or to retrain needlessly. The distinction matters most when outcomes are delayed, because the true performance of the model cannot be checked quickly.

The National Health and Nutrition Examination Survey (NHANES) is a useful test bed. It collects the same routine blood tests in two-year cycles, links participants to the National Death Index, and documents its own changes: an oversample of Asian Americans from 2011–2012, laboratory method and equipment changes across cycles (Chuang et al., 2023), and C-reactive protein (CRP), which was not measured in 2011–2014 and returned in 2015–2016 as a high-sensitivity test in different units. Blood-test mortality models are also well studied, most notably Phenotypic Age, a linear combination of age and nine clinical chemistry markers validated in NHANES (Liu et al., 2018). Because the causes of change are documented, we can ask not only whether a monitor fired but whether it fired for a reason that mattered.

## Hypotheses

Our main question was whether statistical monitoring can distinguish input changes that harm a clinical model from changes that produce misleading alerts. We stated four hypotheses before the final test.

- **H1 (performance over time).** A model trained on 1999–2006 will discriminate (AUC) and calibrate (observed/expected deaths) worse in later cycles.

- **H2 (misleading alerts).** A label-free drift alarm on the blood tests will fire in cycles where the model still performs well.

- **H3 (explanations).** Changes in who was sampled and in how laboratories measured will explain part of any performance change.

- **H4 (better alerts).** Checking the model's own predicted risks will produce fewer false alarms than checking its inputs.

Two questions were added after the final test and are exploratory: which fixes restore performance, and how long a model stays reliable.

## Design

**Data.** We used nine NHANES cycles, 1999–2000 to 2015–2016, downloaded from the CDC, and the 2019 public-use Linked Mortality Files, which follow participants for death through December 31, 2019. The unit of analysis is one examined adult. The outcome is death from any cause within 36 months of the examination; every survivor examined by 2016 has close to 3 years of follow-up (minimum 34 months).

**Sample.** Of 92,062 participants, we kept adults aged 20–79 (age is top-coded at 85 before 2007 and at 80 from 2007, so 20–79 is coded identically in every cycle), who were examined, not pregnant, eligible for mortality linkage, and had all 43 blood tests. The analysis sample has 39,364 adults and 900 deaths within 3 years (2.3%).

**Predictors.** Age, sex and 43 blood tests measured in every cycle: 23 chemistry markers (for example albumin, creatinine, glucose and alkaline phosphatase) and 20 blood-count markers (for example white-cell count, lymphocyte share, mean cell volume and red-cell distribution width), in SI units. Four markers renamed between cycles were merged. Sixteen right-skewed markers were log-transformed. Race and ethnicity, survey weights and CRP were kept for later analyses but were not predictors.

**Time-ordered split.** Training used 1999–2006 (15,160 adults, 369 deaths). Validation used 2007–2010 (10,075 adults, 230 deaths) to choose the model and the harm cutoff. The test set, 2011–2016 (14,129 adults, 301 deaths), was scored once, after every choice had been committed to the analysis code. All transforms, scaling, tuning and alarm thresholds were fitted on training cycles only.

**Pre-specified definitions.** A cycle is *harmful* if the lasso's AUC is more than 0.05 below its mean validation AUC (cutoff 0.820), and *miscalibrated* if observed/expected deaths fall outside 0.8–1.25.

## Statistical Analysis

**Models.** Four models from the course were fitted on standardized training predictors: lasso logistic regression (glmnet; penalty chosen by 5-fold cross-validated AUC), a random forest (500 trees), a classification tree (equal class priors, pruned at the cross-validation minimum; without equal priors the tree pruned to a single node predicting no deaths), and KNN (k = 50; predicted risk = share of the 50 nearest training adults who died). Inside the training cycles we compared random 5-fold cross-validation with leave-one-cycle-out cross-validation. The lasso had the highest mean validation AUC (0.870) and was locked as the primary model.

**Supplementary course methods (after the final test).** To compare the locked lasso with other course methods, we also fitted ridge logistic regression (alpha = 0), unpenalized logistic regression, linear discriminant analysis (LDA), and KNN with k chosen by 5-fold cross-validated AUC over k = 5 to 1,600. We drew the pruned tree and the forest's variable importance, plotted ROC curves, and turned the lasso into a screening rule by flagging the top 10% of predicted risk, a cutoff fixed on the training cycles, reporting sensitivity, specificity, positive and negative predictive value (PPV, NPV). AUC intervals were also computed with 1,000 bootstrap resamples. Unsupervised methods were PCA of the 43 standardized blood tests and k-means clustering (k = 4, chosen from the elbow of the within-cluster sum of squares) fitted on training cycles, with later adults assigned to the nearest training cluster centre.

**Performance.** Discrimination was measured by the area under the ROC curve (AUC) with DeLong 95% confidence intervals; calibration by observed/expected deaths (O/E), where values below 1 mean the model over-predicts. Plain accuracy was not used because about 98% of adults survived.

**Monitoring.** Step 1 is a label-free *input alarm*: for each blood test the Kolmogorov–Smirnov distance D between the new cycle and the training cycles, summarized by the median over the 43 tests, with an alarm when it exceeds the 95th percentile of a no-drift distribution built from random training subsamples of the same size as the new cycle. We also ran the same check on residuals from linear regressions of each test on age (quadratic), sex and race/ethnicity, fitted in training, so that a change in who was sampled is removed. Because deaths take 3 years to observe, a labeled spot-check was not possible, so Step 2 is an *output check*: the KS distance between the lasso's predicted risks in the new cycle and in training, with its own size-matched threshold. A *two-step alert* requires both. Alarms were judged against the pre-specified harmful and miscalibrated definitions, on the five later cycles.

**Exploratory analyses (after the final test).** (i) *Explanations:* each later cycle was re-weighted to the training mix of age group, sex and race/ethnicity (a direct-standardization analogue, with a weighted AUC), and separately its blood tests were shifted back by their demographic-adjusted mean drift; 3-year death rates were directly standardized to the training age–sex mix; and the change in the lasso's linear predictor was split into each predictor's contribution (coefficient × mean change of the standardized predictor). (ii) *CRP case study:* a lasso including log CRP was trained on 1999–2006 and scored on 2015–2016 with the new high-sensitivity test either converted from mg/L to mg/dL or fed in unconverted, and on 2011–2014 with CRP replaced by the training median. (iii) *Fixes:* label-free laboratory correction, recalibration of the intercept, or intercept and slope, on the previous cycle, and retraining on all previous cycles or on the last two. (iv) *Time to failure:* seven lasso models trained on cycles 1 to t (t = 1–7), each with a cutoff from cycle t + 1, were followed over later cycles; failure was the first harmful or miscalibrated cycle, summarized with Kaplan–Meier curves.

**Fixing calibration in time (after the final test).** Because 3-year deaths are known only about two cycles later, we repeated the fixes using only information available when each cycle starts, with a plan written before any results (report/delay_workarounds_plan.md). Each exam was dated at its cycle's midpoint and each cycle was scored at the start of its first year; only post-training cycles were used for updating. All strategies kept the lasso's coefficients and moved only its intercept, so AUC could not change. *Full follow-up* refitted the intercept on people whose 36 months were already observed. *Partial follow-up* used everyone examined before scoring time, counting deaths within the months observed so far, in a Poisson model with the expected cumulative hazard, −log(1 − p) × months/36, as offset. *Death-rate shifts* moved the log-odds by log(target rate / training-period rate), using U.S. age-adjusted death rates published by the CDC and assumed available 3 years after the year they describe (2 years as a sensitivity check); the target was the mean of the two latest published years, or a log-linear trend extrapolated to the cycle's outcome window. A sensitivity analysis added after these results used CDC WONDER death rates for ages 20–79, weighted to the training sample's age and sex mix. Two further ideas were tested: a lasso refitted for 1-year death, whose previous-cycle outcomes are known in time, and label-free performance estimation from the predicted risks alone (as in confidence-based estimation). The primary measure was mean \|log(observed/expected)\| over the three test cycles (0 = perfect).

All analyses used R 4 (glmnet, randomForest, rpart, FNN, pROC, survival). Analyses were unweighted, describing the examined sample rather than the U.S. population.

## Results

### Sample

The sample's make-up changed on purpose in 2011–2012: adults in the “other race, including Asian” group rose from 6% of the sample in 2009–2010 to 17%, and Mexican American adults fell from 19% to 11%. Crude 3-year mortality ranged from 1.7% (2011–2012) to 2.8% (2003–2004).

### H1: performance over time

Inside the training cycles, random cross-validation and leave-one-cycle-out cross-validation gave the same lasso AUC (0.874). Table 1 shows the locked lasso on the five later cycles.

**Table 1. Lasso trained on 1999–2006: discrimination and calibration by cycle.**

| Cycle     | Role       | Adults | Deaths | AUC (95% CI)     | Observed / expected |
|-----------|------------|--------|--------|------------------|---------------------|
| 2007–2008 | Validation | 4,876  | 126    | 0.89 (0.86–0.91) | 1.18                |
| 2009–2010 | Validation | 5,199  | 104    | 0.85 (0.82–0.89) | 0.85                |
| 2011–2012 | Test       | 4,520  | 76     | 0.82 (0.77–0.88) | 0.79                |
| 2013–2014 | Test       | 4,884  | 113    | 0.82 (0.78–0.87) | 0.91                |
| 2015–2016 | Test       | 4,725  | 112    | 0.86 (0.83–0.90) | 0.89                |

Discrimination was essentially stable: every test interval overlapped the validation estimates. 2013–2014 fell below the pre-specified cutoff of 0.820 by 0.0002 and is counted as harmful, but we regard it as borderline. Calibration changed more: in 2011–2012 the lasso predicted about 25% more deaths than occurred (O/E 0.79, miscalibrated). The forest (test AUC 0.76–0.83), tree (0.72–0.80) and KNN (0.73–0.77) were never better than the lasso. H1 was weakly supported, for calibration more than for discrimination.

### Other course models and screening accuracy (supplementary)

**Table 3. Seven course models trained on 1999–2006 (AUC).**

| Model                            | Validation 2007–2010 | Test mean 2011–2016 |
|----------------------------------|----------------------|---------------------|
| Lasso logistic (primary, locked) | 0.85–0.89            | 0.84                |
| Ridge logistic                   | 0.85–0.88            | 0.84                |
| Logistic, no penalty             | 0.85–0.89            | 0.84                |
| LDA                              | 0.83–0.87            | 0.82                |
| KNN, k = 1,600 (CV)              | 0.83–0.86            | 0.82                |
| Random forest                    | 0.83–0.86            | 0.81                |
| Classification tree              | 0.80–0.82            | 0.75                |

The three logistic models were essentially tied: with 15,160 training adults and 45 predictors there is little overfitting for a penalty to prevent, and the lasso's advantage is parsimony (39 predictors; its cross-validated AUC was flat down to about 21). KNN's cross-validated AUC rose from 0.60 at k = 5 to 0.86 at k = 1,600, because with a 2–3% outcome small neighbourhoods contain almost no deaths. The tree's first split was age and its second, for older adults, red-cell distribution width. Bootstrap AUC intervals matched the DeLong intervals (for example 2011–2012: 0.770–0.872 vs 0.772–0.876).

**Table 4. Lasso as a screening rule: flag the top 10% of predicted risk (cutoff from training).**

| Cycle                | Flagged | Sensitivity | Specificity | PPV  | NPV  |
|----------------------|---------|-------------|-------------|------|------|
| 1999–2006 (training) | 10.0%   | 0.64        | 0.91        | 0.16 | 0.99 |
| 2011–2012            | 8.3%    | 0.53        | 0.92        | 0.11 | 0.99 |
| 2013–2014            | 10.2%   | 0.55        | 0.91        | 0.12 | 0.99 |
| 2015–2016            | 10.1%   | 0.64        | 0.91        | 0.15 | 0.99 |

The rule caught about half to two-thirds of deaths with stable specificity. PPV was low because only about 2% of adults died, illustrating that predictive values depend on prevalence.

**Unsupervised structure.** The blood tests were not low-dimensional: the first principal component (mainly hemoglobin and hematocrit) explained 11% of training variance and the second (white-cell and neutrophil counts) 9%; 18 components were needed for 80%. Of four k-means clusters, one combined low hemoglobin, small red cells and high RDW and had the highest 3-year death rate (5.1% vs 1.6–2.4%). Its share was 10–14% in 1999–2010, then 17% in 2013–2014 and 23% in 2015–2016, consistent with the RDW measurement shift and detectable without outcomes.

### H2 and H4: alarms

The input alarm fired in all five later cycles (median D 0.049–0.081 against thresholds of about 0.014), including the three cycles in which the model was neither harmful nor miscalibrated. The demographic-adjusted version also fired in all five, so the alarms reflect changes in measured values, not only in who was sampled. The output check did not fire in 2007–2010 and fired in all three test cycles; the two-step alert therefore caught the borderline-harmful and the miscalibrated cycle, with one false alarm among the three fine cycles (2015–2016), compared with three for the input alarm. Treated as a diagnostic test of model failure (harmful or miscalibrated), the input alarm had sensitivity 2/2 and specificity 0/3, and the two-step alert sensitivity 2/2 and specificity 2/3. H2 was supported on real data; H4 was partly supported.

**Table 6. Each later cycle's status and what each alarm did.**

| Cycle     | AUC   | O/E  | Model status                 | Input alarm                 | Two-step alert              |
|-----------|-------|------|------------------------------|-----------------------------|-----------------------------|
| 2007–2008 | 0.887 | 1.18 | Fine                         | False alarm                 | Correctly quiet             |
| 2009–2010 | 0.853 | 0.85 | Fine                         | False alarm                 | Correctly quiet             |
| 2011–2012 | 0.824 | 0.79 | Failed (miscalibrated)       | Caught                      | Caught                      |
| 2013–2014 | 0.820 | 0.91 | Failed (harmful, borderline) | Caught                      | Caught                      |
| 2015–2016 | 0.862 | 0.89 | Fine                         | False alarm                 | False alarm                 |
| Total     |       |      | 2 failed, 3 fine             | 2 of 2 caught, 0 of 3 quiet | 2 of 2 caught, 2 of 3 quiet |

Failed = harmful (AUC below 0.820) or miscalibrated (O/E outside 0.8–1.25). Caught failures give sensitivity; fine cycles left quiet give specificity. With five cycles these are descriptive counts.

### H3: what explained the changes (exploratory)

**Table 2. Lasso performance with each change undone.**

| Cycle     | AUC as observed | AUC, training mix | O/E as observed | O/E, training mix | O/E, labs corrected | Standardized death rate |
|-----------|-----------------|-------------------|-----------------|-------------------|---------------------|-------------------------|
| 2011–2012 | 0.82            | 0.83              | 0.79            | 0.82              | 0.76                | 1.8%                    |
| 2013–2014 | 0.82            | 0.81              | 0.91            | 0.93              | 1.04                | 2.4%                    |
| 2015–2016 | 0.86            | 0.86              | 0.89            | 0.95              | 0.97                | 2.5%                    |

Training-cycle standardized death rates were 2.1–2.7%. Re-weighting to the training population barely changed AUC or calibration, so the 2011 sampling change was not harmful. Undoing laboratory shifts moved O/E close to 1 in 2013–2016. The largest single contribution was red-cell distribution width (RDW), whose distribution shifted sharply from 2013 (adjusted KS D 0.47) and raised the average log-odds of predicted death by about 0.20 in 2013–2014 and 0.22 in 2015–2016. The 2011–2012 over-prediction was not explained by sampling or laboratories: that cycle had the lowest standardized death rate (1.8%), a change in outcomes that no input monitor can detect. H3 was partly supported.

### CRP case study (exploratory)

A lasso including CRP had AUC 0.87 and O/E 1.00 on 2007–2010. On 2015–2016 with the new test correctly converted, AUC was 0.86 and O/E 0.89. Fed in unconverted (10 times too large), AUC was unchanged at 0.86 because a constant multiple preserves the ranking, but O/E fell to 0.64, about 57% too many predicted deaths. CRP's own KS distance was 0.61, yet as 1 of 44 tests it barely moved the median-based alarm. With CRP missing in 2011–2014 and filled by the training median, AUC was 0.82 and O/E 0.92.

### Fixes (exploratory)

No fix improved discrimination (mean test AUC 0.82–0.84). Retraining on all previous cycles gave the best calibration (O/E 0.84–1.01), followed by recalibrating the intercept (0.93–1.15) and the intercept and slope (0.92–1.18). The label-free laboratory correction fixed 2013–2016 (O/E 1.04 and 0.97) but not 2011–2012 (0.76). Retraining on only the two most recent cycles lowered AUC (0.82) and calibrated worse.

### Fixing calibration in time (exploratory)

With realistic outcome delay, published CDC death rates corrected calibration best: every test cycle stayed within 0.8–1.25, and error fell from 0.145 to 0.074 (0.059 with age-matched rates). Waiting for full follow-up helped little and made 2011–2012 worse (O/E 0.75): the only fully observed post-training cycle then, 2007–2008, had shown under-prediction (O/E 1.18), so the fix pushed predicted risk up while the 2011–2012 death rate was falling.

**Table 5. Intercept fixes using only information available at the start of each test cycle.**

| Strategy                         | Information used               | Error, mean \|log O/E\| | O/E range, test cycles | Cycles outside 0.8–1.25 |
|----------------------------------|--------------------------------|-------------------------|------------------------|-------------------------|
| Frozen model                     | None                           | 0.145                   | 0.79–0.91              | 1                       |
| Full follow-up                   | Cycles with 36 months observed | 0.117                   | 0.75–1.05              | 1                       |
| Partial follow-up                | Everyone examined so far       | 0.099                   | 0.85–1.09              | 0                       |
| CDC rates, latest                | U.S. age-adjusted rates        | 0.074                   | 0.83–0.99              | 0                       |
| CDC rates, trend                 | Same, extrapolated             | 0.073                   | 0.89–1.06              | 0                       |
| CDC WONDER, ages 20–79, latest\* | Rates matched on age and sex   | 0.059                   | 0.84–1.00              | 0                       |
| CDC WONDER, ages 20–79, trend\*  | Same, extrapolated             | 0.085                   | 0.92–1.09              | 0                       |

\*Sensitivity analysis added after the main results. AUC was 0.835 for every strategy. Assuming rates are published 2 years after the year they describe, rather than 3, gave similar errors (0.055–0.081 for the death-rate methods).

The trend versions over-corrected slightly because U.S. death rates at ages 20–79 fell about 20% from 1999 to 2011 and then stopped falling. A model refitted for 1-year death had about 28 deaths per test cycle; recalibrating it on the latest observed year raised error from 0.084 to 0.35, because 2007–2008 had twice the expected 1-year deaths by chance. Label-free estimation gave an expected O/E of exactly 1 in every cycle by construction, and estimated AUC at 0.87 when the real AUC was 0.82, so it could not detect the drift we observed.

### Time to failure (exploratory)

Across seven lasso timelines (28 monitored cycles; 8 harmful, 7 miscalibrated), the Kaplan–Meier share of models not yet failed was 0.86 at 4 years and 0.51 at 6 years after the end of training. The input alarm fired on every cycle that was still fine; the output check fired on 33% of fine cycles and 69% of failed ones. No signal predicted failure one cycle ahead (AUC 0.46–0.58, 10 eligible pairs with 4 failures).

## Discussion

**Main findings.** A lasso mortality model built from routine blood tests kept its ability to rank risk for about a decade after training, while its calibration drifted. A standard input drift alarm fired in every later cycle, including three cycles in which the model was fine. Checking the model's own predicted risks was more specific than checking its inputs, though not perfect. Calibration drift had two sources that call for different responses: laboratory changes, chiefly red-cell distribution width, which pushed predicted risk up and could be corrected without waiting for outcomes; and a lower death rate in 2011–2012, which only outcome data could reveal. The documented change in who was sampled did not harm the model. Under realistic outcome delay, the model's own outcomes arrived too late to fix calibration, but published death rates fixed it in time.

**Why the model aged gracefully.** The lasso spread its weight over 39 of 45 predictors, led by age, white-cell count and albumin. A shift in one or two blood tests therefore moves the risk score only slightly, and a shift that is common to everyone (such as a new analyzer reading all values a little higher) changes calibration but not the ordering of people, which is what AUC measures. The CRP case study shows the same mechanism in extreme form: a tenfold unit error left AUC unchanged while predicting 57% too many deaths.

**What this means.** An input drift alarm on a clinical model behaves like a sensitive but non-specific screening test, much like a D-dimer for venous thrombosis: a quiet alarm is reassuring, and a positive one calls for a closer look rather than action. For a model whose outcomes arrive years later, the closer look can be (1) whether the predicted risks have shifted, (2) which inputs moved them, and (3) whether a laboratory correction or recalibration is needed, instead of rebuilding the model. Monitoring should report calibration alongside AUC, because the failures we observed were failures of calibration. Key biomarkers should be monitored one by one, because a median over many tests hides a single broken input.

**Outcome delay is the main obstacle.** With 2-year cycles and a 3-year outcome, a cycle's calibration can only be checked about two cycles later, so a fix based on the model's own outcomes reflects an old period and can push in the wrong direction, as it did in 2011–2012. A shorter outcome window gives too few deaths to fix reliably, and estimates from the model's own predictions are blind to calibration drift by construction. Outside data broke this loop: the drift came largely from falling national death rates, which the CDC publishes every year. This mirrors how risk scores such as Framingham are recalibrated to a new population with its own incidence. It works for drift in the overall death rate; it would not correct a laboratory measuring differently, which still needs a laboratory correction or the model's own outcomes.

**A link to survival analysis.** “How long does a model stay reliable?” is a time-to-event question. Treating each model as a subject, the end of training as time zero and the first failing cycle as the event, about half of the models were still reliable six years after training. Larger collections of deployed models would allow Cox models with drift scores as time-varying covariates.

**Strengths.** The model, the harm cutoff and the alarm rules were committed before the 2011–2016 cycles were scored, so the test results were not tuned on the cycles they describe. Splitting by time rather than at random mirrors how a model is used after it is built. Deaths came from linked national death records, not self-report. Harm and miscalibration were defined in advance, and the delay workarounds followed a plan written before their results. Because NHANES documents its own sampling and unit changes, alarms could be compared with known changes rather than only with each other.

**Limitations.** Analyses were unweighted, so they describe the examined sample rather than the U.S. population. There were only five later cycles; the one harmful cycle sits at the cutoff and the confidence intervals overlap. The public-use mortality files perturb follow-up time for some records (vital status is not perturbed). The 3-year outcome leaves a few survivors with 34–35 months of follow-up. Laboratory changes were inferred from shifts in the data rather than linked to specific documented method changes for each test. The explanatory analyses, the CRP case study, the fixes and the time-to-failure analysis were done after the final test and are exploratory, and fixes that use outcomes assume the previous cycle's deaths are known, which in practice takes about three years. The death-rate fixes use national rates rather than rates for our sample, and were judged on only three test cycles; the age-matched version was added after the main results. Our earlier analysis of gas-sensor drift data reached a similar conclusion about misleading alarms but found much faster model failure, so results depend on the setting.

**Future work.** Per-biomarker alarms for important inputs; testing the age-matched death-rate correction on more cycles and other models, alone and combined with partial follow-up; survey-weighted performance; Cox models with longer follow-up; and linking each laboratory shift to the CDC's documented method changes.

**Conclusion.** Our main question was whether monitoring can tell input changes that harm a model from changes that only trigger alerts. An alarm on the blood tests alone could not: it fired in all five later cycles, three of them fine (H2 supported). Adding a check on the model's own predicted risks removed two of those three false alarms while still catching both failing cycles (H4 partly supported, on five cycles). The model's ranking held for a decade while its calibration drifted (H1 weakly supported), partly from laboratory shifts such as RDW and partly from a lower death rate that no input monitor could see (H3 partly supported). In practice, a drift alarm should prompt a check of predicted risks and calibration rather than automatic retraining, which needs outcomes that arrive years late. When outcomes are delayed, shifting the intercept by published death rates kept calibration within range in our three test cycles; this should be tested on more cycles before it is relied on.

## References

*Draft list: check each entry before submitting.*

1.  Centers for Disease Control and Prevention, National Center for Health Statistics. National Health and Nutrition Examination Survey data, 1999–2016. Hyattsville, MD.

2.  National Center for Health Statistics. 2019 Public-Use Linked Mortality Files. Hyattsville, MD; 2022.

3.  National Center for Health Statistics. Death rates and life expectancy at birth. data.cdc.gov, dataset w9j2-ggv5. Accessed November 27, 2026.

4.  Centers for Disease Control and Prevention, National Center for Health Statistics. Underlying Cause of Death 1999–2020 on CDC WONDER Online Database, released 2021. Data are from the Multiple Cause of Death Files, 1999–2020, as compiled from data provided by the 57 vital statistics jurisdictions through the Vital Statistics Cooperative Program. Accessed at http://wonder.cdc.gov/ucd-icd10.html on November 27, 2026.

5.  Liu Z, Kuo PL, Horvath S, Crimmins E, Ferrucci L, Levine M. A new aging measure captures morbidity and mortality risk across diverse subpopulations from NHANES IV: a cohort study. *PLOS Medicine*. 2018;15(12):e1002718.

6.  Chuang K, Rammon J, Shin HC, Chen TC. Assessing laboratory method validations for informing inference across survey cycles in the National Health and Nutrition Examination Survey. *Vital and Health Statistics*, Series 2, No. 206. National Center for Health Statistics.

7.  Paulose-Ram R, Burt V, Broitman L, Ahluwalia N. Overview of Asian American data collection, release, and analysis: National Health and Nutrition Examination Survey 2011–2018. *American Journal of Public Health*. 2017. \[verify volume and pages\]

8.  Davis SE, Lasko TA, Chen G, Siew ED, Matheny ME. Calibration drift in regression and machine learning models for acute kidney injury. *Journal of the American Medical Informatics Association*. 2017;24(6):1052–1061. \[verify\]

9.  Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software*. 2010;33(1):1–22.

10. James G, Witten D, Hastie T, Tibshirani R. *An Introduction to Statistical Learning*. 2nd ed. Springer; 2021.

## Appendix

Tables 1–6 appear in Results. Figures were produced by the R scripts (outputs/figures).

**Figure A1.** Sample flow (CONSORT-style). MEC = mobile examination center. Counts from n02_build_nhanes.R.

![sample flow · five exclusions, then the time split](figures/sample_flow.png)

sample flow · five exclusions, then the time split

**Figure A2.** Study design and monitoring workflow: all choices are fixed on 1999–2010 before the test cycles are scored; each later cycle goes through the input alarm and the output check before any fix.

![study design and monitoring workflow](figures/design_workflow.png)

study design and monitoring workflow

**Figure A3.** Race and ethnicity make-up of the analysis sample by cycle; the Asian American oversample begins in 2011–2012.

![Sample make-up by cycle](../outputs/figures/n09_sample_mix.png)

**Figure A4.** AUC for 3-year death by cycle for the four locked models, with the lasso's DeLong 95% CIs and the harm cutoff (dashed).

![AUC by cycle](../outputs/figures/n04_auc.png)

**Figure A5.** Lasso calibration by cycle: observed / expected deaths, with the 0.8–1.25 band.

![Lasso calibration by cycle](../outputs/figures/n04_calibration.png)

**Figure A6.** Lasso ROC curves for the five later cycles.

![Lasso ROC curves](../outputs/figures/n10_roc.png)

**Figure A7.** Lasso: 5-fold cross-validated AUC across the penalty λ (number of predictors kept on top).

![Lasso cross-validation curve](../outputs/figures/n10_lasso_cv.png)

**Figure A8.** Lasso: the 15 largest coefficients (log-odds of death per 1 SD).

![Lasso coefficients](../outputs/figures/n10_lasso_coefs.png)

**Figure A9.** KNN: 5-fold cross-validated AUC by number of neighbours k.

![KNN AUC by k](../outputs/figures/n10_knn_k.png)

**Figure A10.** Pruned classification tree (equal priors), 1999–2006; predictor values are standardized.

![Pruned classification tree](../outputs/figures/n10_tree.png)

**Figure A11.** Random forest: 15 most important predictors (mean decrease in Gini impurity).

![Random forest variable importance](../outputs/figures/n10_forest_importance.png)

**Figure A12.** PCA of the 43 blood tests: variance explained by each component and cumulatively.

![PCA scree plot](../outputs/figures/n10_pca_scree.png)

**Figure A13.** PCA scores (PC1 vs PC2), 1999–2006, all deaths and 2,000 random survivors.

![PCA scores](../outputs/figures/n10_pca_scores.png)

**Figure A14.** Share of adults in each k-means blood-profile cluster by cycle.

![k-means cluster shares by cycle](../outputs/figures/n10_kmeans_shares.png)

**Figure A15.** Contribution of each predictor to the change in the lasso's risk score (log-odds) relative to 1999–2006.

![Risk-score shift by predictor](../outputs/figures/n05_score_shift.png)

**Figure A16.** Kaplan–Meier curves of years from end of training to first failure, seven lasso timelines.

![Kaplan-Meier time to failure](../outputs/figures/n08_time_to_failure.png)

R code: n01_download_nhanes.R to n13_other_workarounds.R; the locked final-test choices are in the header of n04_final_test.R, committed before the test cycles were scored.
