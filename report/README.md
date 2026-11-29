# Report

- `when_models_age_report.md`: draft report (Markdown). Figures are linked from `outputs/figures/`.
- `when_models_age_report.docx`: the same draft as a Word file, figures embedded.
- `figures/`: the sample-flow (CONSORT) and design-workflow diagrams drawn in the report doc. The same diagrams are drawn in R by `R/n14_diagrams.R` (`outputs/figures/n14_consort.png`, `n14_workflow.png`), with every count read from n02's tables.
- `delay_workarounds_plan.md`: analysis plan for n12-n13, written before those results existed.

The working copy of the report is the Claude doc "When Models Age: Drift Alarms and a Blood-Test Mortality Model in NHANES 1999–2016 (draft report)". Re-export it here after edits.

Structure follows the PHB 227 .Rmd template (4–6 pages; tables and figures in an appendix; R code as a separate file):

1. **Background**: why a clinical risk model needs monitoring over time.
2. **Hypotheses**: H1–H4, plus the exploratory fixes and time-to-failure analyses.
3. **Design**: NHANES 1999–2016 with linked mortality; train / validate / locked test by cycle.
4. **Statistical analysis**: models, AUC and observed/expected deaths, drift alarms, explanations, fixes.
5. **Results**: final test, alarm accuracy, H3 explanations, CRP case, fixes, delay workarounds, time to failure.
6. **Discussion**: interpretation, limitations, and what to do in practice.

Every number in the report comes from `outputs/tables/`. Don't type numbers in by hand.
