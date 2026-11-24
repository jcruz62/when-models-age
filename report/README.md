# Report outline

Follows the PHB 227 .Rmd template (4–6 pages; tables and figures in an appendix; R code as a separate file).

1. **Background**: why a clinical risk model needs monitoring over time.
2. **Hypotheses**: H1–H4, plus the exploratory fixes and time-to-failure analyses.
3. **Design**: NHANES 1999–2016 with linked mortality; train / validate / locked test by cycle.
4. **Statistical analysis**: models, AUC and observed/expected deaths, drift alarms, explanations, fixes.
5. **Results**: final test, alarm accuracy, H3 explanations, CRP case, fixes, time to failure.
6. **Discussion**: interpretation, limitations, and what to do in practice.

Every number in the report comes from `outputs/tables/`. Don't type numbers in by hand.
