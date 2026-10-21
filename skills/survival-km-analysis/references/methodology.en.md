[简体中文](methodology.md) | [English](methodology.en.md)

# Survival methods and data-driven cutpoints

The workflow compares conventional quantile splitting with an optional maximally selected cutpoint. Conventional median splitting uses `--pct=0.5`; ties can cause imbalance, so inspect the actual group map and sizes. `auto` tries a cutpoint when conventional log-rank p >= the selected threshold. The final displayed choice uses the smaller nominal p, while the decision record retains both strategies.

`surv_cutpoint` searches eligible splits subject to its minimum proportion. Its returned cutpoint structure is not a universal nested scalar across package versions; inspect the data frame fields. Too few samples/events, constant scores, ties or restricted eligible splits can cause failure. Report failure and retain a valid conventional analysis rather than manufacturing a threshold.

## Selection bias and adjusted p

Choosing a threshold on the same outcome and then applying a nominal log-rank test makes the p-value optimistic. Report maxstat-adjusted p, the selected threshold, both nominal tests, group sizes and the exploratory nature of the choice. Adjustment availability/failure must be stated. Independent cohort validation is needed for confirmatory claims; correction for cutpoint searching also does not remove the need to consider testing many genes.

Recorded examples: a 582-sample/119-event table gave SOX9 conventional p=0.43, optimized-split nominal p=0.0318, adjusted p=0.2998. In a 39-gene batch, 32 used the fallback, 23 nominal results were below 0.05 and only one adjusted result was below 0.05 (CCNB1, 0.0108). These illustrate selection effects, not new analyses.

## Outcomes, units and identifiers

Confirm time/event definitions and censor coding with the user. Unit inference is heuristic; check actual values. Conversions may use 30.44 days per month or 365 days per year; state the chosen conversion. Censored follow-up is not ordinary event time and should not be interpreted as a continuous clinical outcome.

TCGA barcodes may be normalized to the 12-character participant ID. Multiple tissue/aliquot samples can then collide; inspect sample-type selection and uniqueness rather than joining by row order. Score and clinical rows require exact verified alignment.

## Figures and reporting

Univariable Cox HR depends on group/reference direction; verify labels and 95% CI. KM curves include risk tables, and unified style must remain independent of whether grouping is median or cutpoint. Keep colors, legend positions, fonts and dimensions consistent between methods. Deliver the per-sample map, decision record, actual events/group counts and all methodological caveats alongside the figure. See [troubleshooting](pitfalls.en.md).
