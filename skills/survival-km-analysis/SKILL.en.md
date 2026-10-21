[简体中文](SKILL.md) | [English](SKILL.en.md)

# Kaplan–Meier survival and univariable Cox analysis

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Analyze one gene, a risk score or a batch of genes against clinical survival time and event status. Confirm the gene/score, outcome definition, event coding, time units and sample matching. Multivariable Cox, nomograms, ROC/AUC, C-index and predictive-model training are outside this interface.

## Grouping and interpretation

The first strategy uses a conventional quantile split (`--pct=0.5`, the median). In `auto` mode, if its log-rank p-value does not meet `--p_threshold=0.05`, the workflow tries `survminer::surv_cutpoint`. The smaller nominal p-value determines the displayed choice. `--mode=median` and `--mode=cutpoint` force a strategy; consult help for accepted mode values in the current script.

An optimized cutpoint is exploratory. Report **both strategies**, thresholds, group sizes and the maxstat-adjusted p-value. The displayed post-selection log-rank p-value is optimistic; independent validation is required for a confirmatory claim. Do not describe a nominally significant selected split as independently validated.

Historical examples illustrate this distinction: SOX9 had conventional p=0.43, selected-split p=0.0318 and adjusted p=0.2998. A prior 39-gene run selected cutpoints for 32 genes, found 23 nominal p-values below 0.05, and only one adjusted result below 0.05 (CCNB1, 0.0108). These are recorded examples, not a new validation run.

## Inputs and execution

Use an expression matrix plus clinical table, or a single table containing time, event and score. Never assume time units or event coding from a column name alone. TCGA barcode normalization can reduce IDs to the 12-character participant ID; inspect duplicates and aliquot/tissue selection after normalization.

```bash
SK=<TOOLKIT>/skills/survival-km-analysis/scripts
bash "$SK/run_surv.sh" 01_km_survival.R --lang=en --help
bash "$SK/run_surv.sh" 02_km_batch.R --lang=en --help
```

Use the complete help to set `--expr`, `--clin`, `--gene`, or `--table`, `--time_col`, `--event_col`, `--score_col`. Confirm the displayed auto-detected fields before the final analysis. Batch mode accepts a gene list; report failures as well as successful genes.

## Outputs and review

Outputs include KM PDF/PNG, a risk table, median survival guides, univariable Cox HR/95% CI, per-sample group mapping, statistics and a decision record. Check HR direction, event count, group balance and the exact time conversion. Keep style independent of the grouping method; unified styling should not change when auto mode falls back.

Use the Bash wrapper for R discovery and Windows temporary-directory/locale handling. Investigate nonzero exits and crashes even if some files were written; verify completeness before delivery. See [methodology](references/methodology.en.md) and [troubleshooting](references/pitfalls.en.md).
