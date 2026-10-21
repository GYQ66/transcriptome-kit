[简体中文](pitfalls.md) | [English](pitfalls.en.md)

# Survival troubleshooting

Use `run_surv.sh` for R discovery, Windows temporary directories, COMSPEC and locale handling. Investigate nonzero exits and crashes, then verify outputs; an old post-write crash observation does not establish success for a new run. Keep the complete installed suite when moving scripts.

Input readers must handle quoted CSV fields, a blank first header and the actual delimiter. Gene-list files can contain one gene per line or an index/gene layout; inspect the parsed IDs before batch analysis. Verify matched participants after TCGA ID shortening and remove/resolve duplicates explicitly.

Confirm numeric time, event and score columns. Missing values, few events, constant scores and heavy ties can invalidate a split. Time-unit inference is not authoritative; have the user check the actual units and event coding.

With current ggplot2/survminer versions, set legend position through the appropriate plotting/theme interface and inspect risk-table labels. Reusing a score/legend title can add an unwanted y-axis label to the risk table. Keep figure style independent of grouping method. Export one complete PDF per requested analysis and avoid concurrent writes to the same file.

HR direction, severe group imbalance and selected-cutpoint bias all need review. `maxstat` adjusted p is not necessarily located where a different package version stored it; handle missing/nonfinite results explicitly. `sprintf` with a NULL argument yields a zero-length vector, which can silently remove a report line when combined with `c()`. Validate report completeness.

Recorded regression fixtures include `risk.txt` (582 samples, 119 events), selected genes from `re.csv`, and a 39-gene batch. They document prior conditions rather than data shipped for arbitrary reuse. Preserve all counts/p-values when citing those records, and rerun relevant checks after statistical or plotting changes. See [methodology](methodology.en.md).
