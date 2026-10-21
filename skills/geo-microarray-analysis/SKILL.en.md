[简体中文](SKILL.md) | [English](SKILL.en.md)

# GEO microarray analysis

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Use this workflow for probe-based microarrays: annotate probes, inspect log scale and normalize expression; then run limma with user-confirmed groups. For raw RNA-seq counts use `bulk-rnaseq-analysis` instead. Obtain expression and clinical/sample annotations together through `geo-data-guide`.

## Normalize and inspect grouping candidates

```bash
bash <TOOLKIT>/skills/geo-microarray-analysis/scripts/run_geo.sh 01_geo_normalize.R \
  --gse=GSE62452 --matrix=GSE62452_series_matrix.txt.gz --soft=GSE62452_family.soft.gz \
  --dir=./out --prefix=GSE62452 --lang=en
```

Use local GEO matrix and platform annotation files. Verify the GPL when a series contains multiple platforms. `--force_log=auto` inspects scale; choose `TRUE` or `FALSE` explicitly only with evidence. `--norm=quantile` is the default; alternatives include median, cyclicloess, scale, Aquantile and none. Duplicate-gene aggregation defaults to `--dup=max` (the probe with the largest row mean); `elementwise` takes elementwise maxima. Check annotation fields and multi-gene separators.

Outputs include normalized `<prefix>.csv/.txt`, `clinical_<prefix>.csv`, `_grouping_candidates.txt`, `_group_template.csv`, a boxplot PDF and normalized RData. Inspect candidate values and counts with the user. Wait for the grouping field, levels, contrast and paired design; do not infer groups from filenames.

## Differential expression and figures

```bash
cd out
bash <TOOLKIT>/skills/geo-microarray-analysis/scripts/run_geo.sh 02_deg_plots.R \
  --expr=GSE62452.csv --group_file=confirmed_groups.csv --contrast=tumor-normal \
  --prefix=GSE62452_T --lang=en
```

`confirmed_groups.csv` has `sample,group` columns matching expression IDs. Alternatives include explicit `--group_spec`, or a confirmed clinical field via `--group_from` and optional `--group_regex`. Check the exact CLI help for the selected input mode. Group names are normalized with `make.names`; verify contrast labels after normalization.

The script writes results into its working directory: `_all.csv`, `_DEG.csv`, figures and `_for_enrichment.txt`. Check the contrast sign, thresholds, group sizes and missing/removed samples. Use `_all.csv` for ranked GSEA and `_DEG.csv` for selected-gene analyses. Plot-style options change presentation, not the statistical comparison. Keep ASCII plot labels for PDF compatibility.

## Merge cohorts and correct batches

```bash
bash <TOOLKIT>/skills/geo-microarray-analysis/scripts/run_geo.sh 03_merge_batches.R \
  --inputs=cohortA.csv,cohortB.csv --labels=A,B --group_file=confirmed_groups.csv \
  --outdir=./merged --prefix=AB --lang=en
```

Check current help for supported metadata paths and correction options. The script intersects gene IDs, aligns clinical/sample information and can run ComBat. Preserve group in the correction design with an explicitly confirmed group file. Review case-sensitive ID matching, cohort scale, duplicate IDs, unmatched samples and batch/group confounding. A fully confounded design cannot separate biological and batch effects. Normalized RNA-seq expression and microarrays need explicit comparability checks; raw counts are not a ComBat expression input.

`03b_merge_from_geo.R` orchestrates normalization of multiple GEO inputs followed by the merge. Inspect each cohort before combining. Review PCA and batch diagnostics before and after correction; do not select a method solely because the plot looks mixed.

## References

- [Batch correction](references/merge-batch-correction.en.md)
- [Figure styles](references/nature-figure-style.en.md)
- [Troubleshooting](references/pitfalls.en.md)

Run `bash <TOOLKIT>/skills/geo-microarray-analysis/scripts/run_geo.sh <script.R> --lang=en --help=TRUE` for the complete option list. Check R/GEOquery/limma and plotting dependencies in the root installation guide.
