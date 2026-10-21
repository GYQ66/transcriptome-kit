[简体中文](merge-batch-correction.md) | [English](merge-batch-correction.en.md)

# Cohort merging and batch correction

Use `03_merge_batches.R` for existing gene-expression matrices and `03b_merge_from_geo.R` to orchestrate normalization of multiple GEO inputs before merging. Start with its English CLI help; use the shared wrapper. Supply clinical files in the same order as expression files and confirm the sample mapping.

## Input and preprocessing

Matrices have genes in rows and uniquely named samples in columns. Confirm scale and platform compatibility. `--pre` supports auto, none, log2, log2p1, quantile, log2pq and log2p1pq; semicolons specify per-cohort preprocessing. Auto follows the existing naming heuristic: TCG-prefixed columns use log2(x+1); GSM/other data use scale inspection followed by normalization. Names alone do not establish whether an input was already transformed; override the heuristic when provenance requires it.

Duplicate genes can keep the highest row-mean probe (`max`) or first entry. `--gene_case=asis` is case sensitive; `upper` changes IDs and may create duplicates. The optional uppercase scan reports potential overlap without changing data. Intersection is the default; union introduces missing values that downstream methods must handle explicitly. Do not silently equate different gene identifiers.

## Batch and biology

`--method` selects combat, quantile, both or none. Quantile normalization is not a model of batch effects. When both are generated, `--primary` identifies the main exported matrix. ComBat exposes prior, mean-only and reference-batch options. Use a model with an intercept (`model.matrix(~ group)`), not `~0 + group`, when preserving confirmed groups.

Supply `--group_file`, check IDs and group counts, and use `--combat_mod=group` to preserve group. The current interface protects group only; it does not preserve arbitrary additional clinical covariates. Missing groups default to an error; explicit `--group_na=drop` removes samples and must be reported. Fully confounded batch/group designs cannot identify both effects. Downstream WGCNA adjustment cannot recover a clinical signal removed during correction.

## Diagnostics and outputs

Review gene overlap, sample-to-batch/group maps, clinical tables and grouping candidates. Compare PCA, sample distributions and optional densities/correlation heatmaps before and after correction. A visually mixed PCA is insufficient evidence of a valid correction.

`--pca_top`, `--pca_npc`, `--pca_color` and plotting controls limit QC complexity. RSpectra speeds partial PCA; its returned matrices may need explicit dimension names. MASS is optional for confidence ellipses. Missing optional ellipse support must not disable correction or scatter plots.

Main outputs include `_merged.csv`, optional raw/TXT matrices, `_batch_map.csv`, `_clinical.csv`, grouping templates/candidates, overlap and batch-stat reports, QC figures and RData. Inspect the actual output directory (`--dir`). For biological comparison, confirm the contrast after merging and retain a clear audit of excluded samples and correction settings.
