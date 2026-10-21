---
name: bulk-rnaseq-analysis
description: Analyze bulk RNA-seq raw gene counts with DESeq2 using confirmed sample groups and clinical covariates. Use when users have an integer gene-by-sample counts matrix and sample metadata, including data prepared by geo-data-guide. TPM/FPKM are not valid inputs for DESeq2; use normalized expression only for applicable downstream analysis. Analyze bulk RNA-seq integer gene counts with DESeq2 and confirmed clinical sample groups.
metadata:
  short-description: Bulk RNA-seq raw counts differential expression with clinical covariates
---

[简体中文](SKILL.md) | [English](SKILL.en.md)

按用户语言选择本文件或英文版；运行提示使用 `--lang=zh|en`（R 使用等号形式）。样本和临床原始值保持原样。


# Bulk RNA-seq count analysis

This skill analyzes bulk RNA-seq gene counts. It accepts local counts files and sample sheets prepared by `geo-data-guide`. Confirm the clinical grouping field, included sample groups and contrast before running differential analysis. Check the sample matching report and use a paired design when the same patient contributes repeated samples.

## Input contract

- Counts: gene IDs in the first column; one uniquely named sample per remaining column. Ensembl, gene-symbol and Entrez IDs are supported (auto-detected by default; set `--id_type` when needed). Values must be non-negative integers, not TPM, FPKM, log counts or rounded abundance estimates.
- Sample file: one row per expression sample, including exact `sample` IDs, confirmed `group` and `included` status. It may also contain numeric or categorical clinical covariates.
- Contrast: the selected group column and both levels, in numerator then denominator order.
- Design: defaults to `~ group`. Add covariates from the sample file, for example `~ batch + group` or `~ patient_id + group` for matched pairs.

Resolve duplicate gene IDs, missing covariates, ambiguous sample matches and confounded designs before running. Each contrast level needs at least two biological replicates. Do not treat technical replicates as independent samples.

## Run

```bash
bash "<TOOLKIT>/skills/bulk-rnaseq-analysis/scripts/run_rnaseq.sh" \
  --counts=counts.tsv.gz \
  --sample_file=GSE152418_analysis_samples.csv \
  --contrast=group,Severe,Moderate \
  --design='~ group' --species=human \
  --outdir=./rnaseq --prefix=GSE152418
```

Use `--species` when the sample metadata does not identify one supported organism. For a paired design, include the patient ID in the sample file and specify `--design='~ patient_id + group'`. The script checks that count columns and sample IDs form an exact one-to-one match and refuses TPM/FPKM or non-integer input.

## Results and downstream handoff

- `<prefix>_all.csv`: all tested genes with stable ID, SYMBOL where mapped, log2 fold change, Wald statistic, raw p-value, BH-adjusted p-value and direction.
- `<prefix>_DEG.csv`: genes passing the default `padj <= 0.05` and `abs(log2FoldChange) >= 1` thresholds.
- `<prefix>_vst_expression.csv`: variance-stabilized expression for PCA, heatmap and compatible downstream analyses; it is not the raw count matrix.
- `<prefix>_PCA.pdf`, `<prefix>_volcano.pdf`, `<prefix>_heatmap.pdf` and `<prefix>_analysis_samples_used.csv`.
- `<prefix>_for_enrichment.txt`: handoff metadata for the suite's enrichment scripts, with the full tested-gene results available for GSEA and the DEG file for ORA/PPI.

Always report sample counts per group, the chosen formula and contrast, count-filter and significance thresholds, unmapped gene IDs and any explicitly excluded samples. Do not interpret TPM/FPKM as input counts or describe enrichment direction as causal pathway activation.
