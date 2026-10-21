---
name: geo-data-guide
description: Look up GEO Series accessions and guide users to the actual expression and clinical/sample metadata files; prepare and match local sample annotations before differential analysis. Use when a user provides a GSE number, needs GEO download links, needs to identify GEO files, or needs to organize clinical metadata and sample groups. This skill does not automatically download large expression files. Find verified GEO expression and clinical metadata download links and prepare matched sample groups.
metadata:
  short-description: GEO 表达数据与临床样本信息查询、下载指引和匹配
---

[简体中文](SKILL.md) | [English](SKILL.en.md)

按用户语言选择本文件或英文版；运行提示使用 `--lang=zh|en`（R 使用等号形式）。样本和临床原始值保持原样。


# GEO data and clinical metadata guide

Always guide the user to obtain both the expression data and the sample/clinical metadata needed to interpret and group samples. A series matrix may contain expression values, metadata only, or multiple platforms. Inspect the GEO metadata and official file directory before recommending a download.

## Find files for a GEO Series

Run:

```bash
python "<SKILL_DIR>/scripts/geo_data.py" links GSE152418
```

The report lists verified directory files, direct HTTPS links, any parsed sample fields, and items that could not be verified. Recommend a file based on the actual record, not a filename pattern. Classify supplementary expression files as candidates until the file format and contents confirm what they contain.

For sequencing studies, include the counts candidate and the metadata source. For array studies, include the matrix and platform/sample annotation as applicable. If an independent clinical table carries grouping fields, include it and explain which sample or patient ID connects it to the GEO samples. Ask the user to choose when the series has multiple plausible matrices, platforms, or clinical files. Direct users to SRA/FASTQ only when processed expression data is not available; FASTQ requires a separate quantification workflow.

When metadata is absent from the series matrix, check the series SOFT or MINiML records. If files or metadata cannot be reached, label the link unverified and retain the official GEO page and directory URLs. Do not invent missing values or silently assume that the GEO sample order matches a counts file.

## Prepare and match local files

After the user has downloaded the files, prepare a clinical table and a sample-matching report:

```bash
python "<SKILL_DIR>/scripts/geo_data.py" prepare \
  --expr=counts.tsv.gz \
  --metadata=GSE152418_series_matrix.txt.gz \
  --data-type=counts --outdir=./GSE152418
```

Supported metadata inputs include GEO series matrix, SOFT, MINiML and a tabular clinical file. Supply additional files with repeated `--metadata` options. For an external clinical table, use `--clinical`, `--metadata-key` and `--clinical-key` to specify an explicit join. If expression column names cannot be matched unambiguously to a GSM accession, title or sample ID, provide a two-column sample map with `sample` and `metadata_id` fields.

The command writes `clinical_<prefix>.csv`, `<prefix>_sample_match.csv`, `<prefix>_grouping_candidates.txt`, `<prefix>_group_template.csv`, `<prefix>_analysis_samples.csv` and a JSON input manifest. Treat `match_status` and the grouping report as required checks. Never continue differential analysis when samples are unmatched, ambiguous, assigned more than once, or lack the selected group.

Show candidate fields and sample counts first. Wait for the user to confirm the grouping field, included levels and contrast. Then rerun `prepare` with `--group-col=<field>` and, when needed, `--include-groups=level1,level2`; only these explicit choices populate the analysis group. Rows outside explicitly selected levels are marked `included=false`. Preserve raw metadata values and record the source for every downloaded or supplied file.

## Output contract

The prepared analysis sample table has one row per expression column, preserves all source metadata, and carries the confirmed `group` field for the counts workflow. Report excluded levels, missing fields, unmatched metadata-only samples and repeated participants before analysis. Repeated measurements require an explicit paired design; do not treat technical or repeated samples as independent biological replicates.

The GEO guide provides links and local preparation instructions. It does not fetch large files automatically, choose groups for the user, infer patient matching from row order, or create clinical data that the source did not provide.
