[简体中文](SKILL.md) | [English](SKILL.en.md)

# Transcriptome analysis router

Use this suite to obtain GEO expression and clinical/sample information, prepare confirmed groups, route microarrays or bulk RNA-seq counts to differential expression, and connect enrichment, survival, STRING, WGCNA and Venn workflows.

Read the selected subskill's `SKILL.en.md` before execution. Chinese instructions remain in the matching `SKILL.md`. Set `--lang=en` for runtime messages, or `TRANSCRIPTOME_KIT_LANG=en` for subsequent commands. Preserve sample IDs, clinical values, gene IDs, file fields and command parameters. See [language settings](docs/LANGUAGE.en.md).

## Workflow

| Stage | Skill | Input and output |
|---|---|---|
| Data and clinical preparation | [geo-data-guide](skills/geo-data-guide/SKILL.en.md) | GSE/local data → verified links, clinical table, sample matching, grouping template |
| Microarray differential expression | [geo-microarray-analysis](skills/geo-microarray-analysis/SKILL.en.md) | Probes → annotated normalized expression, limma `_all.csv` / `_DEG.csv` |
| Counts differential expression | [bulk-rnaseq-analysis](skills/bulk-rnaseq-analysis/SKILL.en.md) | Raw counts + confirmed samples → DESeq2 tables and VST |
| Functional interpretation | [enrichment-analysis](skills/enrichment-analysis/SKILL.en.md) | Differential tables → ORA/GSEA, functional report and figures |
| Offline pathway lookup | [msigdb-pathway-gene-lookup](skills/msigdb-pathway-gene-lookup/SKILL.en.md) | Pathway names or genes → bidirectional queries |
| Survival | [survival-km-analysis](skills/survival-km-analysis/SKILL.en.md) | Expression/score + outcomes → KM, Cox and decision records |
| Protein interaction | [string-ppi-network](skills/string-ppi-network/SKILL.en.md) | Genes with optional logFC → PPI figures and layout editor |
| Coexpression | [wgcna-analysis](skills/wgcna-analysis/SKILL.en.md) | Normalized/VST matrix + clinical traits → modules, association tables, PDFs |
| Intersections | [venn-diagram](skills/venn-diagram/SKILL.en.md) | Two to five gene sets → Venn figures and region tables |

Run only stages needed for the question. GEO series matrices may contain metadata without expression; verify the actual files. Raw reads need upstream quantification; TPM/FPKM must not be treated as raw counts.

## Required user decisions

Before differential analysis, show grouping candidates and wait for the user's selected field, included levels, contrast direction and pairing. Before enrichment figures, share the functional summary and wait for figure mode A (balanced overview) or B (a functional category). Venn display names must also be explicitly supplied and confirmed.

## Handoffs

`<prefix>_for_enrichment.txt` connects differential expression to enrichment through `--geo_dir=<output-directory>`. `_all.csv` holds all tested genes; `_DEG.csv` holds selected genes. The GEO guide's `<prefix>_analysis_samples.csv` holds expression sample IDs, confirmed groups and clinical fields for counts analysis. Preserve raw values and provenance.

```bash
python check_env.py --lang=en --no-download
python skills/geo-data-guide/scripts/geo_data.py links GSE152418 --lang=en
python skills/geo-data-guide/scripts/geo_data.py prepare --expr=counts.tsv.gz --metadata=GSE152418_series_matrix.txt.gz --data-type=counts --outdir=./input --lang=en
```

Review the sample report and confirm groups before adding `--group-col` and `--include-groups`. Then follow the relevant subskill. For multiple cohorts, review disease/platform compatibility, ID alignment and batch/group confounding before correction. Preserve biological variables in the correction design; downstream adjustment cannot recover signal already removed upstream.

## Environment

Python 3.8+ and standard library suffice for GEO preparation and MSigDB lookup. Seven skills require R 4.2+ and workflow-specific packages. Use Bash wrappers for R discovery and Windows environment handling. Ten GMT files are bundled. Check dependencies before analysis; do not accept download or installation prompts on the user's behalf. See [INSTALL.en.md](INSTALL.en.md).
