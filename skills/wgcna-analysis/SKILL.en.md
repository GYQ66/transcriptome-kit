[简体中文](SKILL.md) | [English](SKILL.en.md)

# WGCNA modules and clinical associations

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Use a gene-by-sample CSV with unique gene IDs in its first column, plus a clinical CSV matching expression column IDs exactly through `sample`. Microarrays need probe annotation and normalized log expression; counts need VST from the bulk RNA-seq workflow. Do not pass raw counts, unannotated probes or single-cell cell matrices directly. Resolve technical replicates first.

Keep the user's confirmed group definitions and clinical coding. Review disease compatibility, batch/group confounding and participant matching before combining cohorts. `03_merge_batches.R --group_file` protects group during correction; the current merge interface does not protect arbitrary additional clinical traits. Downstream adjustment cannot restore biological variation already removed upstream.

```bash
bash <TOOLKIT>/skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R \
  --expr=merged_merged.csv --traits=clinical.csv --categorical=group \
  --adjust=dataset --subject=patient_id --outdir=wgcna_group --lang=en

bash <TOOLKIT>/skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R \
  --expr=merged_tumors.csv --traits=clinical.csv --numeric=age \
  --categorical=sex,grade,stage --adjust=dataset --subject=patient_id \
  --outdir=wgcna_clinical --lang=en
```

`--subset_col=group --subset_value=tumor` restricts samples. `--subject` uses participant-clustered standard errors for repeated/paired observations; patient IDs are not traits. `--adjust` adds association-model covariates (character fields are categorical). Without subject IDs the model uses independent-sample OLS; state that assumption.

## Network and trait settings

Defaults select the 3,000 most variable genes and build a Pearson signed network/TOM, with at most 3,000 genes per block, minimum module size 30, merge height 0.25 and a fixed seed. `--top_genes`, `--min_module_size` and `--merge_height` are adjustable. Do not preselect differential genes and introduce group bias. Inspect the sample tree; outliers are not deleted automatically.

Automatic soft power requires signed R² >= 0.8 and mean connectivity >=1. If none qualifies, the workflow saves the threshold table and stops. An explicit `--power` permits exploratory analysis; report the achieved fit and the reason for that choice. Do not label a failing fit as meeting scale-free criteria.

Use `--numeric` for continuous traits and `--categorical` for categorical traits. Categories are ordered lexically and encoded as one-versus-rest indicators except the first level. Multilevel associations are not direct contrasts against that first level. Ordinal coding needs a user-confirmed numeric mapping. Blanks, `?` and NA remain missing; each test uses its actual complete-case n. Sparse binary levels (<5), fewer than 20 complete samples/participants, constant traits and confounded designs are recorded and skipped. Censored survival time is not an ordinary continuous outcome.

## Results

PDFs include modules, soft thresholds, sample clustering and module-trait associations. `_module_traits.csv` holds partial r, regression effect, P, BH q, n, participant count and status. Binary heatmaps show **both groups**, for example normal and tumor. The complementary column reverses r/effect while keeping P/q/n identical; it is still one independent test. `_module_traits_heatmap.csv` records `display_role` and `tested_trait`; calculate summaries and BH from the original test table.

`_hub_candidates.csv` ranks absolute intramodular kME. Candidates are not validated causal hubs. Grey means unassigned and is excluded from trait tests. BH correction covers non-grey module × trait tests within this run; module colors do not establish correspondence across cohorts. Cross-cohort claims require module preservation analysis.

`_network.rds`, `_parameters.csv`, `_trait_encoding.csv` and `_sessionInfo.txt` retain reproducibility information. Dependencies: WGCNA, data.table, pheatmap and Bioconductor dependencies impute, preprocessCore and GO.db. See the root installation guide.
