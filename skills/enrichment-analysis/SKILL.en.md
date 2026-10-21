[简体中文](SKILL.md) | [English](SKILL.en.md)

# ORA, GSEA and enrichment figures

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Use ORA for a selected gene list and GSEA for all tested genes ranked by a signed statistic. Never substitute significant genes for the full GSEA ranking. Confirm species, identifier type, comparison direction and the tested-gene background.

## Workflow and required figure decision

```bash
SK=<TOOLKIT>/skills/enrichment-analysis/scripts
bash "$SK/run_enrich.sh" 01_enrich_ora.R --geo_dir=./differential --gmt_sets=H --direction=all,up,down --lang=en
bash "$SK/run_enrich.sh" 02_enrich_gsea.R --geo_dir=./differential --gmt_sets=H --plot=TRUE --lang=en
bash "$SK/run_enrich.sh" 04_enrich_summary.R --in_dir=./differential/enrich --prefix=study --direction=all,up,down --lang=en
```

Share `_func_report.txt` and wait for the user's figure choice: A, a balanced overview; or B, a selected functional category. Then run `03_enrich_plot.R`. Do not select a functional direction silently.

```bash
bash "$SK/run_enrich.sh" 03_enrich_plot.R --in_dir=./differential/enrich --prefix=study --direction=all --mode=even --lang=en
```

The default `even` mode requests `--even_total=20`, distributed across available BP/CC/MF/KEGG and optional GMT categories. With four complete categories it selects five each. Deduplicate before allocation; redistribute shortages in BP → CC → MF → KEGG order, and report insufficient supply. `--top` and `--max_terms` do not control even mode. `global` and `per_ontology` remain available and use the default `--max_terms=15` cap.

For a category view supply `--func_csv=<summary-pathways.csv> --category=<confirmed-category>`, normally keeping `--use_representative=TRUE`. GSEA tables (NES/setSize) are rejected by the ORA figure script. Use GSEA's own NES bars and optional curves (`--curve=N`) instead of mixing the two methods.

## Upstream handoff

`--geo_dir` reads `<prefix>_for_enrichment.txt`. Use `--geo_prefix` when multiple prefixes occur, or supply `--geo_manifest` directly. ORA normally uses `_DEG.csv`, preserves upstream `change` directions and avoids filtering selected genes a second time. GSEA uses `_all.csv`. Explicit `--deg` overrides automatic file selection.

The GEO microarray step 02 writes into its current working directory. Locate the actual manifest; do not assume it has an `--outdir` option. Microarray manifests default to human; set `--species=mouse` explicitly for mouse arrays. Counts manifests carry their analysis species. Default RNA-seq ORA uses the full tested results as background; do not replace them with the selected list.

Direct inputs include `--gene_list`, `--deg`, explicit column names and `--universe`. Supported annotations include OrgDb packages or `--orgdb_sqlite`; local GMT avoids an online pathway dependency. Review ID conversion and unmapped genes.

## Statistics and outputs

ORA writes full tested tables and significance flags, with optional significant-only exports. GSEA ranks by logFC or an explicit statistic, fixes the seed and exposes permutation/precision options. Report the actual p/q thresholds and ranking statistic. NES sign describes enrichment along the ranking; it is not causal evidence of pathway activation.

The functional summary classifies significant pathways with a rule table and removes redundant pathways within categories using gene-set overlap. Record the rules used; unassigned pathways remain visible. Rule category labels are data and retain their original form in both runtime languages.

Run each script with `--lang=en --help=TRUE` for exact options. See [troubleshooting](references/pitfalls.en.md) and [figure style](references/figure-style.en.md).
