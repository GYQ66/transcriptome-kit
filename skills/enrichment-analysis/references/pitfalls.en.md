[简体中文](pitfalls.md) | [English](pitfalls.en.md)

# Enrichment troubleshooting

ORA requires selected genes and an appropriate tested-gene universe. GSEA requires a complete signed ranking; filtering to significant genes invalidates that input. Match species and ID type before conversion and report unmapped/duplicate IDs. Do not treat raw and adjusted p-values as interchangeable.

`--geo_dir` should point to actual differential outputs. Microarray step 02 writes to its working directory; counts uses its declared output directory. Read `_for_enrichment.txt` or supply `--geo_prefix` if several datasets occur. GEO ORA normally avoids filtering `_DEG.csv` again and uses the upstream `change` column; GSEA uses `_all.csv`. RNA-seq ORA needs the full tested results for its default background. Check species explicitly for mouse microarrays.

Bioconductor/CRAN versions must be compatible. Local OrgDb SQLite can be supplied when an annotation package cannot be installed; inspect file validity and supported key types. GMT files must contain actual tab-separated gene sets. Empty enrichment output may reflect ID mismatch, too-small overlaps or cutoffs; report the reason instead of fabricating plots.

Live KEGG requests can fail or change; use a documented local GMT fallback when appropriate and record its version. Fix the GSEA random seed and report permutation/precision settings. Zero p-values from limited precision need interpretation, not manual replacement with favorable values.

Keep ORA and GSEA output naming separate. NES/setSize tables do not belong in `03_enrich_plot.R`. The functional rule table may leave terms unassigned; preserve them and export the rules used. Gene-overlap redundancy reduction is not an additional significance test.

Default ORA plotting is balanced even allocation, with documented shortage redistribution. Other modes retain their caps. Figure-filter fallback and deduplication must be visible in the report. Get the user's choice after `04_enrich_summary.R`, and inspect final fonts, labels and clipping. See [figure design](figure-style.en.md).
