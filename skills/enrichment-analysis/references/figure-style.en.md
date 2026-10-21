[简体中文](figure-style.md) | [English](figure-style.en.md)

# Enrichment figure design

The ORA figure combines pathway labels, a category strip, gene-count markers, colored bars and optional italic gene labels. Use consistent p-value semantics, category colors and ordering. Size the canvas to fit the longest labels and exported gene lists.

The current default is `--mode=even --even_total=20`: distribute across available BP/CC/MF/KEGG (and optional GMT) categories, normally five each when four categories are complete. Deduplicate first, redistribute shortages in BP → CC → MF → KEGG order, and report insufficient supply. `--top`/`--max_terms` do not control even mode. Historical references calling `per_ontology` the default are superseded by this behavior.

`--mode=per_ontology` selects up to `--top` per category; `global` selects by overall adjusted p-value. These modes retain the default `--max_terms=15` cap. `--func_csv` plus a confirmed `--category` provides a functional-direction view; normally show representative pathways only.

Review `--fig_filter` and `--fig_thr`. The script may fall back to available entries when a category has no entries passing its figure filter; disclose that fallback rather than labeling all plotted terms significant. `--dedup_padj` can merge equal adjusted-p-value entries; functional summaries instead use gene overlap. Neither operation changes the original enrichment tables.

`--gene_pos`, `--gene_dy`, gene/category font sizes, auto sizing/width, maximum gene labels, bar dimensions, legend and title controls adjust layout. Text below bars needs enough vertical space. Check label wrapping, italic symbols, category-strip width and output clipping. Use appropriate PDF/PNG/TIFF dimensions and dpi.

GSEA results must use their separate NES bars/curves; the ORA plot rejects NES/setSize tables. Report rank direction and thresholds without claiming causal pathway activation. Show the functional report and wait for the user's figure choice before final plotting.
