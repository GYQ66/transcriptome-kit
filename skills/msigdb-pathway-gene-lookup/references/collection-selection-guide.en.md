[简体中文](collection-selection-guide.md) | [English](collection-selection-guide.en.md)

# Choosing MSigDB collections

Establish species/tissue/cell type and experiment/design before recommending a scope. Use context already provided; ask only for missing information. Run `gmt_lookup.py guide`, explain two or three relevant use cases per collection, and get the user's selection unless it is already explicit or delegated.

| Collection | Content | Typical use |
|---|---|---|
| H | Hallmark programs | Compact overview of expression-associated processes |
| C1 | Positional sets | Chromosomal-region patterns; not signaling pathways |
| C2 | Curated pathways and signatures | Mechanistic pathway detail and cross-resource comparison |
| C3 | Regulatory targets | Transcription-factor/miRNA target hypotheses |
| C4 | Computational sets | Coexpression modules and neighborhood hypotheses |
| C5 | Ontology/phenotype | GO BP/CC/MF or HPO functional annotation |
| C6 | Oncogenic signatures | Perturbation-derived oncogenic programs, not direct mutation proof |
| C7 | Immunologic signatures | Immune state comparisons; not a substitute for cell-type validation |
| C8 | Cell-type signatures | Cell identity/marker interpretation and composition hypotheses |
| C9 | Perturbation signatures | Responses related to the source perturbation context |

Bulk tumor differential expression often starts with H/C2 and optionally C6. Broader functional annotation can add GOBP. Immune experiments may use C7; cell-type annotation may use C8; regulatory-target questions may use C3. Do not call all retrieved sets canonical signaling pathways.

When scope is delegated, start with `PATHWAY` (H plus curated KEGG/REACTOME/WP/BIOCARTA/PID), add `GOBP` for broad biological-process coverage, or use `H,C2,C5,C7,C8` for an explicitly broad review. Selecting all ten by default can overwhelm interpretation: C5 contains 16,283 sets in the recorded bundle.

Search commands should reflect the selected scope using `--collection`. Exact `show` retrieves a specified ID; check that it belongs to the intended collection. Gene membership does not establish activity, direction or causality. Report species, version and collection in delivered results. See [collection definitions](msigdb-collections.en.md).
