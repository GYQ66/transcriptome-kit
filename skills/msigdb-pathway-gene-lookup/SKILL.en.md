[简体中文](SKILL.md) | [English](SKILL.en.md)

# Offline MSigDB pathway and gene lookup

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Use the bundled GMT files to answer which genes belong to a pathway and which pathways contain a gene. Python 3.8+ and the standard library suffice.

The recorded bundle is MSigDB v2026.1.Hs, H and C1–C9 symbols GMT: **35,361 gene sets, 43,633 unique genes and 4,113,934 entries**, about 29 MB. It builds a local SQLite index once. Query timing depends on the environment; historical timings are not a performance guarantee.

## Select scope before searching

Establish organism/tissue/cell type and experiment/design from the user's context. Ask for missing information together; do not repeat questions already answered. Then run the guide and show two or three relevant use cases per recommended collection. Wait for the user's collection choice unless that choice or delegation is already explicit.

```bash
python <SKILL_DIR>/scripts/gmt_lookup.py guide "human liver cancer bulk rna-seq" --lang=en
```

H contains compact hallmark programs; C2 contains curated pathways and signatures; C6 contains oncogenic signatures. C1 is positional, C3 regulatory targets, C4 computational sets, C5 ontology/phenotype, C7 immunologic signatures, C8 cell-type signatures and C9 perturbation signatures. These categories are not interchangeable evidence of signaling activity.

When selection is delegated, `PATHWAY` is the general curated-pathway scope; `PATHWAY,GOBP` adds biological processes. `H,C2,C5,C7,C8` is a broader compromise. Avoid selecting all ten without a reason: C5 alone has 16,283 sets. See [collection selection](references/collection-selection-guide.en.md).

## Commands

```bash
python <SKILL_DIR>/scripts/gmt_lookup.py list --lang=en
python <SKILL_DIR>/scripts/gmt_lookup.py find "TNF signaling" --collection PATHWAY -n 10 --lang=en
python <SKILL_DIR>/scripts/gmt_lookup.py show HALLMARK_APOPTOSIS --lang=en
python <SKILL_DIR>/scripts/gmt_lookup.py gene TP53,EGFR --collection H,C2 --mode=union --lang=en
python <SKILL_DIR>/scripts/gmt_lookup.py build --lang=en
```

`find` supports keyword ranking, `--exact`, collection/file filters, preview limits, CSV/GMT exports and table/JSON/genes output. `show` retrieves an exact set ID. `gene --mode=intersect` finds shared memberships rather than a union. Report selected collection/version and distinguish name matches from biological inference. Confirm membership does not establish activity, direction or causality.

Data resolution is `--data-dir`, `MSIGDB_DIR`, config, then bundled data. `--db`/`MSIGDB_INDEX` select an index. Read-only data folders fall back to a user cache; GMT fingerprint changes trigger rebuilding. `--keep-dups` exposes non-primary versions; default queries avoid duplicate set IDs. Never localize IDs or JSON/CSV field names.

See [collection definitions](references/msigdb-collections.en.md). Use `--help` or subcommand `--help` for the full option list.
