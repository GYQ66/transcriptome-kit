[简体中文](SKILL.md) | [English](SKILL.en.md)

# STRING protein interaction networks

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Query STRING for a gene list, build a network and export styled figures and an interactive layout editor. Accept genes directly, from a file or from a differential-expression table with optional logFC. Report mapping failures and any automatically added neighbors.

```bash
SK=<TOOLKIT>/skills/string-ppi-network/scripts
bash "$SK/run_string.sh" 01_string_network.R --lang=en --help
```

Input modes are `--genes=A,B,C`, `--gene_file=<file>` and `--table=<table>`. Inspect the current help for gene/logFC column options, organism taxon ID, STRING version, network type, confidence score, alias corrections, pruning, layout and export controls. Default confidence is 400; record deliberate threshold changes instead of optimizing the network's appearance silently.

## Required checks

Check organism and identifier mappings first. Alias substitution can change biological meaning; report substitutions and unmapped genes. `--alias_fix=none` disables automatic corrections. `--add_nodes>0` may introduce proteins outside the input list; distinguish them in the report. A disconnected graph may reflect the queried topology.

Keep `--seed` fixed for reproducible layouts. Layout changes do not change network edges. Review color limits when comparing panels; an automatic logFC scale may differ across datasets. Check whether pruning removes nodes without logFC and report the resulting node/edge counts.

## Layout editor and exports

The HTML editor lets the user move nodes and export positions. Feed saved positions back with the documented `--positions` option. Check node coverage: unmatched nodes use seeded fallback positions, so a manual layout can still contain automatically placed nodes. Inspect final labels, edge widths, color limits and clipping in PDF/PNG/SVG exports.

Use the shared Bash wrapper on Windows, macOS and Linux. Core packages include igraph, ggraph, ggplot2, tidygraph and graphlayouts; STRINGdb is needed only for its engine. Check network access for live queries and preserve input/provenance. A nonzero exit or crash requires investigation and output verification.

See [methodology](references/methodology.en.md) and [troubleshooting](references/pitfalls.en.md).
