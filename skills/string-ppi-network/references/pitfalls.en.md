[简体中文](pitfalls.md) | [English](pitfalls.en.md)

# STRING troubleshooting

Use `run_string.sh` and keep shared resources at their installed relative paths. Verify R dependencies, network access, organism taxon ID and STRING version. A package-built-under-another-version message can be informational; a nonzero exit or crash requires investigation and verification of all expected artifacts.

Inspect aliases before replacing gene symbols. Automatic corrections can map a name to a different biological target; use `--alias_fix=none` when needed. Report unmapped genes explicitly. API and STRINGdb engines can differ in transport/dependencies; retain the chosen engine in provenance.

Confidence cutoffs, added neighbors and pruning change the graph. If it becomes empty, inspect mapping and filtering rather than silently lowering the cutoff. Disconnected components may be expected. Distinguish added nodes from user inputs and nodes without logFC from measured differential proteins.

For layouts, retain the seed and check whether supplied position IDs cover all final nodes. Manual coordinates plus fallback coordinates are a mixed layout. Reusing old positions after changing the gene list may leave nodes uncovered. Avoid overlapping labels and compare explicit logFC color limits across panels.

Use supported graphics devices/fonts for PDF/SVG/PNG. Inspect edge-width range, legend mapping, labels and clipping. Save editor positions and rerun the static export instead of treating a browser view as the final reproducible figure. See [methods](methodology.en.md).
