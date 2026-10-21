[简体中文](methodology.md) | [English](methodology.en.md)

# STRING network methods

Map submitted genes to the selected organism and STRING version before interpreting the graph. Record aliases, unmapped genes, confidence threshold, network type and engine. Default confidence is 400; lower thresholds trade specificity for connectivity. A missing edge is not proof of no biological relationship.

Adding neighbors introduces proteins outside the submitted list. Pruning for available logFC changes graph coverage; retain counts and the mapping audit. Network enrichment or high degree does not establish causality. A disconnected graph can be a real result of the chosen evidence and threshold.

Seeded layouts make figures reproducible. Layout changes move nodes without changing edges. Manual coordinates override covered nodes and use seeded fallback for uncovered nodes; verify exact node coverage before calling a figure fully manual.

Color logFC consistently and state explicit limits for comparable panels. Edge widths and confidence must have clear scales; do not let strong styling imply statistical validation. Export mapping/network tables and the report alongside PDF/PNG/SVG. Open the output and check labels, clipping, colors and coordinate coverage.

The HTML editor is an offline layout aid for the generated graph. Save positions and pass them through `--positions` for reproducible static exports. Keep user data separate from translated editor labels. See [troubleshooting](pitfalls.en.md).
