[简体中文](SKILL.md) | [English](SKILL.en.md)

# Venn diagrams for two to five gene sets

Use `--lang=en` for built-in runtime messages, or set `TRANSCRIPTOME_KIT_LANG=en`. Preserve original sample names, clinical fields/values and gene IDs. R/Bash use `--lang=en` with an equals sign.

Create two-to-five-set Venn/Euler diagrams and export region membership. Inputs can be gene lists, selected table columns or groups from a long table. The user must explicitly supply each display name and confirm the final mapping before plotting.

## Naming and confirmation gates

Missing names cause exit code **4** and a list of files/sets awaiting labels. Do not infer labels from filenames. With names supplied, the initial run prints the display-name/gene-count/color mapping and exits **3** without a figure. Share that exact mapping with the user; only after confirmation rerun with `--labels_confirmed=TRUE`.

The labels file is checked across invocations. If a name changes, repeat the preview and confirmation. Do not bypass review by adding the confirmation flag immediately after changing labels. These exit codes are expected workflow states.

```bash
SK=<TOOLKIT>/skills/venn-diagram/scripts
bash "$SK/run_venn.sh" --set="Treatment=genes_A.txt" --set="Control=genes_B.txt" --outdir=./venn --prefix=study --lang=en
# After the user confirms the printed mapping:
bash "$SK/run_venn.sh" --set="Treatment=genes_A.txt" --set="Control=genes_B.txt" --outdir=./venn --prefix=study --labels_confirmed=TRUE --export_members=TRUE --lang=en
```

Use `--set=<label>=<file>` two to five times. Long-table input uses `--table`, `--by`, required `--by_levels`, and optional `--gene_col`. Confirm requested levels rather than auto-selecting them. Labels can contain `\n` for line breaks; set sizes are appended automatically.

## Figures and outputs

The default follows the reference style: unscaled regions, outside labels, translucent fills and numbers inside circles. Figure area is not proportional to set size. Keep square canvases for circular two/three-set diagrams. Five-set figures are inherently dense; discuss a different presentation if labels become unreadable.

PDF/PNG are supported with optional TIFF/SVG, canvas size, dpi, transparent background, fill/outline, font, label angle/distance and percentage controls. The script opens devices explicitly so size/dpi settings take effect. Keep label and fill colors aligned; inspect padding and cropping. `disable.logging=TRUE` avoids VennDiagram log litter.

Exports include figures, confirmed labels, set summaries and optional per-region genes. Use `--lang=en --help` for exact options. See [troubleshooting](references/pitfalls.en.md).
