[简体中文](pitfalls.md) | [English](pitfalls.en.md)

# Venn troubleshooting

Exit code 4 means display names are missing; exit code 3 means the preview is waiting for confirmation. Both are intentional gates. Get explicit names, show the printed label/count/color mapping, then use `--labels_confirmed=TRUE`. If names change, repeat confirmation. Do not infer names from filenames.

With `VennDiagram::venn.diagram(filename=NULL)`, canvas height/width/resolution passed to the diagram builder do not open a graphics device. The script opens its own device so those options take effect. `disable.logging=TRUE` disables log creation; its name is easy to misread. Draw only the intended diagram and keep label/fill colors in the same order.

An omitted parameter and an explicit NULL can behave differently. Label angle/distance vectors must have lengths appropriate to the number of sets. Unsupported/extra arguments may be silently ignored, so inspect the result rather than assuming a setting worked.

Outside labels need enough padding and device space. Two/three-set circular diagrams should use square canvases. Five sets are intrinsically dense; shorter confirmed labels, larger dimensions or another visualization may be needed. The default unscaled regions do not encode set size by area.

Check parsed gene columns, duplicates, blanks and case conventions before interpreting intersections. Preserve gene IDs and confirm any normalization with the user. Export membership tables so counts can be checked independently of the picture. Review fonts, multiline labels, transparency and clipping in each requested output format.
