[简体中文](nature-figure-style.md) | [English](nature-figure-style.en.md)

# Microarray figure styles

`--fig_style=classic|nature` selects presentation. Style must not change normalization, differential testing, contrast direction or thresholds. Confirm group definitions before polishing figures.

Use a coherent palette, readable axes, limited grid lines and consistent group colors across PCA, boxplots, heatmaps and volcanoes. Match axis labels and units to the data scale. Keep plot text ASCII English for the existing PDF devices; preserve source sample IDs and clinical values in result tables.

Figure size can be set in inches or with millimeter overrides. PCA/boxplot and heatmap dimensions have separate options. Large sample sets require larger panels or hidden sample labels; adding labels to every point can obscure the structure. Review color grouping and legend order explicitly.

Heatmaps typically scale by row; remove/handle zero-variance rows before scaling, and label the scale as a z score. Clustering must not be interpreted as a supervised significance test. Check that annotation rows align with expression columns and that ordering is preserved after PCA implementations that drop dimension names.

Volcano plots can use the suite's classic/unified or optional enhanced style. State whether significance uses raw or adjusted p-values and show the actual logFC cutoff. Do not change significance thresholds solely to improve the picture. Check clipping of extreme p-values and label selected genes transparently.

Use PDF for vector delivery and PNG/TIFF at the requested dpi. Base PDF may not support Arial without registration; use a supported sans family or an appropriate device. Optional ComplexHeatmap/circlize, patchwork, EnhancedVolcano, ragg and svglite dependencies are needed only for their styles/formats. Open exported figures and inspect clipping, glyphs, annotation alignment and legend mapping before delivery.
