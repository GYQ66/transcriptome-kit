# End-to-end regression test for separate GO & KEGG high-aesthetics lollipop plots.
source("skills/enrichment-analysis/scripts/lib_enrich_common.R", encoding = "UTF-8")
source("skills/enrichment-analysis/scripts/lib_enrich_lollipop.R", encoding = "UTF-8")

# 1. Pure-R helper checks (ratio parsing, label wrapping, zero p-value floor, selection)
stopifnot(abs(.parse_ratio_vec("15/300") - 0.05) < 1e-12,
          is.na(.parse_ratio_vec("bad")),
          grepl("\n", .wrap_pathway_label("KEGG_MEDICUS_REFERENCE_PI3K_AKT_MTOR_SIGNALING_PATHWAY_EXTENDED", 28L)),
          is.finite(.safe_neglog10(0)))

# 2. End-to-end 03_enrich_plot.R --lollipop_only=TRUE (requires ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  tmp <- tempfile("enrich-lolli-")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  go_df <- data.frame(
    ONTOLOGY = c("BP", "BP", "BP", "CC", "CC", "MF", "MF"),
    ID = paste0("GO:000000", 1:7),
    Description = c(
      "extracellular matrix organization",
      "leukocyte migration",
      "immune response-activating signaling pathway",
      "collagen-containing extracellular matrix",
      "extracellular matrix organization",  # intentional duplicate across BP/CC
      "extracellular matrix structural constituent",
      "integrin binding"
    ),
    GeneRatio = c("24/200", "19/200", "15/200", "22/200", "14/200", "16/200", "12/200"),
    pvalue = c(1e-12, 1e-9, 1e-6, 1e-11, 1e-5, 1e-8, 1e-4),
    p.adjust = c(1e-10, 1e-7, 1e-4, 1e-9, 1e-3, 1e-6, 1e-2),
    qvalue = c(1e-10, 1e-7, 1e-4, 1e-9, 1e-3, 1e-6, 1e-2),
    Count = c(24, 19, 15, 22, 14, 16, 12),
    geneID = rep("1/2/3", 7),
    geneName = rep("COL1A1/FN1/MMP9", 7),
    stringsAsFactors = FALSE
  )
  kegg_df <- data.frame(
    ONTOLOGY = rep("KEGG", 4),
    ID = c("hsa04512", "hsa04510", "KEGG_PI3K_AKT_SIGNALING_PATHWAY", "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION"),
    Description = c(
      "ECM-receptor interaction",
      "Focal adhesion",
      "KEGG_PI3K_AKT_SIGNALING_PATHWAY",
      "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION"
    ),
    GeneRatio = c("18/150", "21/150", "25/150", "16/150"),
    pvalue = c(1e-10, 1e-8, 1e-7, 1e-5),
    p.adjust = c(1e-8, 1e-6, 1e-5, 1e-3),
    qvalue = c(1e-8, 1e-6, 1e-5, 1e-3),
    Count = c(18, 21, 25, 16),
    geneID = rep("1/2/3", 4),
    geneName = rep("COL1A1/ITGB1/AKT1", 4),
    stringsAsFactors = FALSE
  )
  write.csv(go_df, file.path(tmp, "DEMO_GO_all.csv"), row.names = FALSE)
  write.csv(kegg_df, file.path(tmp, "DEMO_KEGG_all.csv"), row.names = FALSE)

  exe <- file.path(R.home("bin"), "Rscript.exe")
  if (!file.exists(exe)) exe <- file.path(R.home("bin"), "Rscript")
  st <- system2(exe, c(
    "skills/enrichment-analysis/scripts/03_enrich_plot.R",
    paste0("--in_dir=", tmp), "--prefix=DEMO", "--direction=all", "--db=GO,KEGG",
    "--lollipop_only=TRUE", "--format=pdf,png", "--dpi=150"
  ))
  stopifnot(
    st == 0L,
    file.exists(file.path(tmp, "DEMO_enrich_all_GO_lollipop.pdf")),
    file.info(file.path(tmp, "DEMO_enrich_all_GO_lollipop.pdf"))$size > 1000,
    file.exists(file.path(tmp, "DEMO_enrich_all_GO_lollipop.png")),
    file.info(file.path(tmp, "DEMO_enrich_all_GO_lollipop.png"))$size > 1000,
    file.exists(file.path(tmp, "DEMO_enrich_all_GO_lollipop_terms.csv")),
    file.exists(file.path(tmp, "DEMO_enrich_all_KEGG_lollipop.pdf")),
    file.info(file.path(tmp, "DEMO_enrich_all_KEGG_lollipop.pdf"))$size > 1000,
    file.exists(file.path(tmp, "DEMO_enrich_all_KEGG_lollipop.png")),
    file.info(file.path(tmp, "DEMO_enrich_all_KEGG_lollipop.png"))$size > 1000,
    file.exists(file.path(tmp, "DEMO_enrich_all_KEGG_lollipop_terms.csv"))
  )

  # Also test log10padj fallback when GeneRatio is absent and KEGG-only input
  kegg_no_ratio <- kegg_df[, setdiff(names(kegg_df), "GeneRatio")]
  write.csv(kegg_no_ratio, file.path(tmp, "NR_KEGG_up.csv"), row.names = FALSE)
  st2 <- system2(exe, c(
    "skills/enrichment-analysis/scripts/03_enrich_plot.R",
    paste0("--in_dir=", tmp), "--prefix=NR", "--direction=up", "--db=KEGG",
    "--lollipop_only=TRUE", "--format=pdf"
  ))
  stopifnot(
    st2 == 0L,
    file.exists(file.path(tmp, "NR_enrich_up_KEGG_lollipop.pdf")),
    !file.exists(file.path(tmp, "NR_enrich_up_GO_lollipop.pdf"))
  )
  cat("PASS: GO & KEGG separate lollipop E2E (PDF/PNG/CSV, BP/CC/MF facets, duplicate descriptions, underscore wrap, log10padj fallback)\n")
} else {
  cat("PASS: pure-R lollipop helpers (ggplot2 not installed for PDF/PNG rendering)\n")
}
