# Unit & boundary regression checks for immune-infiltration (base R only).
source("skills/immune-infiltration/scripts/lib_immune.R", encoding = "UTF-8")

expect_error <- function(expr, pattern) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  stopifnot(inherits(e, "error"), grepl(pattern, conditionMessage(e), ignore.case = TRUE))
}

tmp <- tempfile("immune-test-")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

# 1. Expression validation: Ensembl IDs, Affy probes, duplicates, non-finite values
set.seed(123)
genes_ok <- paste0("GENE", seq_len(120))
samples <- paste0("S", seq_len(12))
mat_log2 <- matrix(runif(120 * 12, 2, 12), nrow = 120, dimnames = list(genes_ok, samples))
f_ok <- file.path(tmp, "expr_log2.csv")
write.csv(cbind(gene = genes_ok, as.data.frame(mat_log2)), f_ok, row.names = FALSE)
m_read <- immune_read_expression(f_ok)
stopifnot(identical(dim(m_read), c(120L, 12L)), identical(rownames(m_read), genes_ok), identical(colnames(m_read), samples))

f_ensg <- file.path(tmp, "expr_ensg.csv")
write.csv(cbind(gene = sprintf("ENSG%011d", seq_len(120)), as.data.frame(mat_log2)), f_ensg, row.names = FALSE)
expect_error(immune_read_expression(f_ensg), "Ensembl")

f_probe <- file.path(tmp, "expr_probe.csv")
write.csv(cbind(gene = paste0(seq_len(120), "_at"), as.data.frame(mat_log2)), f_probe, row.names = FALSE)
expect_error(immune_read_expression(f_probe), "probe")

f_dup <- file.path(tmp, "expr_dup.csv")
write.csv(cbind(gene = c("TP53", "TP53", genes_ok[3:120]), as.data.frame(mat_log2)), f_dup, row.names = FALSE)
expect_error(immune_read_expression(f_dup), "duplicate")

# 2. Scale detection & method-specific scale preparation
stopifnot(immune_detect_scale(mat_log2)$inferred == "log2")
prep_cs <- immune_prepare_expr_for_method(mat_log2, "cibersort", input_scale = "auto", allow_unlog = TRUE)
stopifnot(prep_cs$audit$action == "unlog2_2x_minus_1", all(prep_cs$expr >= 0), max(prep_cs$expr) > 100)
expect_error(immune_prepare_expr_for_method(mat_log2, "cibersort", input_scale = "auto", allow_unlog = FALSE), "allow_unlog")

mat_counts <- matrix(rpois(120 * 12, lambda = 200), nrow = 120, dimnames = list(genes_ok, samples))
stopifnot(immune_detect_scale(mat_counts)$inferred == "counts_like")
expect_error(immune_prepare_expr_for_method(mat_counts, "epic", input_scale = "auto"), "raw integer counts")

mat_sparse_counts <- matrix(0, nrow = 120, ncol = 12, dimnames = list(genes_ok, samples))
mat_sparse_counts[1, 1] <- 500
stopifnot(immune_detect_scale(mat_sparse_counts)$inferred == "counts_like")
expect_error(immune_prepare_expr_for_method(mat_sparse_counts, "cibersort", input_scale = "auto"), "raw integer counts")

mat_neg <- matrix(rnorm(120 * 12), nrow = 120, dimnames = list(genes_ok, samples))
expect_error(immune_prepare_expr_for_method(mat_neg, "quantiseq", input_scale = "auto"), "negative")

mat_tpm <- matrix(runif(120 * 12, 0, 500), nrow = 120, dimnames = list(genes_ok, samples))
prep_mcp <- immune_prepare_expr_for_method(mat_tpm, "mcpcounter", input_scale = "auto")
stopifnot(prep_mcp$audit$action == "log2_x_plus_1", max(prep_mcp$expr) < 10)

# 3. GMT parsing
f_gmt <- file.path(tmp, "immune.gmt")
writeLines(c(
  "CD8_T_cells\tdesc\tCD8A\tCD8B\tGZMB\tPRF1\tIFNG",
  "B_cells\tdesc\tCD19\tMS4A1\tCD79A\tCD79B\tPAX5"
), f_gmt)
gsets <- immune_read_gmt(f_gmt)
stopifnot(identical(names(gsets), c("CD8_T_cells", "B_cells")), length(gsets$CD8_T_cells) == 5L)

# 4. Compositional eligibility & CIBERSORT QC column stripping
stopifnot(immune_is_compositional("cibersort"), immune_is_compositional("epic"),
          immune_is_compositional("quantiseq"), immune_is_compositional("omnideconv"),
          !immune_is_compositional("xcell"), !immune_is_compositional("ssgsea"),
          !immune_is_compositional("mcpcounter"), !immune_is_compositional("estimate"),
          !immune_is_compositional("cibersort_abs"))

mock_cs <- data.frame(
  sample = samples[1:4],
  T_cells_CD8_CIBERSORT = c(0.2, 0.3, 0.4, 0.5),
  Macrophages_M1_CIBERSORT = c(0.1, 0.2, 0.1, 0.05),
  `P-value_CIBERSORT` = c(0.01, 0.02, 0.12, 0.03),
  Correlation_CIBERSORT = c(0.7, 0.6, 0.4, 0.8),
  RMSE_CIBERSORT = c(0.5, 0.6, 0.9, 0.4),
  `Absolute_score_(sig_score)_CIBERSORT` = c(1.2, 1.4, 1.1, 1.3),
  check.names = FALSE
)
sp <- immune_strip_qc_cols(mock_cs)
stopifnot(identical(sp$cell_cols, c("T_cells_CD8_CIBERSORT", "Macrophages_M1_CIBERSORT")),
          length(sp$qc_cols) == 4L)
stopifnot(immune_is_compositional("bayesprism"), immune_is_compositional("cibersortx"),
          !immune_is_compositional("cibersort_abs"), !immune_is_compositional("xcell"))

# 5. Group alignment (shuffled order + case-insensitive NA normalization)
meta2 <- data.frame(
  sample = rev(samples),
  group = rev(c(rep("control", 5), rep("case", 5), "na", "NaN")),
  stringsAsFactors = FALSE
)
al2 <- immune_align_groups(meta2, samples)
stopifnot(identical(al2$sample, samples), sum(is.na(al2$group)) == 2L,
          setequal(na.omit(al2$group), c("control", "case")))
expect_error(immune_align_groups(rbind(meta2, meta2[1, ]), samples), "duplicate")
expect_error(immune_align_groups(meta2[-1, ], samples), "does not cover")

# 6. Group comparison: 2 groups (control & case both retained) and 3 groups (Control/Mild/Severe all retained)
score_mat <- matrix(
  c(
    0.10, 0.12, 0.15, 0.11, 0.14, 0.60, 0.65, 0.70, 0.62, 0.68, 0.20, 0.30,
    0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50
  ),
  nrow = 12, ncol = 2,
  dimnames = list(samples, c("CD8_T", "Const_Cell"))
)
cmp2 <- immune_compare_groups(score_mat, al2$group, group_order = c("control", "case"))
stopifnot(identical(cmp2$levels, c("control", "case")),
          all(c("n_control", "median_control", "n_case", "median_case") %in% names(cmp2$stats)),
          cmp2$stats$status[1] == "ok", cmp2$stats$p[1] < 0.02, cmp2$stats$effect[1] > 0.9,
          cmp2$stats$status[2] == "constant", is.null(cmp2$pairwise))

g3 <- c(rep("Control", 4), rep("Mild", 4), rep("Severe", 4))
cmp3 <- immune_compare_groups(score_mat, g3, group_order = c("Control", "Mild", "Severe"))
stopifnot(identical(cmp3$levels, c("Control", "Mild", "Severe")),
          all(c("median_Control", "median_Mild", "median_Severe") %in% names(cmp3$stats)),
          cmp3$stats$test[1] == "kruskal_wallis",
          !is.null(cmp3$pairwise), nrow(cmp3$pairwise) == 3L,
          setequal(unique(c(cmp3$pairwise$group1, cmp3$pairwise$group2)), c("Control", "Mild", "Severe")))

# 7. Gene x immune cell correlation
expr_cor <- rbind(
  CD8A = score_mat[, "CD8_T"] * 10 + 1,
  FLAT = rep(5, 12)
)
colnames(expr_cor) <- samples
gcor <- suppressWarnings(immune_gene_correlation(score_mat, expr_cor, c("CD8A", "FLAT", "MISSING_GENE"), method = "spearman"))
stopifnot(identical(gcor$present_genes, c("CD8A", "FLAT")),
          identical(gcor$missing_genes, "MISSING_GENE"))
r_cd8 <- gcor$table[gcor$table$gene == "CD8A" & gcor$table$cell_type == "CD8_T", ]
stopifnot(abs(r_cd8$r - 1) < 1e-12, r_cd8$p < 1e-4, r_cd8$status == "ok")

cat("PASS: expression validation, scale audit, GMT, QC stripping, 2/3-group stats incl. control, gene-immune correlation\n")
