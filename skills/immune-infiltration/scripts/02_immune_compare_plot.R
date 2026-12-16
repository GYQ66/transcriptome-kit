#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, warn = 1)

defaults <- list(
  scores = "",
  method = "auto",
  group_file = "",
  sample_col = "sample",
  group_col = "group",
  group_order = "",
  expr = "",
  genes = "",
  cor_method = "spearman",
  p_adjust_label = "q",
  top_cells = "30",
  outdir = "immune_plots",
  prefix = "immune",
  help = "FALSE"
)

argv <- commandArgs(trailingOnly = TRUE)
for (a in argv) {
  a <- sub("^--", "", a)
  pos <- regexpr("=", a, fixed = TRUE)[1]
  key <- if (pos > 0) substr(a, 1, pos - 1) else a
  if (!key %in% names(defaults)) stop("Unknown option: ", key)
  defaults[[key]] <- if (pos > 0) substring(a, pos + 1) else "TRUE"
}
opt <- defaults

if (toupper(opt$help) == "TRUE") {
  cat(
    "Immune Infiltration Group Comparison & Visualization\n",
    "Usage:\n",
    "  02_immune_compare_plot.R --scores=immune_cibersort_scores.csv --group_file=group.csv --outdir=immune_plots\n\n",
    "Options:\n",
    "  --scores=<csv>           Sample x cell-type score table from 01_immune_deconv.R or 03_omnideconv_sc.R\n",
    "  --method=auto|<name>     Method name to control compositional stacked barplot eligibility (auto infers from filename)\n",
    "  --group_file=<csv>       Optional clinical/group table with sample and group columns\n",
    "  --sample_col=sample      Sample ID column name (default: sample)\n",
    "  --group_col=group        Group column name (default: group)\n",
    "  --group_order=ctrl,case  Optional comma-separated explicit group order (all groups retained)\n",
    "  --expr=<csv>             Optional expression matrix for hub-gene x immune-cell correlation\n",
    "  --genes=G1,G2,G3         Comma-separated gene symbols to correlate against immune cells\n",
    "  --cor_method=spearman    spearman or pearson (default: spearman)\n",
    "  --p_adjust_label=q       Display BH q ('q') or raw p ('p') significance stars on boxplot\n",
    "  --top_cells=30           Max cell types shown on boxplot/heatmap (ranked by significance then variance)\n",
    "  --outdir=immune_plots    Output directory\n",
    "  --prefix=immune          Output prefix\n",
    sep = ""
  )
  quit(status = 0)
}

if (!nzchar(opt$scores)) stop("--scores is required")

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
scripts_dir <- Sys.getenv("IMMUNE_SKILL_SCRIPTS", "")
if (!nzchar(scripts_dir)) {
  scripts_dir <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
}
source(file.path(scripts_dir, "lib_immune.R"), encoding = "UTF-8")

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Missing required package: ggplot2. Install via: install.packages('ggplot2')")
}
has_pheatmap <- requireNamespace("pheatmap", quietly = TRUE)
if (!has_pheatmap) {
  warning("Optional package 'pheatmap' not installed; heatmap PDFs will be skipped (install.packages('pheatmap')).")
}

top_cells <- suppressWarnings(as.integer(opt$top_cells))
if (is.na(top_cells) || top_cells < 1L) stop("Invalid --top_cells: ", opt$top_cells)
if (!opt$p_adjust_label %in% c("q", "p")) stop("--p_adjust_label must be 'q' or 'p'")

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
out_path <- function(suffix) file.path(opt$outdir, paste0(opt$prefix, suffix))
write_csv_clean <- function(df, suffix) write.csv(df, out_path(suffix), row.names = FALSE, na = "")

# Read score table
raw_scores <- immune_read_table(opt$scores)
s_col <- if (opt$sample_col %in% names(raw_scores)) opt$sample_col else names(raw_scores)[1]
samples <- trimws(as.character(raw_scores[[s_col]]))
if (anyNA(samples) || any(!nzchar(samples)) || anyDuplicated(samples)) {
  stop("Missing or duplicate sample IDs in scores table")
}
col_split <- immune_strip_qc_cols(raw_scores, sample_col = s_col)
cell_cols <- col_split$cell_cols
if (!length(cell_cols)) stop("No cell-type columns found in ", opt$scores)

score_mat <- suppressWarnings(matrix(
  as.numeric(as.matrix(raw_scores[, cell_cols, drop = FALSE])),
  nrow = nrow(raw_scores),
  dimnames = list(samples, cell_cols)
))

# Infer method name if auto (check longer/specific names like cibersortx, cibersort_abs before cibersort)
method_name <- tolower(trimws(opt$method))
if (method_name == "auto") {
  bn <- tolower(basename(opt$scores))
  hits <- c("cibersort_abs", "cibersortx", "cibersort", "quantiseq", "mcpcounter",
            "estimate", "xcell", "epic", "timer", "ips", "ssgsea", "gsva",
            "bayesprism", "autogenes", "rectangle", "bisque", "bseqsc", "scaden",
            "cdseq", "music", "dwls", "scdc", "momf", "cpm", "omnideconv")
  found <- hits[vapply(hits, function(h) grepl(h, bn, fixed = TRUE), logical(1))]
  method_name <- if (length(found)) found[1L] else "unknown"
}
is_comp <- immune_is_compositional(method_name)

sig_star <- function(p) {
  ifelse(is.na(p), "",
    ifelse(p < 0.001, "***",
      ifelse(p < 0.01, "**",
        ifelse(p < 0.05, "*", "ns"))))
}

# Palette (ASCII-safe publication colors)
group_palette <- function(levels_vec) {
  base_cols <- c("#2166AC", "#B2182B", "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02")
  cols <- rep(base_cols, length.out = length(levels_vec))
  stats::setNames(cols, levels_vec)
}

# 1. Group comparison & group-stratified plots (ALL groups displayed, never drop control)
grp_vec <- NULL
grp_levels <- NULL
stats_res <- NULL

if (nzchar(opt$group_file)) {
  meta <- immune_read_table(opt$group_file)
  aligned <- immune_align_groups(meta, samples, sample_col = opt$sample_col, group_col = opt$group_col)
  g_order <- immune_split_arg(opt$group_order)
  stats_res <- immune_compare_groups(score_mat, aligned[[opt$group_col]], group_order = g_order)
  write_csv_clean(stats_res$stats, "_group_stats.csv")
  if (!is.null(stats_res$pairwise)) {
    write_csv_clean(stats_res$pairwise, "_group_pairwise.csv")
  }
  grp_vec <- aligned[[opt$group_col]]
  grp_levels <- stats_res$levels
  keep <- !is.na(grp_vec)
  score_grp <- score_mat[keep, , drop = FALSE]
  grp_fac <- factor(grp_vec[keep], levels = grp_levels)

  # Select top cells with at least 1 finite value (rank by p then variance)
  ord_df <- stats_res$stats
  has_finite <- apply(score_grp, 2, function(z) any(is.finite(z)))
  cell_var <- apply(score_grp, 2, function(z) stats::var(z, na.rm = TRUE))
  valid_idx <- which(has_finite)
  ord_idx <- valid_idx[order(ifelse(is.na(ord_df$p[valid_idx]), 2, ord_df$p[valid_idx]),
                             -ifelse(is.finite(cell_var[valid_idx]), cell_var[valid_idx], -1))]
  plot_cells <- ord_df$cell_type[ord_idx[seq_len(min(top_cells, length(ord_idx)))]]

  # Boxplot with all groups
  long_list <- lapply(plot_cells, function(ct) {
    data.frame(
      sample = rownames(score_grp),
      group = grp_fac,
      cell_type = ct,
      score = as.numeric(score_grp[, ct]),
      stringsAsFactors = FALSE
    )
  })
  long_df <- do.call(rbind, long_list)
  long_df$cell_type <- factor(long_df$cell_type, levels = plot_cells)
  long_df <- long_df[is.finite(long_df$score), , drop = FALSE]

  star_df <- ord_df[match(plot_cells, ord_df$cell_type), , drop = FALSE]
  star_p <- if (opt$p_adjust_label == "q") star_df$q else star_df$p
  y_max <- tapply(long_df$score, long_df$cell_type, max, na.rm = TRUE)
  y_rng <- diff(range(long_df$score, na.rm = TRUE))
  if (!is.finite(y_rng) || y_rng == 0) y_rng <- 1
  ann_df <- data.frame(
    cell_type = factor(plot_cells, levels = plot_cells),
    label = sig_star(star_p),
    y = as.numeric(y_max[plot_cells]) + 0.06 * y_rng,
    stringsAsFactors = FALSE
  )

  pal <- group_palette(grp_levels)
  test_label <- if (length(grp_levels) == 2L) "Wilcoxon" else "Kruskal-Wallis"
  stat_label <- if (opt$p_adjust_label == "q") "BH q" else "raw p"

  p_box <- ggplot2::ggplot(long_df, ggplot2::aes(x = cell_type, y = score, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.65,
                          position = ggplot2::position_dodge(width = 0.78), linewidth = 0.35) +
    ggplot2::geom_point(ggplot2::aes(color = group), size = 0.9, alpha = 0.55,
                        position = ggplot2::position_jitterdodge(jitter.width = 0.14, dodge.width = 0.78)) +
    ggplot2::geom_text(data = ann_df, ggplot2::aes(x = cell_type, y = y, label = label),
                       inherit.aes = FALSE, size = 3.2, vjust = 0) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_color_manual(values = pal) +
    ggplot2::labs(
      title = paste0("Immune Infiltration Across Groups (", method_name, ")"),
      subtitle = paste0(test_label, " (", stat_label, ": * <0.05, ** <0.01, *** <0.001; groups: ",
                        paste(paste0(grp_levels, " n=", stats_res$counts[grp_levels]), collapse = ", "), ")"),
      x = NULL, y = "Infiltration Score / Fraction", fill = "Group", color = "Group"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top"
    )

  box_w <- max(8, 2.5 + length(plot_cells) * 0.45)
  grDevices::pdf(out_path("_boxplot.pdf"), width = box_w, height = 5.8)
  print(p_box)
  grDevices::dev.off()

  # Stacked proportion barplot ONLY for compositional fraction methods
  if (is_comp) {
    samp_order <- order(grp_fac, rownames(score_grp))
    ordered_samples <- rownames(score_grp)[samp_order]
    bar_mat <- pmax(score_grp[ordered_samples, , drop = FALSE], 0)
    bar_cells <- colnames(bar_mat)
    bar_long <- do.call(rbind, lapply(bar_cells, function(ct) {
      data.frame(
        sample = factor(ordered_samples, levels = ordered_samples),
        group = grp_fac[samp_order],
        cell_type = ct,
        fraction = as.numeric(bar_mat[, ct]),
        stringsAsFactors = FALSE
      )
    }))
    cell_cols_pal <- grDevices::colorRampPalette(c(
      "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B",
      "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF"
    ))(length(bar_cells))

    p_bar <- ggplot2::ggplot(bar_long, ggplot2::aes(x = sample, y = fraction, fill = cell_type)) +
      ggplot2::geom_col(width = 0.92) +
      ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x") +
      ggplot2::scale_fill_manual(values = stats::setNames(cell_cols_pal, bar_cells)) +
      ggplot2::labs(
        title = paste0("Immune Cell Proportions by Group (", method_name, ")"),
        x = "Samples", y = "Estimated Fraction", fill = "Cell Type"
      ) +
      ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(
        axis.text.x = if (length(ordered_samples) <= 40L) ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5) else ggplot2::element_blank(),
        axis.ticks.x = if (length(ordered_samples) <= 40L) ggplot2::element_line() else ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        legend.position = "right",
        legend.key.size = grid::unit(0.35, "cm")
      )
    bar_w <- max(9, min(18, 4 + length(ordered_samples) * 0.12))
    grDevices::pdf(out_path("_barplot.pdf"), width = bar_w, height = 5.5)
    print(p_bar)
    grDevices::dev.off()
  } else {
    message("Skipped stacked proportion barplot: method '", method_name,
            "' produces enrichment/abundance scores (not sum-to-1 fractions).")
  }
}

# 2. Sample x cell-type z-score heatmap (subset valid-group samples before scaling)
hm_mat <- t(score_mat)
ann_col <- NA
ann_colors <- NA
if (!is.null(grp_vec)) {
  keep_hm <- !is.na(grp_vec)
  hm_mat <- hm_mat[, keep_hm, drop = FALSE]
  gf_hm <- factor(grp_vec[keep_hm], levels = grp_levels)
  col_ord <- order(gf_hm, colnames(hm_mat))
  hm_mat <- hm_mat[, col_ord, drop = FALSE]
  ann_col <- data.frame(Group = gf_hm[col_ord], row.names = colnames(hm_mat))
  ann_colors <- list(Group = group_palette(grp_levels))
}
row_sd <- apply(hm_mat, 1, function(z) stats::sd(z, na.rm = TRUE))
hm_mat <- hm_mat[is.finite(row_sd) & row_sd > 0, , drop = FALSE]
if (nrow(hm_mat) >= 2L && ncol(hm_mat) >= 2L) {
  if (nrow(hm_mat) > top_cells) {
    if (!is.null(stats_res)) {
      keep_rows <- intersect(stats_res$stats$cell_type[order(ifelse(is.na(stats_res$stats$p), 2, stats_res$stats$p))], rownames(hm_mat))
      hm_mat <- hm_mat[utils::head(keep_rows, top_cells), , drop = FALSE]
    } else {
      hm_mat <- hm_mat[utils::head(order(-apply(hm_mat, 1, stats::var, na.rm = TRUE)), top_cells), , drop = FALSE]
    }
  }
  hm_z <- t(scale(t(hm_mat)))
  hm_z[hm_z > 3] <- 3
  hm_z[hm_z < -3] <- -3

  if (has_pheatmap) {
    hm_has_na <- any(!is.finite(hm_z))
    if (hm_has_na) {
      warning("Immune score matrix contains NA/non-finite entries; disabling hierarchical clustering in _heatmap.pdf.")
    }
    grDevices::pdf(out_path("_heatmap.pdf"),
                   width = max(7.5, min(16, 4 + ncol(hm_z) * 0.12)),
                   height = max(5, 2 + nrow(hm_z) * 0.24))
    tryCatch({
      pheatmap::pheatmap(
        hm_z,
        cluster_rows = !hm_has_na,
        cluster_cols = is.null(grp_vec) && !hm_has_na,
        annotation_col = ann_col,
        annotation_colors = ann_colors,
        show_colnames = (ncol(hm_z) <= 45L),
        color = grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
        breaks = seq(-3, 3, length.out = 101),
        na_col = "#E0E0E0",
        border_color = NA,
        fontsize_row = 8,
        main = paste0("Immune Infiltration Z-score Heatmap (", method_name, ")")
      )
    }, finally = grDevices::dev.off())
  }
}

# 3. Cell-cell correlation heatmap
var_ok <- apply(score_mat, 2, function(z) {
  zf <- z[is.finite(z)]
  length(zf) >= 5L && stats::sd(zf) > 0
})
cor_cells <- colnames(score_mat)[var_ok]
if (length(cor_cells) >= 2L) {
  cmat <- stats::cor(score_mat[, cor_cells, drop = FALSE], use = "pairwise.complete.obs", method = opt$cor_method)
  cmat[!is.finite(cmat)] <- 0
  write.csv(cbind(cell_type = rownames(cmat), as.data.frame(cmat, check.names = FALSE)),
            out_path("_cell_cor.csv"), row.names = FALSE)
  if (has_pheatmap) {
    grDevices::pdf(out_path("_cell_cor_heatmap.pdf"),
                   width = max(6.5, 2.5 + ncol(cmat) * 0.25),
                   height = max(6, 2.2 + nrow(cmat) * 0.25))
    tryCatch({
      pheatmap::pheatmap(
        cmat,
        cluster_rows = TRUE, cluster_cols = TRUE,
        color = grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
        breaks = seq(-1, 1, length.out = 101),
        border_color = NA,
        fontsize = 8,
        main = paste0("Immune Cell Correlation (", opt$cor_method, ", ", method_name, ")")
      )
    }, finally = grDevices::dev.off())
  }
}

# 4. Optional candidate/hub gene x immune-cell correlation
if (xor(nzchar(opt$expr), nzchar(opt$genes))) {
  warning("Gene-immune correlation skipped: both --expr and --genes must be provided together.")
}
if (nzchar(opt$expr) && nzchar(opt$genes)) {
  genes <- immune_split_arg(opt$genes)
  expr_mat <- immune_read_expression(opt$expr, min_genes = 1L, min_samples = 5L)
  gc_res <- immune_gene_correlation(score_mat, expr_mat, genes, method = opt$cor_method)
  write_csv_clean(gc_res$table, "_gene_immune_cor.csv")

  g_list <- gc_res$present_genes
  c_list <- unique(gc_res$table$cell_type)
  rmat <- matrix(NA_real_, length(c_list), length(g_list), dimnames = list(c_list, g_list))
  lmat <- matrix("", length(c_list), length(g_list), dimnames = list(c_list, g_list))
  for (i in seq_len(nrow(gc_res$table))) {
    row_i <- gc_res$table[i, ]
    r_idx <- match(row_i$cell_type, c_list)
    c_idx <- match(row_i$gene, g_list)
    if (row_i$status == "ok") {
      rmat[r_idx, c_idx] <- row_i$r
      star <- sig_star(if (opt$p_adjust_label == "q") row_i$q else row_i$p)
      lmat[r_idx, c_idx] <- sprintf("%.2f%s", row_i$r, ifelse(star == "ns", "", star))
    } else {
      lmat[r_idx, c_idx] <- "NA"
    }
  }
  if (has_pheatmap && any(is.finite(rmat))) {
    grDevices::pdf(out_path("_gene_immune_cor.pdf"),
                   width = max(6.5, 3 + ncol(rmat) * 0.7),
                   height = max(5.5, 2.2 + nrow(rmat) * 0.28))
    tryCatch({
      pheatmap::pheatmap(
        rmat,
        cluster_rows = FALSE, cluster_cols = FALSE,
        color = grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
        breaks = seq(-1, 1, length.out = 101),
        na_col = "#E0E0E0",
        display_numbers = lmat,
        number_color = "black",
        fontsize_number = 7.5,
        main = paste0("Gene-Immune Correlation (", opt$cor_method, " r; stars: ",
                      if (opt$p_adjust_label == "q") "BH q" else "raw p", ")")
      )
    }, finally = grDevices::dev.off())
  } else if (has_pheatmap) {
    warning("Skipped _gene_immune_cor.pdf: no finite gene-immune correlation pairs")
  }
}

.tk_repro <- file.path(scripts_dir, "..", "..", "_lib_repro_code.R")
if (!file.exists(.tk_repro)) {
  .tk_sd <- Sys.getenv("TOOLKIT_SKILLS_DIR", "")
  if (nzchar(.tk_sd)) .tk_repro <- file.path(.tk_sd, "_lib_repro_code.R")
}
if (file.exists(.tk_repro)) {
  source(.tk_repro, encoding = "UTF-8")
  .plot_secs <- list(
    list(
      title = "1. 读取免疫浸润评分矩阵",
      comments = c("读入免疫细胞评分表，过滤 QC 列后用于分组统计与可视化"),
      code = c(
        "scores_df <- utils::read.csv(params$scores, check.names = FALSE, stringsAsFactors = FALSE)",
        "stopifnot(nrow(scores_df) > 0L)"
      )
    )
  )
  if (nzchar(opt$group_file)) {
    .plot_secs[[length(.plot_secs) + 1L]] <- list(
      title = "2. 读取全分组统计检验结果（Wilcoxon / Kruskal-Wallis + BH 校正）",
      comments = c("保留全部确认组别（含 control），结果已落盘至 *_group_stats.csv"),
      code = c(
        "group_stats <- utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_group_stats.csv')), stringsAsFactors = FALSE)",
        "print(utils::head(group_stats[order(group_stats$p), ], 15))"
      )
    )
  }
  if (nzchar(opt$expr) && nzchar(opt$genes)) {
    .plot_secs[[length(.plot_secs) + 1L]] <- list(
      title = "3. 读取候选/hub 基因与免疫细胞相关性结果",
      comments = c("计算指定基因与各免疫细胞评分的 Spearman/Pearson 相关与 BH q"),
      code = c(
        "gene_cor <- utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_gene_immune_cor.csv')), stringsAsFactors = FALSE)",
        "print(utils::head(gene_cor[order(gene_cor$p), ], 15))"
      )
    )
  }
  .imm_plot_outs <- c(
    if (file.exists(out_path("_group_stats.csv"))) paste0(opt$prefix, "_group_stats.csv"),
    if (file.exists(out_path("_pairwise_stats.csv"))) paste0(opt$prefix, "_pairwise_stats.csv"),
    if (file.exists(out_path("_boxplot.pdf"))) paste0(opt$prefix, "_boxplot.pdf"),
    if (file.exists(out_path("_barplot.pdf"))) paste0(opt$prefix, "_barplot.pdf"),
    if (file.exists(out_path("_heatmap.pdf"))) paste0(opt$prefix, "_heatmap.pdf"),
    if (file.exists(out_path("_cell_cor.csv"))) paste0(opt$prefix, "_cell_cor.csv"),
    if (file.exists(out_path("_cell_cor_heatmap.pdf"))) paste0(opt$prefix, "_cell_cor_heatmap.pdf"),
    if (file.exists(out_path("_gene_immune_cor.csv"))) paste0(opt$prefix, "_gene_immune_cor.csv"),
    if (file.exists(out_path("_gene_immune_cor.pdf"))) paste0(opt$prefix, "_gene_immune_cor.pdf"),
    paste0(opt$prefix, "_02_immune_plot_code.R")
  )
  tk_write_repro_code(
    out_file = out_path("_02_immune_plot_code.R"),
    step_title = "免疫浸润全分组统计检验、可视化与关键基因相关性分析",
    skill_name = "immune-infiltration",
    script_name = "02_immune_compare_plot.R",
    packages = c("ggplot2", if (has_pheatmap) "pheatmap"),
    params = list(
      scores = opt$scores, method = method_name, compositional = is_comp,
      group_file = opt$group_file, sample_col = opt$sample_col, group_col = opt$group_col,
      group_order = immune_split_arg(opt$group_order), expr = opt$expr,
      genes = immune_split_arg(opt$genes), cor_method = opt$cor_method,
      p_adjust_label = opt$p_adjust_label, top_cells = top_cells,
      outdir = opt$outdir, prefix = opt$prefix
    ),
    sections = .plot_secs,
    outputs = .imm_plot_outs,
    wrapper = "skills/immune-infiltration/scripts/run_immune.sh"
  )
}

message("Completed immune comparison & plotting -> ", opt$outdir)
