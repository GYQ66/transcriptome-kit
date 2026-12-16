#!/usr/bin/env Rscript
# Bulk RNA-seq differential expression from integer gene counts and confirmed sample metadata.
options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
opt <- list(counts = NULL, sample_file = NULL, outdir = "./rnaseq",
            prefix = "rnaseq", group_col = "group", design = "~ group",
            contrast = NULL, species = NULL, id_type = "auto", min_count = "10", min_samples = "2",
            fdr = "0.05", lfc = "1", help = "FALSE")
for (arg in args) {
  if (!grepl("^--[^=]+=", arg)) stop("Arguments must use --name=value: ", arg, call. = FALSE)
  pair <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
  key <- pair[1]
  value <- substring(arg, nchar(key) + 4L)
  if (!key %in% names(opt)) stop("Unknown option --", key, call. = FALSE)
  opt[[key]] <- value
}

usage <- function() cat(paste0(
  "Bulk RNA-seq differential expression with DESeq2\n\n",
  "Required: --counts=counts.tsv[.gz] --sample_file=<prefix>_analysis_samples.csv\n",
  "          --contrast=group,numerator,denominator\n",
  "Options:  --group_col=group --design='~ group' --species=human|mouse\n",
  "          --id_type=auto|ENSEMBL|SYMBOL|ENTREZID (default auto)\n",
  "          --outdir=./rnaseq --prefix=study --min_count=10 --min_samples=2\n",
  "          --fdr=0.05 --lfc=1\n\n",
  "The sample file must contain sample, a confirmed group, and included=true/false.\n",
  "Add covariates to the sample file and formula, e.g. --design='~ batch + group'.\n"))
if (identical(tolower(opt$help), "true")) { usage(); quit(status = 0) }
if (is.null(opt$counts) || is.null(opt$sample_file) || is.null(opt$contrast)) {
  usage(); stop("--counts, --sample_file and --contrast are required", call. = FALSE)
}
if (!file.exists(opt$counts)) stop("Counts file not found: ", opt$counts, call. = FALSE)
if (!file.exists(opt$sample_file)) stop("Sample file not found: ", opt$sample_file, call. = FALSE)
for (pkg in c("DESeq2", "ggplot2", "pheatmap")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg, call. = FALSE)
}

## Counts use a gene ID in the first column and sample IDs in the remaining columns.
is_csv <- grepl("\\.csv(\\.gz)?$", opt$counts, ignore.case = TRUE)
counts_df <- if (is_csv) {
  read.csv(opt$counts, check.names = FALSE, stringsAsFactors = FALSE,
           na.strings = c("NA", ""))
} else {
  read.delim(opt$counts, check.names = FALSE, stringsAsFactors = FALSE,
             na.strings = c("NA", ""), quote = "\"", comment.char = "")
}
if (ncol(counts_df) < 3L) stop("Counts need a gene ID column and at least two sample columns", call. = FALSE)
gene_ids <- trimws(as.character(counts_df[[1]]))
sample_ids <- names(counts_df)[-1]
if (anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(gene_ids)) {
  stop("Gene IDs must be non-empty and unique; resolve duplicate IDs before analysis", call. = FALSE)
}
if (anyDuplicated(sample_ids) || any(!nzchar(sample_ids))) stop("Sample column names must be unique and non-empty", call. = FALSE)
raw <- counts_df[-1]
parsed <- lapply(raw, function(x) suppressWarnings(as.numeric(as.character(x))))
counts <- do.call(cbind, parsed)
if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) {
  stop("Counts must be complete, finite, non-negative integers; TPM/FPKM are not valid inputs", call. = FALSE)
}
if (any(counts > .Machine$integer.max)) stop("A count exceeds the supported integer range", call. = FALSE)
storage.mode(counts) <- "integer"
rownames(counts) <- gene_ids
colnames(counts) <- sample_ids

meta <- read.csv(opt$sample_file, check.names = FALSE, stringsAsFactors = FALSE,
                 na.strings = "", fileEncoding = "UTF-8-BOM")
if (!all(c("sample", opt$group_col) %in% names(meta))) {
  stop("Sample file must contain columns 'sample' and '", opt$group_col, "'", call. = FALSE)
}
if (anyDuplicated(meta$sample) || anyNA(meta$sample) || any(!nzchar(meta$sample))) {
  stop("Sample metadata IDs must be unique and non-empty", call. = FALSE)
}
missing_metadata <- setdiff(sample_ids, meta$sample)
extra_metadata <- setdiff(meta$sample, sample_ids)
if (length(missing_metadata) || length(extra_metadata)) {
  stop("Counts and sample metadata must have an exact one-to-one ID match. Missing metadata: ",
       paste(missing_metadata, collapse = ", "), "; metadata without counts: ",
       paste(extra_metadata, collapse = ", "), call. = FALSE)
}
meta <- meta[match(sample_ids, meta$sample), , drop = FALSE]
  if ("match_status" %in% names(meta) && any(is.na(meta$match_status) | meta$match_status != "matched")) {
  stop("Resolve every unmatched/ambiguous sample in the GEO sample-matching report", call. = FALSE)
}
if ("included" %in% names(meta)) {
  included_raw <- tolower(trimws(meta$included))
  if (anyNA(included_raw) || any(!included_raw %in% c("true", "t", "1", "yes", "false", "f", "0", "no"))) {
    stop("Included status must be an explicit true/false value", call. = FALSE)
  }
  included <- included_raw %in% c("true", "t", "1", "yes")
} else {
  included <- rep(TRUE, nrow(meta))
}
if (!any(included)) stop("No samples are marked included=true", call. = FALSE)
meta <- meta[included, , drop = FALSE]
counts <- counts[, included, drop = FALSE]
if (anyNA(meta[[opt$group_col]]) || any(!nzchar(trimws(meta[[opt$group_col]])))) {
  stop("Every included sample needs a user-confirmed group; see the grouping template", call. = FALSE)
}
group <- trimws(as.character(meta[[opt$group_col]]))
contrast <- trimws(strsplit(opt$contrast, ",", fixed = TRUE)[[1]])
if (length(contrast) != 3L || contrast[1] != opt$group_col || any(!nzchar(contrast))) {
  stop("--contrast must be group-column,numerator,denominator (e.g. group,case,control)", call. = FALSE)
}
if (!all(contrast[2:3] %in% group) || identical(contrast[2], contrast[3])) {
  stop("Both contrast levels must occur in the included samples and must differ", call. = FALSE)
}
level_counts <- table(group)
if (any(level_counts[contrast[2:3]] < 2L)) {
  stop("Each contrast group needs at least two biological replicates", call. = FALSE)
}
meta[[opt$group_col]] <- factor(group)
meta$group <- factor(group)
rownames(meta) <- meta$sample

design <- tryCatch(as.formula(opt$design), error = function(e) stop("Invalid design formula: ", conditionMessage(e)))
design_terms <- all.vars(design)
if (!opt$group_col %in% design_terms) stop("Design formula must include the group column: ", opt$group_col, call. = FALSE)
unknown_covariates <- setdiff(design_terms, names(meta))
if (length(unknown_covariates)) stop("Design fields missing from sample metadata: ", paste(unknown_covariates, collapse = ", "), call. = FALSE)
for (field in design_terms) {
  if (is.character(meta[[field]]) || is.logical(meta[[field]])) meta[[field]] <- factor(meta[[field]])
}
design_matrix <- model.matrix(design, data = meta)
if (anyNA(design_matrix)) stop("The selected design contains missing covariate values", call. = FALSE)
if (qr(design_matrix)$rank < ncol(design_matrix)) stop("The selected design is rank deficient; check confounded covariates", call. = FALSE)
if (nrow(design_matrix) <= ncol(design_matrix)) stop("The design leaves no residual degrees of freedom", call. = FALSE)

min_count <- as.numeric(opt$min_count)
min_samples <- as.integer(opt$min_samples)
fdr <- as.numeric(opt$fdr)
lfc <- as.numeric(opt$lfc)
if (!is.finite(min_count) || min_count < 0 || is.na(min_samples) || min_samples < 1L ||
    !is.finite(fdr) || fdr <= 0 || fdr > 1 || !is.finite(lfc) || lfc < 0) {
  stop("Invalid filtering or significance threshold", call. = FALSE)
}
keep <- rowSums(counts >= min_count) >= min_samples
if (!any(keep)) stop("No genes remain after the low-count filter", call. = FALSE)
counts <- counts[keep, , drop = FALSE]

column_values <- function(name) {
  if (name %in% names(meta)) as.character(meta[[name]]) else character()
}
species_arg <- if (is.null(opt$species)) "" else tolower(trimws(opt$species))
species_aliases <- c(human = "human", homo_sapiens = "human", hsa = "human",
                     mouse = "mouse", mus_musculus = "mouse", mmu = "mouse")
if (nzchar(species_arg)) {
  species <- unname(species_aliases[species_arg])
  if (!length(species) || is.na(species)) stop("--species must be human or mouse", call. = FALSE)
} else {
  organisms <- unique(tolower(trimws(c(column_values("organism"), column_values("organism_ch1")))))
  organisms <- organisms[nzchar(organisms)]
  inferred <- character()
  if (any(grepl("homo sapiens|human", organisms))) inferred <- c(inferred, "human")
  if (any(grepl("mus musculus|mouse", organisms))) inferred <- c(inferred, "mouse")
  if (length(inferred) != 1L) stop("Could not determine one supported species from metadata; set --species=human or mouse", call. = FALSE)
  species <- inferred
}
org_pkg <- if (species == "human") "org.Hs.eg.db" else "org.Mm.eg.db"
for (pkg in c("AnnotationDbi", org_pkg)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing annotation package ", pkg, "; install it with BiocManager::install()", call. = FALSE)
  }
}
orgdb <- get(org_pkg, envir = asNamespace(org_pkg))
gene_id_type <- toupper(trimws(opt$id_type))
if (gene_id_type == "AUTO") {
  ids <- rownames(counts)
  gene_id_type <- if (all(grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", ids, ignore.case = TRUE))) "ENSEMBL" else
    if (all(grepl("^[0-9]+$", ids))) "ENTREZID" else "SYMBOL"
}
if (!gene_id_type %in% c("ENSEMBL", "SYMBOL", "ENTREZID")) {
  stop("--id_type must be auto, ENSEMBL, SYMBOL or ENTREZID", call. = FALSE)
}
if (!gene_id_type %in% AnnotationDbi::keytypes(orgdb)) {
  stop("ID type ", gene_id_type, " is not supported by ", org_pkg, call. = FALSE)
}
annotation_keys <- if (gene_id_type == "ENSEMBL") sub("\\.\\d+$", "", rownames(counts)) else rownames(counts)
symbols <- AnnotationDbi::mapIds(orgdb, keys = unique(annotation_keys), keytype = gene_id_type,
                                  column = "SYMBOL", multiVals = "first")
symbols <- unname(symbols[annotation_keys])
unmapped <- sum(is.na(symbols) | !nzchar(symbols))

message("Samples: ", ncol(counts), " included / ", nrow(read.csv(opt$sample_file, check.names = FALSE)), " total")
message("Groups: ", paste(names(table(meta$group)), as.integer(table(meta$group)), sep = "=", collapse = ", "))
message("Design: ", paste(deparse(design), collapse = ""), " | contrast: ", paste(contrast, collapse = " vs "))
message("Species: ", species, " | input IDs: ", gene_id_type,
        " | genes after low-count filter: ", nrow(counts), " | unmapped SYMBOL: ", unmapped)

dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = meta, design = design)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
res <- as.data.frame(DESeq2::results(dds, contrast = contrast, alpha = fdr))
res$gene <- rownames(res)
res$SYMBOL <- symbols[match(res$gene, rownames(counts))]
change <- ifelse(!is.na(res$padj) & res$padj <= fdr & res$log2FoldChange >= lfc, "UP",
                 ifelse(!is.na(res$padj) & res$padj <= fdr & res$log2FoldChange <= -lfc, "DOWN", "NOT"))
result <- data.frame(gene = res$SYMBOL, gene_id = res$gene, SYMBOL = res$SYMBOL,
                     logFC = res$log2FoldChange, stat = res$stat,
                     P.Value = res$pvalue, adj.P.Val = res$padj, change = change,
                     stringsAsFactors = FALSE)
result <- result[order(is.na(result$adj.P.Val), result$adj.P.Val, -abs(result$logFC)), , drop = FALSE]
rownames(result) <- NULL

if (!dir.exists(opt$outdir) && !dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Could not create output directory: ", opt$outdir, call. = FALSE)
}
prefix <- opt$prefix
if (grepl("[/\\\\:*?\"<>|]", prefix) || !nzchar(prefix)) stop("--prefix must be a filename prefix", call. = FALSE)
outdir <- normalizePath(opt$outdir, winslash = "/", mustWork = TRUE)
write.csv(result, file.path(outdir, paste0(prefix, "_all.csv")), row.names = FALSE, na = "")
write.csv(result[result$change != "NOT", , drop = FALSE], file.path(outdir, paste0(prefix, "_DEG.csv")),
          row.names = FALSE, na = "")
write.csv(data.frame(gene = rownames(counts), SYMBOL = symbols[match(rownames(counts), rownames(counts))],
                     counts, check.names = FALSE),
          file.path(outdir, paste0(prefix, "_counts_filtered.csv")), row.names = FALSE, na = "")
write.csv(meta, file.path(outdir, paste0(prefix, "_analysis_samples_used.csv")), row.names = FALSE, na = "")

vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
vst <- SummarizedExperiment::assay(vsd)
write.csv(data.frame(gene = rownames(vst), vst, check.names = FALSE),
          file.path(outdir, paste0(prefix, "_vst_expression.csv")), row.names = FALSE)

## Reuse the suite's existing plot dependency and keep graph labels readable.
pca <- DESeq2::plotPCA(vsd, intgroup = "group", returnData = TRUE)
percent <- round(100 * attr(pca, "percentVar"))
p_pca <- ggplot2::ggplot(pca, ggplot2::aes(x = PC1, y = PC2, colour = group)) +
  ggplot2::geom_point(size = 3) + ggplot2::labs(x = paste0("PC1: ", percent[1], "%"),
    y = paste0("PC2: ", percent[2], "%"), colour = "Group") + ggplot2::theme_classic()
ggplot2::ggsave(file.path(outdir, paste0(prefix, "_PCA.pdf")), p_pca, width = 7, height = 5)

plot_data <- result[is.finite(result$logFC) & is.finite(result$P.Value), , drop = FALSE]
plot_data$minus_log10_fdr <- -log10(pmax(plot_data$adj.P.Val, .Machine$double.xmin))
plot_data$minus_log10_fdr[is.na(plot_data$adj.P.Val)] <- 0
p_volcano <- ggplot2::ggplot(plot_data, ggplot2::aes(x = logFC, y = minus_log10_fdr, colour = change)) +
  ggplot2::geom_point(alpha = 0.65, size = 1) +
  ggplot2::scale_colour_manual(values = c(UP = "#C84630", DOWN = "#3A70A8", NOT = "#BBBBBB")) +
  ggplot2::labs(x = "Log2 fold change", y = "-log10 adjusted p-value", colour = "Direction") +
  ggplot2::theme_classic()
ggplot2::ggsave(file.path(outdir, paste0(prefix, "_volcano.pdf")), p_volcano, width = 7, height = 6)

heat_genes <- head(result$gene_id[!is.na(result$adj.P.Val)], 50L)
if (length(heat_genes) >= 2L) {
  heat <- vst[heat_genes, , drop = FALSE]
  heat <- heat[apply(heat, 1, stats::sd) > 0, , drop = FALSE]
  annot <- data.frame(group = meta$group, row.names = rownames(meta))
  grDevices::pdf(file.path(outdir, paste0(prefix, "_heatmap.pdf")),
                 width = max(7, ncol(heat) * 0.28), height = max(6, nrow(heat) * 0.14))
  pheatmap::pheatmap(heat, scale = "row", annotation_col = annot,
                     show_rownames = nrow(heat) <= 40L, fontsize = 8,
                     main = paste("Top", nrow(heat), "genes (VST)"))
  grDevices::dev.off()
} else {
  message("Fewer than two genes have testable adjusted p-values; skipped the heatmap")
}

## A full ranked table supports GSEA. DESeq2's Wald statistic is the ranking column.
cparts <- c(contrast[2], contrast[3])
writeLines(c("# source=bulk-rnaseq-analysis", paste0("skill=bulk-rnaseq-analysis"),
  paste0("prefix=", prefix), paste0("dir=", outdir),
  paste0("created=", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("contrast=", contrast[2], "-", contrast[3]),
  paste0("contrast_num=", contrast[2]), paste0("contrast_den=", contrast[3]),
  paste0("groups=", paste(levels(meta$group), collapse = ";")),
  paste0("n_samples=", nrow(meta)), paste0("n_up=", sum(result$change == "UP")),
  paste0("n_down=", sum(result$change == "DOWN")),
  paste0("deg_file=", file.path(outdir, paste0(prefix, "_DEG.csv"))),
  paste0("all_file=", file.path(outdir, paste0(prefix, "_all.csv"))),
  paste0("gene_col=gene"), paste0("id_type=SYMBOL"),
  paste0("logfc_col=logFC"), paste0("stat_col=stat"),
  paste0("p_col=adj.P.Val"), paste0("change_col=change"),
  paste0("deg_p_type=adj.P.Val"), paste0("deg_p=", fdr), paste0("deg_logfc=", lfc),
  paste0("species=", species), "method=DESeq2", "data_type=raw_counts",
  "p_adjust_method=BH", paste0("design=", paste(deparse(design), collapse = "")),
  paste0("input_counts=", normalizePath(opt$counts, winslash = "/")),
  paste0("sample_file=", normalizePath(opt$sample_file, winslash = "/"))),
  file.path(outdir, paste0(prefix, "_for_enrichment.txt")), useBytes = TRUE)

.tk_sdir <- Sys.getenv("RNASEQ_SKILL_SCRIPTS", "")
if (!nzchar(.tk_sdir)) {
  fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  .tk_sdir <- if (length(fa)) dirname(sub("^--file=", "", fa[1])) else "."
}
.tk_repro <- file.path(.tk_sdir, "..", "..", "_lib_repro_code.R")
if (!file.exists(.tk_repro)) {
  .tk_sd <- Sys.getenv("TOOLKIT_SKILLS_DIR", "")
  if (nzchar(.tk_sd)) .tk_repro <- file.path(.tk_sd, "_lib_repro_code.R")
}
if (file.exists(.tk_repro)) {
  source(.tk_repro, encoding = "UTF-8")
  tk_write_repro_code(
    out_file = file.path(outdir, paste0(prefix, "_01_deseq2_code.R")),
    step_title = "Bulk RNA-seq 原始 Counts DESeq2 差异分析与 VST 导出",
    skill_name = "bulk-rnaseq-analysis",
    script_name = "01_bulk_deseq2.R",
    packages = c("DESeq2", "ggplot2", "pheatmap"),
    params = list(
      counts = opt$counts, sample_file = opt$sample_file, group_col = opt$group_col,
      contrast = paste(contrast, collapse = ","), design = paste(deparse(design), collapse = ""),
      species = species, fdr = fdr, lfc = lfc, outdir = outdir, prefix = prefix,
      n_samples = nrow(meta), n_up = sum(result$change == "UP"), n_down = sum(result$change == "DOWN")
    ),
    sections = list(
      list(
        title = "1. 读取最终差异分析结果与 VST 标准化表达矩阵",
        comments = c("基于原始整数 counts 与确认的实验设计公式完成 DESeq2 负二项回归与 BH 校正"),
        code = c(
          "deg_all <- utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_all.csv')), check.names = FALSE, stringsAsFactors = FALSE)",
          "deg_sig <- utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_DEG.csv')), check.names = FALSE, stringsAsFactors = FALSE)",
          "vst_mat <- as.matrix(utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_vst_expression.csv')), row.names = 1, check.names = FALSE))",
          "print(table(deg_all$change))"
        )
      )
    ),
    outputs = paste0(prefix, c("_all.csv", "_DEG.csv", "_vst_expression.csv", "_for_enrichment.txt",
                               "_PCA.pdf", "_volcano.pdf", "_heatmap.pdf", "_01_deseq2_code.R")),
    wrapper = "skills/bulk-rnaseq-analysis/scripts/run_rnaseq.sh"
  )
}

cat("DESeq2 analysis complete\n")
cat("Differential results: ", file.path(outdir, paste0(prefix, "_all.csv")), "\n", sep = "")
cat("Significant genes: ", sum(result$change != "NOT"), " | UP: ", sum(result$change == "UP"),
    " | DOWN: ", sum(result$change == "DOWN"), "\n", sep = "")
