#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, warn = 1)

defaults <- list(
  expr = "",
  sc_expr = "",
  sc_meta = "",
  cell_id_col = "cell",
  cell_col = "cell_type",
  batch_col = "",
  method = "bayesprism",
  model_rds = "",
  save_model = "TRUE",
  normalize_results = "TRUE",
  outdir = "omnideconv_out",
  prefix = "omnideconv",
  seed = "20261014",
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
    "Second-Generation scRNA-seq-Reference Deconvolution (omnideconv)\n",
    "Note: omnideconv officially targets Linux; Python/Docker methods require extra runtimes.\n\n",
    "Usage:\n",
    "  03_omnideconv_sc.R --expr=bulk_counts.csv --sc_expr=sc_counts.rds --sc_meta=sc_meta.csv \\\n",
    "    --cell_col=cell_type --method=bayesprism --outdir=omnideconv_out\n\n",
    "Supported --method:\n",
    "  One-step: bayesprism, bisque, cdseq, cpm, music, scdc\n",
    "  Two-step: autogenes, bseqsc, cibersortx, dwls, momf, rectangle, scaden\n\n",
    "Outputs <prefix>_<method>_scores.csv compatible with 02_immune_compare_plot.R.\n",
    sep = ""
  )
  quit(status = 0)
}

if (!nzchar(opt$expr)) stop("--expr (bulk matrix) is required")

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
scripts_dir <- Sys.getenv("IMMUNE_SKILL_SCRIPTS", "")
if (!nzchar(scripts_dir)) {
  scripts_dir <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
}
source(file.path(scripts_dir, "lib_immune.R"), encoding = "UTF-8")

if (.Platform$OS.type == "windows") {
  warning("omnideconv officially supports Linux only; some backends (Scaden/AutoGeneS/CIBERSORTx/DWLS) may fail on Windows.")
}
if (!requireNamespace("omnideconv", quietly = TRUE)) {
  stop("Missing R package 'omnideconv'. Install on Linux via:\n",
       "  remotes::install_github('omnideconv/omnideconv')")
}

method <- tolower(trimws(opt$method))
one_step <- c("bayesprism", "bisque", "cdseq", "cpm", "music", "scdc")
two_step <- c("autogenes", "bseqsc", "cibersortx", "dwls", "momf", "rectangle", "scaden")
if (!method %in% c(one_step, two_step)) {
  stop("Unsupported omnideconv --method: ", method)
}

save_model <- toupper(opt$save_model) %in% c("TRUE", "T", "1")
norm_res <- toupper(opt$normalize_results) %in% c("TRUE", "T", "1")
seed_val <- suppressWarnings(as.numeric(opt$seed))
if (length(seed_val) != 1L || !is.finite(seed_val) || seed_val < 0 || seed_val != floor(seed_val)) {
  stop("Invalid integer --seed: ", opt$seed)
}
seed_val <- as.integer(seed_val)
set.seed(seed_val)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
out_path <- function(suffix) file.path(opt$outdir, paste0(opt$prefix, suffix))

bulk_mat <- immune_read_expression(opt$expr, min_genes = 100L, min_samples = 2L)

load_sc_matrix <- function(path) {
  if (!file.exists(path)) stop("scRNA-seq file not found: ", path)
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    obj <- readRDS(path)
    if (is.matrix(obj) || inherits(obj, "Matrix")) return(as.matrix(obj))
    if (is.data.frame(obj)) return(as.matrix(obj))
    return(obj) # SingleCellExperiment / Seurat / AnnData passed directly to omnideconv
  }
  immune_read_expression(path, min_genes = 100L, min_samples = 10L)
}

model_obj <- NULL
if (nzchar(opt$model_rds)) {
  if (!file.exists(opt$model_rds)) stop("--model_rds not found: ", opt$model_rds)
  model_obj <- readRDS(opt$model_rds)
}

sc_obj <- NULL
cell_types <- NULL
batch_ids <- NULL

need_sc <- is.null(model_obj) || method %in% c(one_step, "autogenes", "momf")
if (need_sc) {
  if (!nzchar(opt$sc_expr)) stop("--sc_expr is required for method '", method, "' (or when --model_rds is not provided)")
  sc_obj <- load_sc_matrix(opt$sc_expr)
  if (nzchar(opt$sc_meta)) {
    sc_meta <- immune_read_table(opt$sc_meta)
    if (!opt$cell_id_col %in% names(sc_meta)) stop("sc_meta missing --cell_id_col: ", opt$cell_id_col)
    if (!opt$cell_col %in% names(sc_meta)) stop("sc_meta missing --cell_col: ", opt$cell_col)
    sc_cells <- colnames(sc_obj)
    if (is.null(sc_cells)) stop("scRNA-seq object has no column/cell names")
    j <- match(sc_cells, trimws(as.character(sc_meta[[opt$cell_id_col]])))
    if (anyNA(j)) stop("sc_meta does not cover all cells in sc_expr")
    cell_types <- trimws(as.character(sc_meta[[opt$cell_col]][j]))
    if (anyNA(cell_types) || any(!nzchar(cell_types))) stop("Missing cell type annotations in sc_meta")
    if (nzchar(opt$batch_col)) {
      if (!opt$batch_col %in% names(sc_meta)) stop("sc_meta missing --batch_col: ", opt$batch_col)
      batch_ids <- trimws(as.character(sc_meta[[opt$batch_col]][j]))
    }
  } else if (is.matrix(sc_obj) || is.data.frame(sc_obj)) {
    stop("--sc_meta is required when --sc_expr is a plain matrix/table (not a Seurat/SingleCellExperiment object)")
  }
}

cell_col_arg <- if (is.null(cell_types) && !is.null(sc_obj) && nzchar(opt$cell_col)) opt$cell_col else NULL

if (is.null(model_obj) && method %in% two_step) {
  message("Building omnideconv signature/model with method: ", method)
  model_obj <- omnideconv::build_model(
    single_cell_object = sc_obj,
    cell_type_annotations = cell_types,
    cell_type_column_name = cell_col_arg,
    method = method,
    batch_ids = batch_ids,
    bulk_gene_expression = bulk_mat,
    verbose = TRUE
  )
  if (save_model && !is.null(model_obj)) {
    saveRDS(model_obj, out_path(paste0("_", method, "_model.rds")))
  }
}

message("Running omnideconv::deconvolute with method: ", method)
deconv_mat <- omnideconv::deconvolute(
  bulk_gene_expression = bulk_mat,
  model = model_obj,
  method = method,
  single_cell_object = sc_obj,
  cell_type_annotations = cell_types,
  cell_type_column_name = cell_col_arg,
  batch_ids = batch_ids,
  normalize_results = norm_res,
  verbose = TRUE
)

if (is.null(deconv_mat)) stop("omnideconv::deconvolute returned NULL for method '", method, "'")
deconv_mat <- as.matrix(deconv_mat)
if (!all(colnames(bulk_mat) %in% rownames(deconv_mat))) {
  stop("omnideconv output missing bulk samples: ",
       paste(utils::head(setdiff(colnames(bulk_mat), rownames(deconv_mat)), 10L), collapse = ", "))
}
deconv_mat <- deconv_mat[colnames(bulk_mat), , drop = FALSE]
score_df <- immune_format_score_table(deconv_mat, sample_col = "sample")
write.csv(score_df, out_path(paste0("_", method, "_scores.csv")), row.names = FALSE, na = "")

params <- c(
  unlist(opt),
  n_bulk_genes = nrow(bulk_mat),
  n_bulk_samples = ncol(bulk_mat),
  n_cell_types = ncol(deconv_mat),
  omnideconv_version = as.character(utils::packageVersion("omnideconv"))
)
write.csv(data.frame(parameter = names(params), value = as.character(params), stringsAsFactors = FALSE),
          out_path("_parameters.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = out_path("_sessionInfo.txt"))
.tk_repro <- file.path(scripts_dir, "..", "..", "_lib_repro_code.R")
if (!file.exists(.tk_repro)) {
  .tk_sd <- Sys.getenv("TOOLKIT_SKILLS_DIR", "")
  if (nzchar(.tk_sd)) .tk_repro <- file.path(.tk_sd, "_lib_repro_code.R")
}
if (file.exists(.tk_repro)) {
  source(.tk_repro, encoding = "UTF-8")
  .model_saved <- out_path(paste0("_", method, "_model.rds"))
  tk_write_repro_code(
    out_file = out_path("_03_omnideconv_code.R"),
    step_title = "单细胞参考第二代免疫反卷积（omnideconv）",
    skill_name = "immune-infiltration",
    script_name = "03_omnideconv_sc.R",
    packages = c("omnideconv"),
    params = list(
      expr = opt$expr, sc_expr = opt$sc_expr, sc_meta = opt$sc_meta,
      cell_col = opt$cell_col, batch_col = opt$batch_col, method = method,
      model_rds = if (file.exists(.model_saved)) .model_saved else opt$model_rds,
      normalize_results = norm_res, seed = seed_val,
      outdir = opt$outdir, prefix = opt$prefix
    ),
    sections = list(
      list(
        title = "1. 读取单细胞反卷积结果评分表",
        comments = c("输出 <prefix>_<method>_scores.csv 可直接喂给 02_immune_compare_plot.R 做分组统计、比例堆叠图与基因相关性"),
        code = c(
          "set.seed(params$seed)",
          "score_df <- utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_', params$method, '_scores.csv')), check.names = FALSE, stringsAsFactors = FALSE)",
          "print(utils::head(score_df))"
        )
      )
    ),
    outputs = c(
      paste0(opt$prefix, "_", method, "_scores.csv"),
      if (file.exists(.model_saved)) basename(.model_saved),
      paste0(opt$prefix, c("_parameters.csv", "_03_omnideconv_code.R"))
    ),
    wrapper = "skills/immune-infiltration/scripts/run_immune.sh"
  )
}
message("Completed omnideconv (", method, ") -> ", out_path(paste0("_", method, "_scores.csv")))
