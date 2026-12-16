#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, warn = 1)

defaults <- list(
  expr = "",
  methods = "cibersort,mcpcounter,estimate",
  arrays = "FALSE",
  tumor = "TRUE",
  perm = "1000",
  scale_mrna = "TRUE",
  platform = "affymetrix",
  indications = "",
  gmt = "",
  iobr_sig_group = "",
  xcell_engine = "auto",
  input_scale = "auto",
  allow_unlog = "TRUE",
  cibersort_p_cutoff = "",
  filter_cibersort_p = "FALSE",
  min_geneset_size = "5",
  max_geneset_size = "500",
  ssgsea_alpha = "0.25",
  ssgsea_norm = "TRUE",
  outdir = "immune_out",
  prefix = "immune",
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
    "Bulk Immune Infiltration Analysis (IOBR / xCell / GSVA)\n",
    "Usage:\n",
    "  01_immune_deconv.R --expr=expression.csv --methods=cibersort,xcell,mcpcounter --outdir=immune_out\n\n",
    "Supported --methods (comma-separated):\n",
    "  cibersort, cibersort_abs, epic, quantiseq, mcpcounter, xcell, estimate, ips, timer, ssgsea, gsva\n\n",
    "Key options:\n",
    "  --expr=<csv|tsv>          Genes x samples matrix (HGNC uppercase symbols, never raw counts)\n",
    "  --methods=<list>          Default: cibersort,mcpcounter,estimate\n",
    "  --arrays=TRUE|FALSE       Microarray mode (QN on in CIBERSORT, rnaseq=FALSE in xCell, arrays in quanTIseq)\n",
    "  --tumor=TRUE|FALSE        Tumor mode for EPIC (TRef vs BRef) and quanTIseq (default: TRUE)\n",
    "  --perm=1000               CIBERSORT permutations (default: 1000)\n",
    "  --indications=<cancer>    TIMER cancer type (e.g. brca, stad, paad; 1 value or comma list matching samples)\n",
    "  --gmt=<file.gmt>          Immune marker GMT for ssgsea/gsva\n",
    "  --iobr_sig_group=<name>   Optional IOBR signature subset for ssgsea/gsva (bindea|danaher|rooney|all_immune)\n",
    "  --xcell_engine=auto|xCell|IOBR  Prefer standalone xCell or IOBR::deconvo_tme(method='xcell')\n",
    "  --input_scale=auto|linear|log2  Explicit scale override (default: auto detect & audit)\n",
    "  --allow_unlog=TRUE|FALSE  Allow 2^x - 1 conversion for linear-only methods when log2 detected (default: TRUE)\n",
    "  --cibersort_p_cutoff=0.05 Optional CIBERSORT P-value flag/filter cutoff\n",
    "  --filter_cibersort_p=FALSE Whether to drop samples above --cibersort_p_cutoff (default: FALSE, flag only)\n",
    "  --outdir=immune_out       Output directory\n",
    "  --prefix=immune           Output file prefix\n",
    "  --seed=20261014           Random seed\n",
    sep = ""
  )
  quit(status = 0)
}

if (!nzchar(opt$expr)) stop("--expr is required")

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
scripts_dir <- Sys.getenv("IMMUNE_SKILL_SCRIPTS", "")
if (!nzchar(scripts_dir)) {
  scripts_dir <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1])) else "."
}
source(file.path(scripts_dir, "lib_immune.R"), encoding = "UTF-8")

bool_arg <- function(val, name) {
  u <- toupper(trimws(as.character(val)))
  if (u %in% c("TRUE", "T", "1", "YES")) return(TRUE)
  if (u %in% c("FALSE", "F", "0", "NO")) return(FALSE)
  stop("Invalid boolean argument --", name, "=", val)
}

int_arg <- function(val, name, lo) {
  v <- suppressWarnings(as.numeric(val))
  if (length(v) != 1L || !is.finite(v) || v < lo || v != floor(v)) {
    stop("Invalid integer argument --", name, "=", val)
  }
  as.integer(v)
}

methods <- tolower(immune_split_arg(opt$methods))
supported <- c("cibersort", "cibersort_abs", "epic", "quantiseq", "mcpcounter",
               "xcell", "estimate", "ips", "timer", "ssgsea", "gsva")
if (!length(methods) || any(!methods %in% supported)) {
  stop("Unsupported --methods: ", paste(setdiff(methods, supported), collapse = ", "),
       "\nSupported: ", paste(supported, collapse = ", "))
}
methods <- unique(methods)

is_arrays <- bool_arg(opt$arrays, "arrays")
is_tumor <- bool_arg(opt$tumor, "tumor")
scale_mrna <- bool_arg(opt$scale_mrna, "scale_mrna")
allow_unlog <- bool_arg(opt$allow_unlog, "allow_unlog")
filter_cs_p <- bool_arg(opt$filter_cibersort_p, "filter_cibersort_p")
ssgsea_norm <- bool_arg(opt$ssgsea_norm, "ssgsea_norm")
perm_n <- int_arg(opt$perm, "perm", 0L)
min_gs <- int_arg(opt$min_geneset_size, "min_geneset_size", 1L)
max_gs <- int_arg(opt$max_geneset_size, "max_geneset_size", min_gs)
ssgsea_alpha <- suppressWarnings(as.numeric(opt$ssgsea_alpha))
if (!is.finite(ssgsea_alpha)) stop("Invalid --ssgsea_alpha: ", opt$ssgsea_alpha)
seed_val <- int_arg(opt$seed, "seed", 0L)

set.seed(seed_val)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
out_path <- function(suffix) file.path(opt$outdir, paste0(opt$prefix, suffix))
write_csv_clean <- function(df, suffix) write.csv(df, out_path(suffix), row.names = FALSE, na = "")

expr_raw <- immune_read_expression(opt$expr)
samples <- colnames(expr_raw)
message("Loaded expression: ", nrow(expr_raw), " genes x ", ncol(expr_raw), " samples")

# Validate package availability up front for requested methods
xcell_engine <- tolower(trimws(opt$xcell_engine))
if (!xcell_engine %in% c("auto", "xcell", "iobr")) {
  stop("Invalid --xcell_engine: ", opt$xcell_engine, " (expected auto, xCell, or IOBR)")
}
use_xcell_pkg <- ("xcell" %in% methods) &&
  (xcell_engine == "xcell" || (xcell_engine == "auto" && requireNamespace("xCell", quietly = TRUE)))
iobr_methods <- intersect(methods, c("cibersort", "cibersort_abs", "epic", "quantiseq",
                                     "mcpcounter", "estimate", "ips", "timer"))
need_iobr <- length(iobr_methods) > 0L || (("xcell" %in% methods) && !use_xcell_pkg)
if (need_iobr && !requireNamespace("IOBR", quietly = TRUE)) {
  stop("Missing R package 'IOBR' required for methods: ", paste(intersect(methods, c(iobr_methods, "xcell")), collapse = ", "),
       "\nInstall via: remotes::install_github('IOBR/IOBR')")
}
if ("xcell" %in% methods && xcell_engine == "xcell" && !requireNamespace("xCell", quietly = TRUE)) {
  stop("Missing R package 'xCell'. Install via: remotes::install_github('dviraran/xCell') or use --xcell_engine=IOBR")
}
if (any(methods %in% c("ssgsea", "gsva")) && !requireNamespace("GSVA", quietly = TRUE)) {
  stop("Missing Bioconductor package 'GSVA'. Install via: BiocManager::install('GSVA')")
}
if (any(methods %in% c("cibersort", "cibersort_abs")) && !requireNamespace("e1071", quietly = TRUE)) {
  stop("Missing CRAN package 'e1071' required for CIBERSORT. Install via: install.packages('e1071')")
}

resolve_ssgsea_gene_sets <- function() {
  if (nzchar(opt$gmt)) {
    return(immune_read_gmt(opt$gmt))
  }
  if (nzchar(opt$iobr_sig_group)) {
    if (!requireNamespace("IOBR", quietly = TRUE)) {
      stop("--iobr_sig_group requires IOBR package, or provide --gmt=<immune_markers.gmt>")
    }
    env <- new.env(parent = emptyenv())
    utils::data("signature_collection", package = "IOBR", envir = env)
    sigs <- env$signature_collection
    key <- tolower(trimws(opt$iobr_sig_group))
    pat <- switch(
      key,
      bindea = "_Bindea_et_al$",
      danaher = "_Danaher_et_al$",
      rooney = "_Rooney_et_al$",
      all_immune = "(_Bindea_et_al$|_Danaher_et_al$|_Rooney_et_al$|^Immune_Checkpoint$|^MDSC_Wang_et_al$|^T_cell_inflamed_GEP_Ayers_et_al$)",
      stop("Unknown --iobr_sig_group: ", opt$iobr_sig_group, " (expected bindea, danaher, rooney, or all_immune)")
    )
    picked <- sigs[grep(pat, names(sigs))]
    if (!length(picked)) stop("No signatures matched --iobr_sig_group=", opt$iobr_sig_group)
    return(picked)
  }
  stop("Methods 'ssgsea'/'gsva' require either --gmt=<immune_markers.gmt> or --iobr_sig_group=bindea|danaher|rooney|all_immune")
}

scale_audits <- list()
all_method_tables <- list()

for (m in methods) {
  message("Running immune method: ", m)
  prep <- immune_prepare_expr_for_method(expr_raw, m, input_scale = opt$input_scale, allow_unlog = allow_unlog)
  scale_audits[[length(scale_audits) + 1L]] <- prep$audit
  mat <- prep$expr

  score_df <- NULL

  if (m %in% c("ssgsea", "gsva")) {
    gsets <- resolve_ssgsea_gene_sets()
    es <- immune_run_gsva_compat(
      mat, gsets, method = m,
      min_size = min_gs, max_size = max_gs,
      alpha = ssgsea_alpha, normalize = ssgsea_norm
    )
    score_df <- immune_format_score_table(t(es), sample_col = "sample")
  } else if (m == "xcell" && use_xcell_pkg) {
    res_xc <- xCell::xCellAnalysis(mat, rnaseq = !is_arrays, parallel.sz = 1)
    if (!is.matrix(res_xc) && !is.data.frame(res_xc)) {
      stop("xCell failed (returned: ", paste(as.character(res_xc), collapse = " "),
           "); verify >= 5000 overlapping HGNC genes with xCell reference")
    }
    res_mat <- t(as.matrix(res_xc))
    res_mat <- res_mat[samples, , drop = FALSE]
    score_df <- immune_format_score_table(res_mat, sample_col = "sample")
  } else {
    # Invoke IOBR::deconvo_tme
    ind_vec <- NULL
    if (m == "timer") {
      raw_ind <- immune_split_arg(opt$indications)
      if (!length(raw_ind)) stop("Method 'timer' requires --indications=<cancer_type> (e.g. --indications=paad or brca)")
      ind_vec <- if (length(raw_ind) == 1L) rep(tolower(raw_ind), ncol(mat)) else tolower(raw_ind)
      if (length(ind_vec) != ncol(mat)) {
        stop("--indications length (", length(ind_vec), ") must be 1 or match sample count (", ncol(mat), ")")
      }
    }
    iobr_args <- list(
      eset = mat,
      method = m,
      arrays = is_arrays,
      tumor = is_tumor,
      perm = perm_n,
      scale_mrna = scale_mrna,
      group_list = ind_vec,
      platform = opt$platform,
      absolute.mode = (m == "cibersort_abs")
    )
    if (m %in% c("cibersort", "cibersort_abs")) iobr_args$seed <- seed_val
    res_iobr <- do.call(IOBR::deconvo_tme, iobr_args)
    if (is.null(res_iobr) || !nrow(res_iobr)) stop("Method '", m, "' returned empty result")
    res_df <- as.data.frame(res_iobr, check.names = FALSE, stringsAsFactors = FALSE)
    if (!"ID" %in% names(res_df)) stop("Unexpected IOBR output format for method '", m, "': missing ID column")
    j <- match(samples, as.character(res_df$ID))
    if (anyNA(j)) stop("IOBR output did not preserve all sample IDs for method '", m, "'")
    res_df <- res_df[j, , drop = FALSE]
    names(res_df)[names(res_df) == "ID"] <- "sample"
    rownames(res_df) <- NULL

    if (m %in% c("cibersort", "cibersort_abs")) {
      split_cols <- immune_strip_qc_cols(res_df, sample_col = "sample")
      if (length(split_cols$qc_cols)) {
        qc_df <- res_df[, c("sample", split_cols$qc_cols), drop = FALSE]
        if (nzchar(opt$cibersort_p_cutoff)) {
          p_cut <- suppressWarnings(as.numeric(opt$cibersort_p_cutoff))
          if (!is.finite(p_cut) || p_cut <= 0 || p_cut > 1) stop("Invalid --cibersort_p_cutoff: ", opt$cibersort_p_cutoff)
          p_col <- grep("^P[-_.]?value", split_cols$qc_cols, ignore.case = TRUE, value = TRUE)[1]
          if (!is.na(p_col)) {
            qc_df$pass_p_cutoff <- is.finite(qc_df[[p_col]]) & qc_df[[p_col]] <= p_cut
            message("CIBERSORT P <= ", p_cut, ": ", sum(qc_df$pass_p_cutoff), "/", nrow(qc_df), " samples passed")
            if (filter_cs_p) {
              res_df <- res_df[qc_df$pass_p_cutoff, , drop = FALSE]
              if (!nrow(res_df)) {
                warning("All samples failed --cibersort_p_cutoff=", p_cut, "; filtered CIBERSORT table is empty")
              }
            }
          }
        }
        write_csv_clean(qc_df, paste0("_", m, "_qc.csv"))
      }
      score_df <- res_df[, c("sample", split_cols$cell_cols), drop = FALSE]
    } else {
      score_df <- res_df
    }
  }

  write_csv_clean(score_df, paste0("_", m, "_scores.csv"))
  # Prefix columns when combining across methods unless already suffixed
  comb_df <- score_df
  cell_names <- setdiff(names(comb_df), "sample")
  suffix <- paste0("_", m)
  need_suf <- !grepl(paste0(suffix, "$"), cell_names, ignore.case = TRUE)
  names(comb_df)[match(cell_names[need_suf], names(comb_df))] <- paste0(cell_names[need_suf], suffix)
  all_method_tables[[m]] <- comb_df
}

# Merge all method score tables on sample
merged <- all_method_tables[[1L]]
if (length(all_method_tables) > 1L) {
  for (i in 2:length(all_method_tables)) {
    merged <- merge(merged, all_method_tables[[i]], by = "sample", all = TRUE, sort = FALSE)
  }
}
merged <- merged[match(intersect(samples, merged$sample), merged$sample), , drop = FALSE]
write_csv_clean(merged, "_all_scores.csv")
write_csv_clean(do.call(rbind, scale_audits), "_scale_audit.csv")

params <- c(
  unlist(opt),
  n_genes = nrow(expr_raw),
  n_samples = ncol(expr_raw),
  methods_executed = paste(methods, collapse = ","),
  GSVA_version = if (requireNamespace("GSVA", quietly = TRUE)) as.character(utils::packageVersion("GSVA")) else "not_installed",
  IOBR_version = if (requireNamespace("IOBR", quietly = TRUE)) as.character(utils::packageVersion("IOBR")) else "not_installed",
  xCell_version = if (requireNamespace("xCell", quietly = TRUE)) as.character(utils::packageVersion("xCell")) else "not_installed"
)
write_csv_clean(data.frame(parameter = names(params), value = as.character(params), stringsAsFactors = FALSE), "_parameters.csv")
capture.output(sessionInfo(), file = out_path("_sessionInfo.txt"))
.tk_repro <- file.path(scripts_dir, "..", "..", "_lib_repro_code.R")
if (!file.exists(.tk_repro)) {
  .tk_sd <- Sys.getenv("TOOLKIT_SKILLS_DIR", "")
  if (nzchar(.tk_sd)) .tk_repro <- file.path(.tk_sd, "_lib_repro_code.R")
}
if (file.exists(.tk_repro)) {
  source(.tk_repro, encoding = "UTF-8")
  .imm_qc_files <- paste0(opt$prefix, "_", intersect(methods, c("cibersort", "cibersort_abs")), "_qc.csv")
  .imm_qc_files <- .imm_qc_files[file.exists(file.path(opt$outdir, .imm_qc_files))]
  tk_write_repro_code(
    out_file = out_path("_01_immune_deconv_code.R"),
    step_title = "Bulk 免疫浸润与微环境评分计算（IOBR / xCell / GSVA）",
    skill_name = "immune-infiltration",
    script_name = "01_immune_deconv.R",
    packages = unique(c(if (need_iobr) "IOBR", if (use_xcell_pkg) "xCell",
                        if (any(methods %in% c("ssgsea", "gsva"))) "GSVA",
                        if (any(methods %in% c("cibersort", "cibersort_abs"))) "e1071")),
    params = list(
      expr = opt$expr, methods = methods, xcell_engine = if (use_xcell_pkg) "xCell" else if ("xcell" %in% methods) "IOBR" else "none",
      arrays = is_arrays, tumor = is_tumor,
      perm = perm_n, scale_mrna = scale_mrna, platform = opt$platform,
      indications = opt$indications, gmt = opt$gmt, iobr_sig_group = opt$iobr_sig_group,
      input_scale = opt$input_scale, allow_unlog = allow_unlog, seed = seed_val,
      outdir = opt$outdir, prefix = opt$prefix
    ),
    sections = list(
      list(
        title = "1. 读取尺度审计表与已计算的免疫浸润评分矩阵",
        comments = c("所有方法的表达尺度转换记录在 _scale_audit.csv，评分表可直接传给 02_immune_compare_plot.R"),
        code = c(
          "set.seed(params$seed)",
          "scale_audit <- utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_scale_audit.csv')), stringsAsFactors = FALSE)",
          "print(scale_audit)",
          "scores_list <- setNames(lapply(params$methods, function(m) {",
          "  utils::read.csv(file.path(params$outdir, paste0(params$prefix, '_', m, '_scores.csv')), check.names = FALSE, stringsAsFactors = FALSE)",
          "}), params$methods)"
        )
      )
    ),
    outputs = c(paste0(opt$prefix, "_", methods, "_scores.csv"),
                .imm_qc_files,
                paste0(opt$prefix, c("_all_scores.csv", "_scale_audit.csv", "_parameters.csv", "_01_immune_deconv_code.R"))),
    wrapper = "skills/immune-infiltration/scripts/run_immune.sh"
  )
}
message("Completed immune infiltration scoring for ", length(methods), " method(s) -> ", opt$outdir)
