# Shared input validation, scale auditing, GSVA compatibility, and statistical helpers
# for immune-infiltration (MIT licensed; invokes installed R packages via public APIs).

immune_split_arg <- function(s) {
  if (is.null(s) || !nzchar(trimws(s))) return(character())
  vals <- trimws(strsplit(s, ",", fixed = TRUE)[[1]])
  vals[nzchar(vals)]
}

immune_read_table <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  if (requireNamespace("data.table", quietly = TRUE)) {
    return(as.data.frame(data.table::fread(path, check.names = FALSE, na.strings = c("", "NA", "NaN"))))
  }
  first_line <- readLines(path, n = 1L, warn = FALSE)
  sep <- if (length(first_line) && grepl("\t", first_line, fixed = TRUE) && !grepl(",", first_line, fixed = TRUE)) "\t" else ","
  read.table(path, header = TRUE, sep = sep, check.names = FALSE, quote = "\"", comment.char = "",
             stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN"))
}

immune_read_expression <- function(path, min_genes = 100L, min_samples = 2L) {
  d <- immune_read_table(path)
  if (ncol(d) < (min_samples + 1L) || nrow(d) < min_genes) {
    stop("Expression must be genes x samples with gene symbol in column 1; need at least ",
         min_genes, " genes and ", min_samples, " samples (got ", nrow(d), " x ", ncol(d) - 1L, ")")
  }
  genes <- trimws(as.character(d[[1]]))
  samples <- trimws(names(d)[-1])
  if (anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes)) {
    stop("Missing or duplicate gene IDs; annotate and collapse probes/duplicates upstream first")
  }
  if (anyNA(samples) || any(!nzchar(samples)) || anyDuplicated(samples)) {
    stop("Missing or duplicate expression sample IDs")
  }

  ensg_frac <- mean(grepl("^ENSG[0-9]+", genes))
  probe_frac <- mean(grepl("(_at$|_s_at$|_x_at$|^AFFX)", genes, ignore.case = TRUE))
  if (ensg_frac > 0.3 || probe_frac > 0.3) {
    stop("Incompatible gene IDs (Ensembl=", round(100 * ensg_frac, 1), "%, probe=",
         round(100 * probe_frac, 1), "%). Bulk immune deconvolution requires HGNC gene symbols.")
  }
  if (mean(genes == tolower(genes)) > 0.5 || mean(grepl("^[A-Z][a-z]{2,}", genes)) > 0.5) {
    warning("Many gene symbols appear lowercase/title-case (e.g. mouse symbols); ",
            "built-in human references require uppercase HGNC symbols (convert orthologs upstream).")
  }

  m <- suppressWarnings(matrix(as.numeric(as.matrix(d[, -1, drop = FALSE])),
                               nrow = nrow(d), dimnames = list(genes, samples)))
  if (any(!is.finite(m))) {
    stop("Expression matrix contains NA/NaN/Inf or non-numeric values; handle missingness upstream explicitly")
  }
  m
}

immune_detect_scale <- function(mat) {
  vals <- as.numeric(mat)
  mn <- min(vals)
  mx <- max(vals)
  q99 <- as.numeric(stats::quantile(vals, probs = 0.99, names = FALSE))
  frac_int <- mean(abs(vals - round(vals)) < 1e-8)
  inferred <- if (mn < -1e-6) {
    "negative_or_centered"
  } else if (mx > 50 && frac_int > 0.98 && any(vals >= 100)) {
    "counts_like"
  } else if (mx <= 50 && q99 <= 30) {
    "log2"
  } else {
    "linear"
  }
  list(inferred = inferred, min = mn, max = mx, q99 = q99, frac_integer = frac_int)
}

immune_method_scale_requirement <- function(method) {
  m <- tolower(method)
  if (m %in% c("cibersort", "cibersort_abs", "epic", "quantiseq", "timer")) return("linear")
  if (m %in% c("mcpcounter", "estimate", "ips", "ssgsea", "gsva")) return("log2")
  if (m == "xcell") return("rank_any_nonneg")
  stop("Unsupported immune method: ", method)
}

immune_is_compositional <- function(method) {
  tolower(method) %in% c(
    "cibersort", "epic", "quantiseq", "omnideconv",
    "bayesprism", "bisque", "cdseq", "cpm", "music", "scdc",
    "autogenes", "bseqsc", "cibersortx", "dwls", "momf", "rectangle", "scaden"
  )
}

immune_prepare_expr_for_method <- function(mat, method, input_scale = "auto", allow_unlog = TRUE) {
  scale_info <- immune_detect_scale(mat)
  req <- immune_method_scale_requirement(method)
  if (!input_scale %in% c("auto", "linear", "log2")) {
    stop("Invalid --input_scale: ", input_scale, " (expected auto, linear, or log2)")
  }
  effective_in <- if (input_scale == "auto") scale_info$inferred else input_scale

  if (effective_in == "counts_like" && req == "linear") {
    stop("Expression looks like raw integer counts (max=", round(scale_info$max, 1),
         ", integer=", round(100 * scale_info$frac_integer, 1),
         "%). Convert counts to TPM/FPKM (gene-length normalized) before running ", method,
         ", or pass --input_scale=linear only if values are genuinely linear non-count intensities.")
  }
  if (effective_in == "counts_like" && req != "linear") {
    warning("Expression looks like raw integer counts for method '", method,
            "'; prefer TPM/FPKM or normalized log2 expression to avoid gene-length / library-size bias.")
  }

  out <- mat
  action <- "kept_as_is"
  note <- ""

  if (req == "linear") {
    if (scale_info$min < -1e-6) {
      stop("Method '", method, "' requires non-negative linear expression (TPM/FPKM or non-log microarray), ",
           "but input has negative values (min=", signif(scale_info$min, 4),
           ", e.g. z-scored or centered matrix). Supply non-log expression upstream.")
    }
    if (effective_in == "log2") {
      if (!isTRUE(allow_unlog)) {
        stop("Method '", method, "' requires linear scale, but input appears log2 (max=",
             round(scale_info$max, 2), ") and --allow_unlog=FALSE.")
      }
      out <- pmax(2^mat - 1, 0)
      action <- "unlog2_2x_minus_1"
      note <- "Converted log2(x+1) input to linear scale via pmax(2^x - 1, 0)"
    }
  } else if (req == "log2") {
    if ((input_scale == "linear" || (effective_in %in% c("linear", "counts_like") && scale_info$max > 50)) &&
        scale_info$min >= 0) {
      out <- log2(mat + 1)
      action <- "log2_x_plus_1"
      note <- "Converted linear expression to log2(x + 1)"
    }
  } else if (req == "rank_any_nonneg") {
    # xCell is rank-based across genes per sample; log2 and linear monotonic transforms yield identical ranks.
    if (nrow(mat) < 5000L) {
      warning("xCell requires at least 5000 overlapping signature genes; current matrix has ", nrow(mat), " rows.")
    }
    action <- "rank_invariant"
    note <- "xCell ranks genes per sample; run all comparison groups together in one matrix"
  }

  list(
    expr = out,
    audit = data.frame(
      method = method,
      required_scale = req,
      input_scale_arg = input_scale,
      inferred_scale = scale_info$inferred,
      min_val = scale_info$min,
      max_val = scale_info$max,
      q99_val = scale_info$q99,
      action = action,
      note = note,
      stringsAsFactors = FALSE
    )
  )
}

immune_read_gmt <- function(path) {
  if (!file.exists(path)) stop("GMT file not found: ", path)
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  lines <- lines[nzchar(trimws(lines))]
  sets <- list()
  for (ln in lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3L) next
    nm <- trimws(parts[1])
    genes <- unique(trimws(parts[-(1:2)]))
    genes <- genes[nzchar(genes)]
    if (nzchar(nm) && length(genes) > 0L) sets[[nm]] <- genes
  }
  if (!length(sets)) stop("No valid gene sets parsed from GMT: ", path)
  sets
}

immune_run_gsva_compat <- function(expr_mat, gene_sets, method = c("ssgsea", "gsva"),
                                   min_size = 5L, max_size = 500L, alpha = 0.25, normalize = TRUE) {
  method <- match.arg(method)
  if (!requireNamespace("GSVA", quietly = TRUE)) {
    stop("Missing Bioconductor package: GSVA. Install via BiocManager::install('GSVA')")
  }
  mat <- as.matrix(expr_mat)
  storage.mode(mat) <- "double"
  ver <- utils::packageVersion("GSVA")
  if (ver >= "1.50.0") {
    param <- if (method == "ssgsea") {
      GSVA::ssgseaParam(exprData = mat, geneSets = gene_sets,
                        minSize = min_size, maxSize = max_size,
                        alpha = alpha, normalize = normalize)
    } else {
      GSVA::gsvaParam(exprData = mat, geneSets = gene_sets,
                      minSize = min_size, maxSize = max_size, kcdf = "Gaussian")
    }
    res <- GSVA::gsva(param, verbose = FALSE)
  } else {
    res <- if (method == "ssgsea") {
      GSVA::gsva(mat, gene_sets, method = "ssgsea", min.sz = min_size, max.sz = max_size,
                 tau = alpha, ssgsea.norm = normalize, verbose = FALSE)
    } else {
      GSVA::gsva(mat, gene_sets, method = "gsva", kcdf = "Gaussian",
                 min.sz = min_size, max.sz = max_size, verbose = FALSE)
    }
  }
  as.matrix(res)
}

immune_normalize_na <- function(x) {
  v <- trimws(as.character(x))
  v[is.na(v) | tolower(v) %in% c("", "na", "n/a", "nan", "?", "null", "---")] <- NA_character_
  v
}

immune_align_groups <- function(meta, samples, sample_col = "sample", group_col = "group") {
  if (!sample_col %in% names(meta)) stop("Group table missing sample column: ", sample_col)
  if (!group_col %in% names(meta)) stop("Group table missing group column: ", group_col)
  ids <- trimws(as.character(meta[[sample_col]]))
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Missing or duplicate sample IDs in group table column '", sample_col, "'")
  }
  j <- match(samples, ids)
  if (anyNA(j)) {
    stop("Group table does not cover all samples: ",
         paste(utils::head(samples[is.na(j)], 10L), collapse = ", "))
  }
  aligned <- meta[j, , drop = FALSE]
  aligned[[sample_col]] <- samples
  aligned[[group_col]] <- immune_normalize_na(aligned[[group_col]])
  rownames(aligned) <- samples
  aligned
}

immune_strip_qc_cols <- function(df, sample_col = "sample") {
  all_cols <- setdiff(names(df), sample_col)
  qc_pat <- "^(P[-_.]?value|Correlation|RMSE)(_[A-Za-z0-9]+)?$|^Absolute[_ ]score"
  is_qc <- grepl(qc_pat, all_cols, ignore.case = TRUE)
  list(
    cell_cols = all_cols[!is_qc],
    qc_cols = all_cols[is_qc]
  )
}

immune_format_score_table <- function(mat_samples_by_cells, sample_col = "sample") {
  df <- as.data.frame(mat_samples_by_cells, check.names = FALSE, stringsAsFactors = FALSE)
  out <- cbind(setNames(data.frame(rownames(df), stringsAsFactors = FALSE), sample_col), df)
  rownames(out) <- NULL
  out
}

immune_compare_groups <- function(score_mat, groups, group_order = NULL, min_group_n = 2L) {
  g <- immune_normalize_na(groups)
  keep <- !is.na(g)
  if (sum(keep) < 4L) stop("Too few samples with valid group labels: ", sum(keep))
  score_mat <- as.matrix(score_mat[keep, , drop = FALSE])
  g <- g[keep]
  levels_found <- if (!is.null(group_order) && length(group_order)) {
    missing_lv <- setdiff(group_order, unique(g))
    if (length(missing_lv)) stop("Requested --group_order levels not found in data: ", paste(missing_lv, collapse = ", "))
    extra_lv <- setdiff(sort(unique(g)), group_order)
    c(group_order, extra_lv)
  } else {
    sort(unique(g))
  }
  if (length(levels_found) < 2L) stop("Group column needs at least 2 non-missing levels (found: ", paste(levels_found, collapse = ", "), ")")
  g_fac <- factor(g, levels = levels_found)
  counts <- as.integer(table(g_fac))
  names(counts) <- levels_found

  cells <- colnames(score_mat)
  rows <- vector("list", length(cells))
  pairwise_rows <- list()

  for (idx in seq_along(cells)) {
    cell <- cells[idx]
    vals <- as.numeric(score_mat[, idx])
    ok <- is.finite(vals) & !is.na(g_fac)
    v <- vals[ok]
    gf <- droplevels(g_fac[ok])
    lv_ok <- levels(gf)
    tab <- table(gf)

    base_row <- list(
      cell_type = cell,
      test = if (length(levels_found) == 2L) "wilcoxon" else "kruskal_wallis",
      n_total = length(v),
      n_groups = length(lv_ok),
      groups = paste(levels_found, collapse = "|"),
      p = NA_real_,
      effect = NA_real_,
      effect_metric = if (length(levels_found) == 2L) "rank_biserial_r" else "epsilon_sq",
      status = "ok"
    )
    for (lv in levels_found) {
      lv_v <- v[gf == lv]
      base_row[[paste0("n_", lv)]] <- length(lv_v)
      base_row[[paste0("median_", lv)]] <- if (length(lv_v)) stats::median(lv_v) else NA_real_
      base_row[[paste0("mean_", lv)]] <- if (length(lv_v)) mean(lv_v) else NA_real_
    }

    if (length(lv_ok) < 2L || any(as.integer(tab) < min_group_n)) {
      base_row$status <- "insufficient_samples"
    } else if (stats::sd(v) == 0) {
      base_row$status <- "constant"
    } else if (length(levels_found) == 2L) {
      x1 <- v[gf == levels_found[1L]]
      x2 <- v[gf == levels_found[2L]]
      wt <- suppressWarnings(stats::wilcox.test(x2, x1, exact = FALSE))
      base_row$p <- as.numeric(wt$p.value)
      # Rank-biserial correlation for group2 vs group1: positive means higher in levels_found[2]
      u_stat <- as.numeric(wt$statistic)
      base_row$effect <- (2 * u_stat) / (length(x1) * length(x2)) - 1
    } else {
      kt <- stats::kruskal.test(v ~ gf)
      base_row$p <- as.numeric(kt$p.value)
      h_stat <- as.numeric(kt$statistic)
      n_all <- length(v)
      k_grp <- length(lv_ok)
      base_row$effect <- max(0, (h_stat - k_grp + 1) / max(1, n_all - k_grp))
      cmb <- utils::combn(levels_found, 2L, simplify = FALSE)
      for (pair in cmb) {
        a <- v[gf == pair[1L]]
        b <- v[gf == pair[2L]]
        pw_p <- if (length(a) >= min_group_n && length(b) >= min_group_n && stats::sd(c(a, b)) > 0) {
          as.numeric(suppressWarnings(stats::wilcox.test(b, a, exact = FALSE))$p.value)
        } else {
          NA_real_
        }
        pairwise_rows[[length(pairwise_rows) + 1L]] <- data.frame(
          cell_type = cell,
          group1 = pair[1L],
          group2 = pair[2L],
          n1 = length(a),
          n2 = length(b),
          median_diff = if (length(a) && length(b)) stats::median(b) - stats::median(a) else NA_real_,
          p = pw_p,
          stringsAsFactors = FALSE
        )
      }
    }
    rows[[idx]] <- as.data.frame(base_row, check.names = FALSE, stringsAsFactors = FALSE)
  }

  stats_df <- do.call(rbind, rows)
  stats_df$q <- stats::p.adjust(stats_df$p, method = "BH")
  # Place q right after p for readability
  col_order <- names(stats_df)
  p_pos <- match("p", col_order)
  col_order <- append(setdiff(col_order, "q"), "q", after = p_pos)
  stats_df <- stats_df[, col_order, drop = FALSE]
  rownames(stats_df) <- NULL

  pairwise_df <- if (length(pairwise_rows)) {
    pw <- do.call(rbind, pairwise_rows)
    pw$q <- stats::p.adjust(pw$p, method = "BH")
    rownames(pw) <- NULL
    pw
  } else {
    NULL
  }

  list(stats = stats_df, pairwise = pairwise_df, levels = levels_found, counts = counts)
}

immune_gene_correlation <- function(score_mat, expr_mat, genes, method = c("spearman", "pearson"), min_n = 5L) {
  method <- match.arg(method)
  common_samples <- intersect(rownames(score_mat), colnames(expr_mat))
  if (length(common_samples) < min_n) {
    stop("Too few shared samples between scores and expression: ", length(common_samples))
  }
  present <- intersect(genes, rownames(expr_mat))
  missing_genes <- setdiff(genes, rownames(expr_mat))
  if (!length(present)) {
    stop("None of the requested genes were found in expression matrix: ", paste(genes, collapse = ", "))
  }
  if (length(missing_genes)) {
    warning("Genes not found in expression matrix and skipped: ", paste(missing_genes, collapse = ", "))
  }

  s_sub <- as.matrix(score_mat[common_samples, , drop = FALSE])
  e_sub <- as.matrix(expr_mat[present, common_samples, drop = FALSE])
  cells <- colnames(s_sub)
  out <- vector("list", length(present) * length(cells))
  k <- 0L
  for (gn in present) {
    gx <- as.numeric(e_sub[gn, ])
    for (cell in cells) {
      k <- k + 1L
      cy <- as.numeric(s_sub[, cell])
      ok <- is.finite(gx) & is.finite(cy)
      n_ok <- sum(ok)
      r_val <- NA_real_; p_val <- NA_real_; status <- "ok"
      if (n_ok < min_n) {
        status <- "insufficient_samples"
      } else if (stats::sd(gx[ok]) == 0 || stats::sd(cy[ok]) == 0) {
        status <- "constant"
      } else {
        ct <- suppressWarnings(stats::cor.test(gx[ok], cy[ok], method = method, exact = FALSE))
        r_val <- unname(as.numeric(ct$estimate))
        p_val <- as.numeric(ct$p.value)
      }
      out[[k]] <- data.frame(gene = gn, cell_type = cell, method = method,
                             n = n_ok, r = r_val, p = p_val, status = status,
                             stringsAsFactors = FALSE)
    }
  }
  res <- do.call(rbind, out)
  res$q <- stats::p.adjust(res$p, method = "BH")
  res <- res[, c("gene", "cell_type", "method", "n", "r", "p", "q", "status"), drop = FALSE]
  rownames(res) <- NULL
  list(table = res, present_genes = present, missing_genes = missing_genes, n_samples = length(common_samples))
}
