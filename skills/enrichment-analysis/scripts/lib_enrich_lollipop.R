## ===========================================================================
## lib_enrich_lollipop.R -- Publication-grade separate GO & KEGG lollipop plots
## Pure ggplot2 (no gground/ggprism dependency), ASCII-only plot labels.
## ===========================================================================

.parse_ratio_vec <- function(x) {
  if (is.null(x)) return(rep(NA_real_, 0L))
  vapply(as.character(x), function(s) {
    s <- trimws(s)
    if (is.na(s) || !nzchar(s)) return(NA_real_)
    if (grepl("/", s, fixed = TRUE)) {
      parts <- strsplit(s, "/", fixed = TRUE)[[1]]
      if (length(parts) >= 2L) {
        num <- suppressWarnings(as.numeric(parts[1L]))
        den <- suppressWarnings(as.numeric(parts[2L]))
        if (is.finite(num) && is.finite(den) && den > 0) return(num / den)
      }
      return(NA_real_)
    }
    suppressWarnings(as.numeric(s))
  }, numeric(1), USE.NAMES = FALSE)
}

.wrap_pathway_label <- function(s, width = 52L) {
  s <- trimws(as.character(s))
  if (is.na(s) || !nzchar(s)) return("")
  ## Offline MSigDB KEGG names use underscores without spaces; replace '_' with ' '
  ## only when no spaces exist so strwrap can break long labels cleanly.
  display <- if (!grepl(" ", s, fixed = TRUE) && grepl("_", s, fixed = TRUE)) {
    gsub("_+", " ", s)
  } else {
    s
  }
  paste(strwrap(display, width = max(20L, as.integer(width))), collapse = "\n")
}

.safe_neglog10 <- function(p) {
  p <- suppressWarnings(as.numeric(p))
  pos <- p[is.finite(p) & p > 0]
  floor_p <- if (length(pos)) min(min(pos) / 10, 1e-300) else 1e-300
  p_clamped <- ifelse(is.finite(p) & p <= 0, floor_p, p)
  -log10(p_clamped)
}

.select_lollipop_terms <- function(df, top_n, per_group = FALSE, dedup = TRUE) {
  if (is.null(df) || !nrow(df)) return(df[0, , drop = FALSE])
  d <- df[!is.na(df$p.adjust) & !is.na(df$Description) & nzchar(trimws(df$Description)), , drop = FALSE]
  if (!nrow(d)) return(d)
  d <- d[order(d$p.adjust, -ifelse(is.na(d$Count), 0, d$Count), d$Description), , drop = FALSE]
  if (isTRUE(dedup)) {
    d <- d[!duplicated(paste(d$ONTOLOGY, d$p.adjust, sep = "||")), , drop = FALSE]
  }
  if (isTRUE(per_group)) {
    cats <- intersect(c("BP", "CC", "MF"), unique(d$ONTOLOGY))
    cats <- c(cats, setdiff(sort(unique(d$ONTOLOGY)), cats))
    parts <- lapply(cats, function(k) {
      sub_d <- d[d$ONTOLOGY == k, , drop = FALSE]
      if (top_n > 0) utils::head(sub_d, top_n) else sub_d
    })
    out <- do.call(rbind, parts)
  } else {
    out <- if (top_n > 0) utils::head(d, top_n) else d
  }
  rownames(out) <- NULL
  out
}

build_enrich_lollipop <- function(df,
                                  kind = c("GO", "KEGG"),
                                  x_metric = c("generatio", "log10padj"),
                                  wrap_chars = 52L,
                                  title = NULL,
                                  subtitle = NULL) {
  kind <- match.arg(kind)
  x_metric <- match.arg(x_metric)
  if (is.null(df) || !nrow(df)) return(NULL)

  d <- df
  d$neg_log10_padj <- .safe_neglog10(d$p.adjust)
  d$Count <- suppressWarnings(as.numeric(d$Count))
  d$Count[!is.finite(d$Count)] <- 1
  d$gene_ratio <- if ("GeneRatio" %in% names(d)) .parse_ratio_vec(d$GeneRatio) else rep(NA_real_, nrow(d))

  use_ratio <- (x_metric == "generatio") && all(is.finite(d$gene_ratio)) && any(d$gene_ratio > 0)
  d$x_val <- if (use_ratio) d$gene_ratio else d$neg_log10_padj
  x_lab <- if (use_ratio) "GeneRatio" else "-log10(p.adjust)"

  d$label_wrapped <- vapply(d$Description, .wrap_pathway_label, character(1),
                            width = wrap_chars, USE.NAMES = FALSE)
  ## Unique key prevents factor collisions when identical descriptions appear across BP/CC/MF
  d$y_key <- paste(d$ONTOLOGY, seq_len(nrow(d)), d$label_wrapped, sep = "||")

  if (kind == "GO") {
    ont_lv <- intersect(c("BP", "CC", "MF"), unique(d$ONTOLOGY))
    ont_lv <- c(ont_lv, setdiff(sort(unique(d$ONTOLOGY)), ont_lv))
    d$ONTOLOGY <- factor(d$ONTOLOGY, levels = ont_lv)
    d <- d[order(d$ONTOLOGY, d$x_val, d$neg_log10_padj, d$Count), , drop = FALSE]
  } else {
    d <- d[order(d$x_val, d$neg_log10_padj, d$Count), , drop = FALSE]
  }
  d$y_key <- factor(d$y_key, levels = d$y_key)

  ## Rich medium-dark journal palette so white bold Count labels stay crisp across the entire range
  grad_cols <- c("#1E4E8C", "#5B3A9E", "#C84B11", "#8F1D2C")
  c_rng <- range(d$Count, na.rm = TRUE)
  c_breaks <- if (all(is.finite(c_rng)) && diff(c_rng) > 0) {
    unique(round(seq(c_rng[1L], c_rng[2L], length.out = 4L)))
  } else {
    unique(round(c_rng[1L]))
  }
  x_max <- max(d$x_val, na.rm = TRUE)
  if (!is.finite(x_max) || x_max <= 0) x_max <- 1

  ## Format y-axis labels by stripping the internal "ONTOLOGY||row||" prefix
  clean_y <- function(keys) sub("^[^|]+\\|\\|[0-9]+\\|\\|", "", keys)

  plot_title <- if (!is.null(title) && nzchar(title)) {
    title
  } else if (kind == "GO") {
    "GO Enrichment Analysis (BP / CC / MF)"
  } else {
    "KEGG Pathway Enrichment Analysis"
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x_val, y = .data$y_key)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = .data$x_val, y = .data$y_key, yend = .data$y_key,
                   color = .data$neg_log10_padj),
      linewidth = 1.15, alpha = 0.72, lineend = "round", show.legend = FALSE
    ) +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$Count, fill = .data$neg_log10_padj),
      shape = 21, color = "#1F2937", stroke = 0.45
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = as.integer(round(.data$Count))),
      color = "white", size = 2.45, fontface = "bold"
    ) +
    ggplot2::scale_y_discrete(labels = clean_y) +
    ggplot2::scale_x_continuous(
      limits = c(0, x_max * 1.12),
      expand = ggplot2::expansion(mult = c(0, 0.03))
    ) +
    ggplot2::scale_fill_gradientn(
      colours = grad_cols,
      name = "-log10(p.adjust)"
    ) +
    ggplot2::scale_color_gradientn(colours = grad_cols) +
    ggplot2::scale_size_continuous(
      name = "Gene Count",
      range = c(5.8, 11.0),
      breaks = c_breaks
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(barwidth = 0.9, barheight = 6.5, order = 1),
      size = ggplot2::guide_legend(
        override.aes = list(fill = "#4A5568", color = "#1F2937"),
        order = 2
      )
    ) +
    ggplot2::labs(
      title = plot_title,
      subtitle = subtitle,
      x = x_lab,
      y = NULL
    ) +
    ggplot2::theme_bw(base_size = 10.5) +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "#E5E7EB", linewidth = 0.4, linetype = "dashed"),
      panel.border = ggplot2::element_rect(color = "#CBD5E1", linewidth = 0.7),
      axis.text.y = ggplot2::element_text(color = "#1F2937", size = 9.2, lineheight = 0.92),
      axis.text.x = ggplot2::element_text(color = "#374151", size = 9),
      axis.title.x = ggplot2::element_text(color = "#111827", size = 10.5, face = "bold", margin = ggplot2::margin(t = 7)),
      axis.ticks.y = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(color = "#111827", size = 12.5, face = "bold", margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(color = "#4B5563", size = 9.2, margin = ggplot2::margin(b = 8)),
      legend.title = ggplot2::element_text(color = "#111827", size = 9.2, face = "bold"),
      legend.text = ggplot2::element_text(color = "#374151", size = 8.5),
      plot.margin = ggplot2::margin(t = 10, r = 12, b = 10, l = 10)
    )

  if (kind == "GO" && length(unique(d$ONTOLOGY)) > 1L) {
    p <- p +
      ggplot2::facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
      ggplot2::theme(
        strip.background = ggplot2::element_rect(fill = "#EDF2F7", color = "#CBD5E1", linewidth = 0.6),
        strip.text.y = ggplot2::element_text(color = "#1E293B", face = "bold", size = 9.5, angle = 0),
        panel.spacing = grid::unit(0.45, "lines")
      )
  }

  list(plot = p, data = d, x_lab = x_lab)
}

export_separate_lollipops <- function(dat,
                                      out_base,
                                      fmts = c("pdf", "png"),
                                      dpi = 600,
                                      go_top = 8L,
                                      kegg_top = 15L,
                                      x_metric = "generatio",
                                      wrap_chars = 52L,
                                      width = 9.5,
                                      dedup = TRUE,
                                      direction = "all",
                                      category = NULL,
                                      note_fn = message) {
  exported <- list()
  dir_ascii <- (!is.null(direction) && nzchar(direction) && grepl("^[ -~]+$", direction))
  cat_ascii <- (!is.null(category) && nzchar(category) && grepl("^[ -~]+$", category))
  sub_parts <- c(
    if (dir_ascii) paste0("Direction: ", direction) else NULL,
    if (cat_ascii) paste0("Category: ", category) else NULL
  )
  sub_txt <- if (length(sub_parts)) paste(sub_parts, collapse = " | ") else NULL

  ## 1) Separate GO lollipop (BP / CC / MF)
  go_pool <- dat[dat$ONTOLOGY %in% c("BP", "CC", "MF"), , drop = FALSE]
  go_sel <- .select_lollipop_terms(go_pool, top_n = go_top, per_group = TRUE, dedup = dedup)
  if (nrow(go_sel) > 0L) {
    go_res <- build_enrich_lollipop(go_sel, kind = "GO", x_metric = x_metric,
                                    wrap_chars = wrap_chars, subtitle = sub_txt)
    go_base <- paste0(out_base, "_GO_lollipop")
    go_h <- max(5.2, 0.36 * nrow(go_sel) + 1.8 + 0.35 * length(unique(go_sel$ONTOLOGY)))
    cols_keep <- intersect(c("ONTOLOGY", "ID", "Description", "GeneRatio", "pvalue",
                             "p.adjust", "qvalue", "Count", "geneName"), names(go_sel))
    write_csv_out(go_sel[, cols_keep, drop = FALSE], paste0(go_base, "_terms.csv"), row_names = FALSE)
    for (ext in fmts) {
      f <- paste0(go_base, ".", ext)
      if (ext == "pdf") {
        grDevices::pdf(f, width = width, height = go_h)
        tryCatch(print(go_res$plot), finally = grDevices::dev.off())
      } else {
        ggplot2::ggsave(f, go_res$plot, width = width, height = go_h, dpi = dpi)
      }
      note_fn(paste0("已出 GO 棒棒糖图：", f))
    }
    exported$GO <- go_base
  } else {
    note_fn("提示：当前筛选结果无 GO（BP/CC/MF）条目，跳过单独 GO 棒棒糖图。")
  }

  ## 2) Separate KEGG lollipop
  kegg_pool <- dat[dat$ONTOLOGY == "KEGG", , drop = FALSE]
  kegg_sel <- .select_lollipop_terms(kegg_pool, top_n = kegg_top, per_group = FALSE, dedup = dedup)
  if (nrow(kegg_sel) > 0L) {
    kegg_res <- build_enrich_lollipop(kegg_sel, kind = "KEGG", x_metric = x_metric,
                                      wrap_chars = wrap_chars, subtitle = sub_txt)
    kegg_base <- paste0(out_base, "_KEGG_lollipop")
    kegg_h <- max(4.8, 0.38 * nrow(kegg_sel) + 1.9)
    cols_keep <- intersect(c("ONTOLOGY", "ID", "Description", "GeneRatio", "pvalue",
                             "p.adjust", "qvalue", "Count", "geneName"), names(kegg_sel))
    write_csv_out(kegg_sel[, cols_keep, drop = FALSE], paste0(kegg_base, "_terms.csv"), row_names = FALSE)
    for (ext in fmts) {
      f <- paste0(kegg_base, ".", ext)
      if (ext == "pdf") {
        grDevices::pdf(f, width = width, height = kegg_h)
        tryCatch(print(kegg_res$plot), finally = grDevices::dev.off())
      } else {
        ggplot2::ggsave(f, kegg_res$plot, width = width, height = kegg_h, dpi = dpi)
      }
      note_fn(paste0("已出 KEGG 棒棒糖图：", f))
    }
    exported$KEGG <- kegg_base
  } else {
    note_fn("提示：当前筛选结果无 KEGG 条目，跳过单独 KEGG 棒棒糖图。")
  }

  invisible(exported)
}
