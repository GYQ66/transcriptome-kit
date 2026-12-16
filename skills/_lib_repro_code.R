## ===========================================================================
## _lib_repro_code.R -- Shared final-step reproducible R code exporter
##
## Purpose:
##   At the end of every successfully completed analysis step, emit a clean,
##   well-commented, parseable standalone R script recording ONLY the final
##   successful parameters, core analysis code, and outputs (never intermediate
##   debugging or failed attempts).
## ===========================================================================

.tk_r_quote <- function(s) {
  s <- as.character(s)
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "", s, fixed = TRUE)
  paste0("\"", s, "\"")
}

tk_r_literal <- function(x) {
  if (is.null(x)) return("NULL")
  if (length(x) == 0L) {
    if (is.character(x)) return("character(0)")
    if (is.numeric(x)) return("numeric(0)")
    if (is.logical(x)) return("logical(0)")
    return("NULL")
  }
  fmt_one <- function(v) {
    if (is.na(v)) {
      if (is.character(v)) return("NA_character_")
      if (is.integer(v)) return("NA_integer_")
      if (is.numeric(v)) return("NA_real_")
      return("NA")
    }
    if (is.logical(v)) return(if (isTRUE(v)) "TRUE" else "FALSE")
    if (is.integer(v)) return(paste0(as.character(v), "L"))
    if (is.numeric(v)) return(format(v, digits = 10, scientific = FALSE, trim = TRUE))
    .tk_r_quote(v)
  }
  vals <- vapply(x, fmt_one, character(1), USE.NAMES = FALSE)
  if (length(vals) == 1L) vals else paste0("c(", paste(vals, collapse = ", "), ")")
}

.tk_shell_quote <- function(s) {
  s <- as.character(s)
  if (is.na(s)) return("''")
  if (grepl("[[:space:]\"'&;|<>()$`\\\\*?\\[\\]#~=%!]", s, perl = TRUE)) {
    paste0("'", gsub("'", "'\"'\"'", s, fixed = TRUE), "'")
  } else {
    s
  }
}

tk_build_cli_cmd <- function(wrapper, script_name = NULL, argv = commandArgs(trailingOnly = TRUE)) {
  base_parts <- c("bash", wrapper)
  if (!is.null(script_name) && !is.na(script_name) && nzchar(script_name)) {
    base_parts <- c(base_parts, script_name)
  }
  parts <- c(base_parts, vapply(argv, .tk_shell_quote, character(1)))
  paste(parts, collapse = " ")
}

tk_write_repro_code <- function(out_file,
                                step_title,
                                skill_name,
                                script_name,
                                packages = character(),
                                params = list(),
                                sections = list(),
                                outputs = character(),
                                wrapper = NULL,
                                argv = commandArgs(trailingOnly = TRUE)) {
  if (is.null(out_file) || !nzchar(out_file)) return(invisible(NULL))
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

  lines <- c(
    "#!/usr/bin/env Rscript",
    "## ===========================================================================",
    paste0("## 步骤名称：", step_title),
    paste0("## 所属技能：", skill_name, " / ", script_name),
    paste0("## 生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "## 说明：本文件仅记录本步骤最终成功运行的完整代码与参数，不包含中间调试过程。",
    "## ===========================================================================",
    ""
  )

  ## 1. Packages
  lines <- c(lines, "## --- 1. 加载分析所需 R 包 ---")
  pkgs <- as.character(packages)
  pkgs <- unique(pkgs[!is.na(pkgs) & nzchar(pkgs)])
  if (length(pkgs)) {
    lines <- c(lines, paste0("suppressPackageStartupMessages(library(", pkgs, "))"))
  } else {
    lines <- c(lines, "# 本步骤仅使用 R 基础包")
  }
  lines <- c(lines, "")

  ## 2. Final resolved parameters
  lines <- c(lines, "## --- 2. 最终确认的参数配置 ---")
  if (length(params)) {
    pnames <- names(params)
    if (is.null(pnames)) pnames <- paste0("param_", seq_along(params))
    p_entries <- vapply(seq_along(params), function(i) {
      nm <- pnames[i]
      if (is.na(nm) || !nzchar(nm)) nm <- paste0("param_", i)
      key <- if (grepl("^[A-Za-z.][A-Za-z0-9_.]*$", nm)) nm else paste0("`", gsub("`", "", nm, fixed = TRUE), "`")
      paste0("  ", key, " = ", tk_r_literal(params[[i]]))
    }, character(1))
    lines <- c(lines, "params <- list(", paste0(p_entries, c(rep(",", length(p_entries) - 1L), "")), ")")
  } else {
    lines <- c(lines, "params <- list()")
  }
  lines <- c(lines, "")

  ## 3. Annotated core analysis code
  lines <- c(lines, "## --- 3. 本步骤核心执行代码（含逐段注释） ---")
  for (sec in sections) {
    if (!is.null(sec$title) && nzchar(sec$title)) {
      lines <- c(lines, paste0("## [", sec$title, "]"))
    }
    if (!is.null(sec$comments) && length(sec$comments)) {
      lines <- c(lines, paste0("# ", sec$comments))
    }
    if (!is.null(sec$code) && length(sec$code)) {
      lines <- c(lines, sec$code)
    }
    lines <- c(lines, "")
  }

  ## 4. Exact one-line CLI replay reference
  if (!is.null(wrapper) && nzchar(wrapper)) {
    cmd <- tk_build_cli_cmd(wrapper, script_name, argv)
    lines <- c(
      lines,
      "## --- 4. 套件命令行一键复现参考 ---",
      paste0("# ", cmd),
      ""
    )
  }

  ## 5. Main output manifest
  outs <- as.character(outputs)
  outs <- unique(outs[!is.na(outs) & nzchar(outs)])
  if (length(outs)) {
    lines <- c(
      lines,
      "## --- 5. 本步骤主要产出文件 ---",
      paste0("# - ", outs)
    )
  }

  ## Atomic overwrite so only the final successful version is retained
  tmp_file <- paste0(out_file, ".tmp")
  con <- file(tmp_file, open = "wb", encoding = "UTF-8")
  closed <- FALSE
  on.exit(if (!closed) try(close(con), silent = TRUE), add = TRUE)
  writeLines(enc2utf8(lines), con, useBytes = TRUE)
  close(con)
  closed <- TRUE
  if (!file.rename(tmp_file, out_file)) {
    file.copy(tmp_file, out_file, overwrite = TRUE)
    unlink(tmp_file)
  }
  invisible(out_file)
}
