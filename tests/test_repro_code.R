#!/usr/bin/env Rscript
## ===========================================================================
## test_repro_code.R -- Unit & E2E tests for final-version commented code export
## ===========================================================================

args_all <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", grep("^--file=", args_all, value = TRUE)[1])
repo_root <- normalizePath(file.path(dirname(this_file), ".."), winslash = "/", mustWork = TRUE)

source(file.path(repo_root, "skills", "_lib_repro_code.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop(paste("ASSERTION FAILED:", msg), call. = FALSE)
}

cat("[1/5] Testing tk_r_literal() formatting and escaping ...\n")
assert_true(identical(tk_r_literal(NULL), "NULL"), "NULL literal")
assert_true(identical(tk_r_literal(TRUE), "TRUE"), "TRUE literal")
assert_true(identical(tk_r_literal(FALSE), "FALSE"), "FALSE literal")
assert_true(identical(tk_r_literal(42L), "42L"), "integer literal")
assert_true(identical(tk_r_literal(c("a", "b")), "c(\"a\", \"b\")"), "char vector literal")
assert_true(identical(tk_r_literal(NA_character_), "NA_character_"), "NA_character_ literal")
special_lit <- tk_r_literal("C:\\path\\to\\\"file\"\nline2")
parsed_val <- eval(parse(text = special_lit))
assert_true(identical(parsed_val, "C:\\path\\to\\\"file\"\nline2"), "escaped string round-trip")
q_win <- .tk_shell_quote("D:\\dir\\a$b.csv")
assert_true(startsWith(q_win, "'") && endsWith(q_win, "'"), "shell single-quoting protects backslashes and $")
cmd_no_script <- tk_build_cli_cmd("skills/bulk-rnaseq-analysis/scripts/run_rnaseq.sh", NULL, c("--counts=D:\\x.csv"))
assert_true(grepl("run_rnaseq\\.sh '--counts=D:\\\\x\\.csv'$", cmd_no_script), "cli cmd without script_name")

cat("[2/5] Testing tk_write_repro_code() final-version-only atomic overwrite ...\n")
tmp_dir <- tempfile("repro_code_test_")
dir.create(tmp_dir, recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

code_path <- file.path(tmp_dir, "demo_step_code.R")

## First (simulated debug/earlier) write
tk_write_repro_code(
  out_file    = code_path,
  step_title  = "调试版本尝试",
  skill_name  = "demo-skill",
  script_name = "01_demo.R",
  packages    = c("stats"),
  params      = list(threshold = 0.99, note = "debug_attempt_1"),
  sections    = list(list(title = "调试段", comments = "中间调试代码", code = "x <- 1 # debug_attempt_1")),
  outputs     = c(code_path),
  wrapper     = "skills/demo/scripts/run_demo.sh",
  argv        = c("--threshold=0.99")
)
assert_true(file.exists(code_path), "first code file created")

## Final successful overwrite (must completely replace earlier version)
tk_write_repro_code(
  out_file    = code_path,
  step_title  = "最终差异分析步骤",
  skill_name  = "demo-skill",
  script_name = "01_demo.R",
  packages    = c("stats", "utils", NA_character_, ""),
  params      = list(threshold = 0.05, contrast = "case-control", top_n = 10L),
  sections    = list(
    list(
      title    = "核心分析代码",
      comments = c("使用最终确认的显著性阈值过滤结果。"),
      code     = c("res_cut <- params$threshold", "stopifnot(res_cut == 0.05)")
    )
  ),
  outputs     = c(file.path(tmp_dir, "demo_DEG.csv"), NA_character_, code_path),
  wrapper     = "skills/demo/scripts/run_demo.sh",
  argv        = c("--threshold=0.05", "--contrast=case-control")
)

assert_true(!file.exists(paste0(code_path, ".tmp")), "no leftover .tmp file")
txt <- paste(readLines(code_path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
assert_true(!grepl("debug_attempt_1", txt, fixed = TRUE), "debug history must NOT remain")
assert_true(grepl("最终差异分析步骤", txt, fixed = TRUE), "Chinese step title present")
assert_true(grepl("不包含中间调试过程", txt, fixed = TRUE), "final-only banner present")
assert_true(grepl("params <- list\\(", txt), "params list present")

## Must parse cleanly and execute in a clean env
exprs <- parse(file = code_path, encoding = "UTF-8")
assert_true(length(exprs) >= 2L, "parsed expressions non-empty")
env <- new.env(parent = baseenv())
for (e in exprs) eval(e, envir = env)
assert_true(identical(env$params$threshold, 0.05), "evaluated params$threshold == 0.05")
assert_true(identical(env$params$contrast, "case-control"), "evaluated params$contrast")

cat("[3/5] E2E check: 03_enrich_plot.R --lollipop_only=TRUE emits parseable *_03_plot_code.R ...\n")
rscript_bin <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  e_dir <- file.path(tmp_dir, "enrich_e2e")
  dir.create(e_dir, recursive = TRUE)
  ## Also test p.adjust == 0, duplicate Description across BP & CC, and missing qvalue column in KEGG
  go_df <- data.frame(
    ONTOLOGY    = c("BP", "BP", "CC", "MF"),
    ID          = c("GO:0001", "GO:0002", "GO:0003", "GO:0004"),
    Description = c("immune response", "cell chemotaxis", "immune response", "cytokine activity"),
    GeneRatio   = c("12/100", "9/100", "15/100", "8/100"),
    BgRatio     = c("120/10000", "90/10000", "200/10000", "80/10000"),
    pvalue      = c(0, 5e-5, 2e-5, 8e-5),
    p.adjust    = c(0, 2e-3, 1e-3, 3e-3),
    qvalue      = c(0, 2e-3, 1e-3, 3e-3),
    Count       = c(12L, 9L, 15L, 8L),
    geneID      = c("G1/G2", "G2/G3", "G4/G5", "G6/G7"),
    sig         = c(TRUE, TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  kegg_df <- data.frame(
    ID          = c("hsa04060", "hsa04657"),
    Description = c("Cytokine-cytokine receptor interaction", "IL-17 signaling pathway"),
    GeneRatio   = c("10/80", "7/80"),
    BgRatio     = c("290/8000", "94/8000"),
    pvalue      = c(1e-5, 4e-4),
    p.adjust    = c(5e-4, 6e-3),
    Count       = c(10L, 7L),
    geneID      = c("G1/G2", "G3/G4"),
    sig         = c(TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  go_csv   <- file.path(e_dir, "DEMO_GO_all.csv")
  kegg_csv <- file.path(e_dir, "DEMO_KEGG_all.csv")
  write.csv(go_df, go_csv, row.names = FALSE)
  write.csv(kegg_df, kegg_csv, row.names = FALSE)

  ## Test 04_enrich_summary.R with --p_type=sig AND TSV reload of _func_rules_used.tsv + runtime exec of generated code
  rc_sum <- system2(rscript_bin, c(
    file.path(repo_root, "skills", "enrichment-analysis", "scripts", "04_enrich_summary.R"),
    paste0("--in_dir=", e_dir),
    "--prefix=DEMO",
    "--direction=all",
    "--db=GO,KEGG",
    "--p_type=sig"
  ), stdout = TRUE, stderr = TRUE)
  st_sum <- attr(rc_sum, "status")
  if (!is.null(st_sum) && st_sum != 0L) stop("04_enrich_summary.R --p_type=sig failed:\n", paste(rc_sum, collapse = "\n"), call. = FALSE)
  rules_tsv <- file.path(e_dir, "DEMO_func_rules_used.tsv")
  assert_true(file.exists(rules_tsv), "_func_rules_used.tsv created")
  rules_re <- utils::read.delim(rules_tsv, stringsAsFactors = FALSE)
  assert_true(ncol(rules_re) >= 3L && nrow(rules_re) >= 5L, "_func_rules_used.tsv is valid TSV")
  sum_code <- file.path(e_dir, "DEMO_04_summary_code.R")
  assert_true(file.exists(sum_code), "04_enrich_summary.R must emit *_04_summary_code.R")
  env_sum <- new.env(parent = globalenv())
  invisible(capture.output(sys.source(sum_code, envir = env_sum)))

  out_base <- file.path(e_dir, "DEMO_enrich_all")
  rc <- system2(rscript_bin, c(
    file.path(repo_root, "skills", "enrichment-analysis", "scripts", "03_enrich_plot.R"),
    paste0("--in_dir=", e_dir),
    "--prefix=DEMO",
    "--direction=all",
    paste0("--out=", out_base),
    "--lollipop_only=TRUE",
    "--format=png"
  ), stdout = TRUE, stderr = TRUE)
  status <- attr(rc, "status")
  if (!is.null(status) && status != 0L) {
    stop("03_enrich_plot.R failed:\n", paste(rc, collapse = "\n"), call. = FALSE)
  }
  plot_code <- paste0(out_base, "_03_plot_code.R")
  assert_true(file.exists(plot_code), "03_enrich_plot.R must emit *_03_plot_code.R")
  env_plot <- new.env(parent = globalenv())
  sys.source(plot_code, envir = env_plot)
  assert_true(nrow(env_plot$lolli_tables$GO) > 0L && nrow(env_plot$lolli_tables$KEGG) > 0L,
              "executed 03_plot_code.R loaded lollipop tables cleanly")
} else {
  cat("  (skipped: ggplot2 not available in current R_LIBS)\n")
}

cat("[4/5] E2E check: 02_immune_compare_plot.R emits runnable *_02_immune_plot_code.R ...\n")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  i_dir <- file.path(tmp_dir, "immune_e2e")
  dir.create(i_dir, recursive = TRUE)
  mat <- data.frame(
    sample = paste0("S", 1:8),
    CD8_T_cells = c(0.12, 0.15, 0.10, 0.14, 0.45, 0.52, 0.48, 0.50),
    Macrophages_M1 = c(0.20, 0.18, 0.22, 0.19, 0.35, 0.38, 0.33, 0.36),
    stringsAsFactors = FALSE
  )
  grp <- data.frame(
    sample = paste0("S", 1:8),
    group = c(rep("Control", 4), rep("Case", 4)),
    stringsAsFactors = FALSE
  )
  mat_csv <- file.path(i_dir, "imm_scores.csv")
  grp_csv <- file.path(i_dir, "imm_groups.csv")
  write.csv(mat, mat_csv, row.names = FALSE)
  write.csv(grp, grp_csv, row.names = FALSE)

  rc2 <- system2(rscript_bin, c(
    file.path(repo_root, "skills", "immune-infiltration", "scripts", "02_immune_compare_plot.R"),
    paste0("--scores=", mat_csv),
    paste0("--group_file=", grp_csv),
    "--group_order=Control,Case",
    paste0("--outdir=", i_dir),
    "--prefix=IMM"
  ), stdout = TRUE, stderr = TRUE)
  status2 <- attr(rc2, "status")
  if (!is.null(status2) && status2 != 0L) {
    stop("02_immune_compare_plot.R failed:\n", paste(rc2, collapse = "\n"), call. = FALSE)
  }
  imm_code <- file.path(i_dir, "IMM_02_immune_plot_code.R")
  assert_true(file.exists(imm_code), "02_immune_compare_plot.R must emit *_02_immune_plot_code.R")
  env_imm <- new.env(parent = globalenv())
  invisible(capture.output(sys.source(imm_code, envir = env_imm)))
  assert_true(nrow(env_imm$group_stats) == 2L, "executed 02_immune_plot_code.R ran cleanly")
} else {
  cat("  (skipped: ggplot2 not available in current R_LIBS)\n")
}

cat("[5/5] Syntax-parsing all .R files across skills/ and tests/ ...\n")
all_r <- c(
  list.files(file.path(repo_root, "skills"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE),
  list.files(file.path(repo_root, "tests"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
)
assert_true(length(all_r) >= 35L, paste("expected >=35 R files, got", length(all_r)))
for (rf in all_r) {
  parse(file = rf, encoding = "UTF-8")
}
cat(sprintf("  Parsed %d R files cleanly.\n", length(all_r)))

cat("ALL test_repro_code.R CHECKS PASSED!\n")
