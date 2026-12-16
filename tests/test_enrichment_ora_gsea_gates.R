# Regression tests for ORA WGCNA/subset support and strict whole-transcriptome GSEA hard gates.
source("skills/enrichment-analysis/scripts/lib_enrich_common.R", encoding = "UTF-8")

expect_error <- function(expr, pattern) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  stopifnot(inherits(e, "error"), grepl(pattern, conditionMessage(e), ignore.case = TRUE))
}

tmp <- tempfile("enrich-gates-")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

# 1. WGCNA module gene extraction (single color, multi-color combined, multi-color separate)
wgcna_csv <- file.path(tmp, "wgcna_gene_modules.csv")
write.csv(data.frame(
  gene = c("COL1A1", "COL3A1", "FN1", "CD8A", "GZMB", "PRF1", "TP53", "GAPDH"),
  module = c("blue", "blue", "blue", "turquoise", "turquoise", "turquoise", "brown", "grey"),
  stringsAsFactors = FALSE
), wgcna_csv, row.names = FALSE)

# Missing --modules lists available non-grey colors
expect_error(read_wgcna_module_genes(wgcna_csv, character(0)), "blue.*turquoise")
# Unknown module color fails clearly
expect_error(read_wgcna_module_genes(wgcna_csv, "magenta"), "magenta")

# Single color (also strips optional ME prefix)
s1 <- read_wgcna_module_genes(wgcna_csv, "MEblue", combine = TRUE)
stopifnot(identical(names(s1), "blue"), setequal(s1$blue, c("COL1A1", "COL3A1", "FN1")))

# Multiple colors combined into one set
s2 <- read_wgcna_module_genes(wgcna_csv, c("blue", "turquoise"), combine = TRUE)
stopifnot(identical(names(s2), "blue_turquoise"), length(s2$blue_turquoise) == 6L)

# Multiple colors kept separate
s3 <- read_wgcna_module_genes(wgcna_csv, c("blue", "turquoise"), combine = FALSE)
stopifnot(identical(names(s3), c("blue", "turquoise")),
          length(s3$blue) == 3L, length(s3$turquoise) == 3L)

# 2. GSEA hard gates: reject subset flags, subset filenames, one-sided UP/DOWN lists, and small lists
expect_error(validate_gsea_input("all.csv", opt = list(gene_list = "up.txt")), "指定基因集")
expect_error(validate_gsea_input("all.csv", opt = list(wgcna_modules = "wgcna_gene_modules.csv")), "指定基因集")
expect_error(validate_gsea_input("all.csv", opt = list(direction = "up")), "指定基因集")
expect_error(validate_gsea_input("GSE62452_T_DEG.csv"), "子集输入文件")
expect_error(validate_gsea_input("wgcna_gene_modules.csv"), "子集输入文件")

# Reject UP-only (all positive) and DOWN-only (all negative) ranked vectors
gl_up <- setNames(seq(1, 3, length.out = 2500), paste0("G", seq_len(2500)))
expect_error(validate_gsea_input("cohort_all.csv", gl = gl_up), "全部同号")
gl_dn <- setNames(seq(-3, -1, length.out = 2500), paste0("G", seq_len(2500)))
expect_error(validate_gsea_input("cohort_all.csv", gl = gl_dn), "全部同号")

# Reject small subset (< 2000 genes)
gl_small <- setNames(c(seq(1, 2, length.out = 150), seq(-2, -1, length.out = 150)), paste0("G", seq_len(300)))
expect_error(validate_gsea_input("cohort_all.csv", gl = gl_small), "低于全基因门槛")

# Accept valid whole-transcriptome ranked list (mixed signs, >= 2000 genes)
gl_full <- setNames(c(seq(3, 0.01, length.out = 1500), seq(-0.01, -3, length.out = 1500)), paste0("G", seq_len(3000)))
stopifnot(isTRUE(validate_gsea_input("cohort_all.csv", gl = gl_full)))

# 3. CLI hard-gate smoke check on 02_enrich_gsea.R
exe <- file.path(R.home("bin"), "Rscript.exe")
if (!file.exists(exe)) exe <- file.path(R.home("bin"), "Rscript")
log_f <- file.path(tmp, "gsea_reject.log")
st <- system2(exe, c("skills/enrichment-analysis/scripts/02_enrich_gsea.R",
                     paste0("--deg=", file.path(tmp, "cohort_DEG.csv"))),
              stdout = log_f, stderr = log_f)
stopifnot(st != 0L, any(grepl("子集输入文件|01_enrich_ora", readLines(log_f, encoding = "UTF-8"))))

cat("PASS: WGCNA module extraction (1/multi colors), GSEA hard gates (flags, DEG/module files, UP/DOWN-only, small subsets)\n")
