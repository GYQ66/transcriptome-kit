# Regression checks for offline/sandbox enrichment GMT discovery (base R only).
source("skills/enrichment-analysis/scripts/lib_enrich_common.R", encoding = "UTF-8")

# 1. Self-contained skills/enrichment-analysis/data/ resolves both H and KEGG independently
self_dir <- normalizePath("skills/enrichment-analysis/data", mustWork = TRUE)
t_h <- resolve_gmt("H", gmt_dirs = self_dir)
stopifnot(length(unique(t_h$term)) == 50L, all(t_h$collection == "H"))

t_kegg <- resolve_gmt("KEGG", gmt_dirs = self_dir)
stopifnot(length(unique(t_kegg$term)) == 844L, all(grepl("^KEGG_", t_kegg$term)))

# 2. Combined directories: kegg.msigdb.* must NOT shadow c2.all.* for C2 or REACTOME
msig_dir <- normalizePath("skills/msigdb-pathway-gene-lookup/data", mustWork = TRUE)
t_reactome <- resolve_gmt("REACTOME", gmt_dirs = c(self_dir, msig_dir))
stopifnot(length(unique(t_reactome$term)) > 1000L, all(grepl("^REACTOME_", t_reactome$term)))

t_c2 <- resolve_gmt("C2", gmt_dirs = c(self_dir, msig_dir))
stopifnot(length(unique(t_c2$term)) > 5000L)

# 3. Workspace ./gmt/ auto-discovery works without --gmt_dir and accepts custom filenames
tmp <- tempfile("enrich-gmt-test-")
dir.create(file.path(tmp, "gmt"), recursive = TRUE)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
writeLines(c(
  "HALLMARK_TEST_ONE\tdesc\tTP53\tEGFR\tMYC",
  "HALLMARK_TEST_TWO\tdesc\tCDK2\tRB1\tE2F1"
), file.path(tmp, "gmt", "hallmark_local.gmt"))
writeLines(c(
  "KEGG_TEST_PATHWAY\tdesc\tAKT1\tPIK3CA\tMTOR"
), file.path(tmp, "gmt", "kegg_local.gmt"))

old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)
setwd(tmp)
dirs_found <- default_gmt_dirs()
stopifnot(normalizePath(file.path(tmp, "gmt")) %in% normalizePath(dirs_found))
t_ws <- resolve_gmt(c("H", "KEGG"))
stopifnot("HALLMARK_TEST_ONE" %in% t_ws$term, "KEGG_TEST_PATHWAY" %in% t_ws$term)

# 4. Nonexistent / empty directories are gracefully skipped
empty_dir <- file.path(tmp, "empty")
dir.create(empty_dir)
t_skip <- resolve_gmt("H", gmt_dirs = c(file.path(tmp, "missing_dir"), empty_dir, file.path(tmp, "gmt")))
stopifnot("HALLMARK_TEST_ONE" %in% t_skip$term)

cat("PASS: self-contained Hallmark+KEGG GMT, no C2/REACTOME shadowing, workspace ./gmt auto-discovery, empty/missing dir skip\n")
