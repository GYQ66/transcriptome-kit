[简体中文](INSTALL.md) | [English](INSTALL.en.md)

# Installation and dependencies

## Codex installation

Clone or download the repository, then run from its root:

```bash
python install.py --lang=en
python install.py --lang=en --project /path/to/project
python install.py --lang=en --dest /path/to/custom/skills/transcriptome-kit
```

Choose one command. The default is `~/.agents/skills/transcriptome-kit`; project mode uses `<project>/.agents/skills/transcriptome-kit`. If your client uses `$CODEX_HOME/skills` or `~/.codex/skills`, pass the complete destination through `--dest`.

The installer preserves nested skills, shared wrappers, language resources and bundled GMT data. It excludes hidden paths, caches and analysis outputs, rejects a destination inside the source, and refuses existing destinations. Install into a new directory when reviewing an update; retain any local edits before replacing an old installation.

Start a new Codex conversation and invoke `$transcriptome-kit`. If discovery does not work in the target client, open the installed folder and ask the agent to read `SKILL.md`. Client discovery depends on its supported skill locations. See [ChatGPT setup](docs/CHATGPT.en.md) for the reference-file workflow.

## Check the environment

```bash
python check_env.py --lang=en --no-download
python check_env.py --lang=en --check-packages --no-download
```

The checker detects R, bundled GMT data and optional package requirements. `RSCRIPT` can specify an executable. Otherwise it searches PATH and common Windows locations.

When R is absent, normal interactive mode offers download links and asks before downloading. `--no-download` avoids the download prompt; `--print-download-url` resolves the latest installer link without downloading. `--mirror tuna` selects the Tsinghua mirror. Use `--yes` only after the user agrees to both downloading and installation. `--simulate-missing` is a test option.

## R and Python

Use R 4.2+ (the existing regression environment uses R 4.5.2), Python 3.8+, and Bash for `run_*.sh`. Python tools have no third-party dependencies. Windows requires Git Bash; an explicit R path can be supplied as:

```bash
RSCRIPT="C:/Program Files/R/R-4.4.1/bin/x64/Rscript.exe" bash skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R --lang=en --help=TRUE
```

Wrappers handle R discovery, temporary-directory paths, COMSPEC, locale settings and MSYS path conversion. Keep shared files and subskills in their installed relative locations.

## R packages by skill

| Skill | Dependencies |
|---|---|
| Microarray normalization/differential expression | GEOquery, limma, Biobase, ggplot2, pheatmap, ggrepel |
| Batch correction | sva, data.table; RSpectra recommended; MASS optional for PCA ellipses |
| Bulk RNA-seq | DESeq2, AnnotationDbi, org.Hs.eg.db and/or org.Mm.eg.db, ggplot2, pheatmap |
| WGCNA | WGCNA, data.table, pheatmap; Bioconductor dependencies include impute, preprocessCore, GO.db |
| Enrichment | clusterProfiler, org.Hs.eg.db, enrichplot, DOSE, fgsea |
| Survival | survival, survminer, maxstat, ggplot2, ggpubr; ragg recommended |
| STRING | igraph, ggraph, ggplot2, tidygraph, graphlayouts; ggrepel, ragg, svglite recommended; STRINGdb only for that engine |
| Venn | VennDiagram, grid; ragg/svglite for optional formats |

Optional figure styles may require ComplexHeatmap, circlize, patchwork, EnhancedVolcano, gground and ggprism. The checker reports missing packages; install only what the selected workflow needs.

```r
install.packages("BiocManager")
BiocManager::install(c("GEOquery", "limma", "DESeq2", "AnnotationDbi",
                      "org.Hs.eg.db", "impute", "preprocessCore", "GO.db"))
install.packages(c("data.table", "ggplot2", "pheatmap", "WGCNA"))
```

Install CRAN packages with `install.packages()` and Bioconductor packages with `BiocManager::install()`. Check package compatibility with your R/Bioconductor version. Install commands are examples and require network access.

## Offline use and bundled resources

Ten GMT files reside in `skills/msigdb-pathway-gene-lookup/data/`. Lookup builds a local SQLite index; read-only data directories use a user cache fallback. Use `--data-dir` or `MSIGDB_DIR` for another GMT collection. Enrichment can use local GMT and OrgDb SQLite resources. GEO file discovery, live KEGG and STRING queries require network access unless the selected workflow supplies local inputs.

See [language settings](docs/LANGUAGE.en.md) for bilingual runtime options. Historical platform notes and full Chinese installation details remain in [INSTALL.md](INSTALL.md).
