[简体中文](README.md) | [English](README.en.md)

# transcriptome-kit

A bilingual Agent Skills suite for GEO data acquisition, microarray and bulk RNA-seq differential expression, and downstream transcriptome analysis.

Obtain expression **and clinical/sample metadata**, verify sample matches, and confirm the analysis groups before running statistics. Chinese and English use the same scripts and data formats.

| Skill | Purpose | Runtime |
|---|---|---|
| [GEO guide](skills/geo-data-guide/SKILL.en.md) | Verified file links, sample matching and grouping templates | Python |
| [Microarray](skills/geo-microarray-analysis/SKILL.en.md) | Probe annotation, normalization, limma and batch correction | R |
| [Bulk RNA-seq](skills/bulk-rnaseq-analysis/SKILL.en.md) | Raw gene counts, DESeq2 and VST | R/Bioconductor |
| [Enrichment](skills/enrichment-analysis/SKILL.en.md) | ORA, GSEA, functional summaries and figures | R |
| [MSigDB lookup](skills/msigdb-pathway-gene-lookup/SKILL.en.md) | Offline pathway-to-gene and gene-to-pathway queries | Python |
| [Survival](skills/survival-km-analysis/SKILL.en.md) | Kaplan–Meier, univariable Cox and cutpoint records | R |
| [STRING](skills/string-ppi-network/SKILL.en.md) | Protein interaction networks and a layout editor | R |
| [Venn](skills/venn-diagram/SKILL.en.md) | Two to five sets and region membership exports | R |
| [WGCNA](skills/wgcna-analysis/SKILL.en.md) | Coexpression modules and group/clinical associations | R |

## Install for Codex

```bash
git clone https://github.com/GYQ66/transcriptome-kit.git
cd transcriptome-kit
python install.py --lang=en
```

The installer copies the complete suite to `~/.agents/skills/transcriptome-kit`, excluding local analysis data and caches. It refuses to overwrite an existing installation. Start a new Codex conversation and invoke `$transcriptome-kit`.

Use `--project <project-directory>` for a project installation, or `--dest <exact-skill-folder>` for a custom client path. Examples include `~/.codex/skills/transcriptome-kit`, `~/.claude/skills/transcriptome-kit` and `~/.workbuddy/skills/transcriptome-kit`. Keep the suite together: subskills share resources.

See [installation](INSTALL.en.md), [ChatGPT setup](docs/CHATGPT.en.md), and [the workflow router](SKILL.en.md). Adding reference files to ChatGPT does not install an R environment; use an execution-capable environment for analysis.

## Select a language

Chinese is the default. Follow the language links at the top of each active guide. Tell the agent to switch to English or Chinese.

```bash
python check_env.py --lang=en --no-download
python skills/geo-data-guide/scripts/geo_data.py links GSE152418 --lang=en
bash skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R --lang=en --help=TRUE
```

Set `TRANSCRIPTOME_KIT_LANG=en` for subsequent commands; `--lang=zh` overrides it for one invocation. Sample names, clinical fields and values, gene IDs, command parameters and machine-readable results retain their original form. See [language settings](docs/LANGUAGE.en.md).

## Requirements and scope

Python 3.8+ uses only the standard library. Seven skills require R 4.2+ and their analysis packages. Bash wrappers handle R discovery and Windows path/temporary-directory issues. Windows users need Git Bash. Ten MSigDB GMT files are bundled (about 29 MB); no translation model or online translation service is required at runtime.

Start with `python check_env.py --lang=en --no-download`; add `--check-packages` to inspect R dependencies. Downloads and installations require the user's agreement.

This suite targets bulk transcriptomes. Raw reads require upstream quantification, raw counts require the DESeq2 route, and normalized expression must not be passed to DESeq2 as counts. Confirm batch/group confounding, participant independence and clinical coding before interpreting results.

Historical validation reports describe their recorded test conditions. They are not evidence that an arbitrary new dataset has been validated.

## License

See [LICENSE](LICENSE). Bundled reference data retain their upstream attribution and terms.
