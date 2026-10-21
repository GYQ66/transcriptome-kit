[简体中文](AGENT.md) | [English](AGENT.en.md)

# Agent usage

Install the complete suite with `python install.py --lang=en`. Use `--dest` for clients with a custom skills directory; do not split subskills away from shared wrappers, language resources and GMT files. Read [SKILL.en.md](SKILL.en.md) to route the analysis.

Select documentation and response language from the user's explicit preference or conversation language. Use `--lang=zh|en` for built-in runtime messages, preserving original sample IDs, clinical data, gene IDs and machine-readable schemas.

Before R analysis run `python check_env.py --lang=en --no-download`, then `--check-packages` if needed. Downloads and installations require the user's agreement. `--yes` accepts both download and installation prompts; use it only when both actions have been authorized. `--simulate-missing` is for testing, not normal setup.

Obtain expression and clinical/sample metadata together. Show unmatched or ambiguous IDs, missing clinical fields and repeated participants. Wait for confirmed group fields, included levels, contrast direction and pairing before differential expression. Do not infer groups or patient matches from row order.

Use raw integer gene counts for DESeq2, normalized log expression or VST for WGCNA, and the microarray route for probes. Check batch/group confounding before correction. Share the enrichment functional summary and wait for the user's figure choice. Venn labels must be supplied and confirmed by the user.

Run the same analysis engines in either language. Report commands actually executed, outputs actually produced and unresolved failures accurately. A crash or nonzero exit needs investigation even if some output files exist. Preserve originals and local edits when reviewing updates. See [installation](INSTALL.en.md) and [ChatGPT setup](docs/CHATGPT.en.md).
