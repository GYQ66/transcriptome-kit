[简体中文](CHATGPT.md) | [English](CHATGPT.en.md)

# ChatGPT and Codex setup

This repository contains R/Python scripts and local GMT data. First establish whether the current environment can access the files and execute Python, Bash and the required R packages. Capabilities vary by account, client and execution environment.

## Codex: install the executable suite

Clone or download the repository and run at its root:

```bash
python install.py --lang=en
```

The default destination is `~/.agents/skills/transcriptome-kit/`. Use `--project <project-directory>` or `--dest <exact-skill-folder>` where appropriate. See [installation](../INSTALL.en.md#codex-installation).

Start a new Codex conversation:

```text
Use $transcriptome-kit in English. Check the environment, find expression
and clinical metadata for GSE62452, show verified download links and grouping
candidates, and wait for my grouping confirmation before analysis.
```

If the skill is not discovered, open the installed directory and ask Codex to read the root `SKILL.md`. Pasting a GitHub URL does not download files or install dependencies.

## ChatGPT: project instructions and reference files

In a ChatGPT interface that supports project instructions and files:

1. Download the repository and create an analysis project or conversation.
2. Add the root `SKILL.en.md`, `README.en.md`, `INSTALL.en.md` and the selected subskill/reference documents.
3. Provide a public GEO accession or data you are permitted to upload. Review sample matching and grouping before analysis.

Suggested project instruction:

```text
Follow the attached transcriptome-kit SKILL.en.md. Check whether this environment
can execute the required code. Obtain expression and clinical/sample metadata
together, verify sample IDs, show grouping candidates, and wait for my confirmation.
If R, Bash or packages are unavailable, provide local Codex/terminal commands.
Distinguish proposed steps, executed steps and actual outputs. Reference-file
upload does not mean the software is installed. Use only data I permit you to use.
```

This is a reference-file workflow. Uploading Markdown or a source ZIP does not install R, Bioconductor or Bash and does not ensure execution in ordinary chat. In an execution-capable ChatGPT environment, open the downloaded repository and follow the local installation steps. Check the current client and official documentation for skill-management or ZIP-import availability.

The repository does not provide a hosted analysis service, a ChatGPT App/MCP service or a GPT Store deployment. Use an environment with the required R packages for microarray, DESeq2 and WGCNA analyses.

## Verify

From the installed directory:

```bash
python check_env.py --lang=en --no-download
python skills/geo-data-guide/scripts/geo_data.py --lang=en --help
```

If R is absent, use Python features or install dependencies as described in [INSTALL.en.md](../INSTALL.en.md). Windows wrappers also require Git Bash.

## Reference and verification limits

- [Official Codex Skills documentation](https://developers.openai.com/codex/skills/)
- [Official ChatGPT Work introduction](https://learn.chatgpt.com/docs/get-started-with-work)

Maintained on 2026-10-21. These official pages could not be accessed in the maintenance environment, so account entitlements, current menus and native ZIP import were not verified. File layout and offline entrypoints can be tested locally; automatic discovery must be checked in the target client.
