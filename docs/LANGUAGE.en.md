[简体中文](LANGUAGE.md) | [English](LANGUAGE.en.md)

# Language settings

Chinese and English coexist. Use the links at the top of each active guide. `SKILL.md` is the discovery entrypoint; the English instructions are in `SKILL.en.md`. Ask the agent to switch language to select the matching documentation and runtime messages.

## Runtime selection

The default is Chinese (`zh`). Set `TRANSCRIPTOME_KIT_LANG=en` to use English in subsequent commands. An explicit CLI option overrides the environment for that invocation. Only `zh` and `en` are accepted.

```bash
export TRANSCRIPTOME_KIT_LANG=en
python check_env.py --no-download
python skills/geo-data-guide/scripts/geo_data.py --lang=zh --help
bash skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R --lang=en --help=TRUE
```

In PowerShell:

```powershell
$env:TRANSCRIPTOME_KIT_LANG = 'en'
python check_env.py --no-download
$env:TRANSCRIPTOME_KIT_LANG = 'zh'
```

Python accepts `--lang=en` and `--lang en`, including after a subcommand. R scripts and Bash wrappers use the equals form, `--lang=en`. With wrappers that take a script name, place it first, as shown above.

## Scope

Language selection affects built-in help, progress/error messages and marked explanatory report text. User data, sample names, clinical field names and values, gene IDs, GEO titles, paths, CSV/JSON schemas and statistical results retain their original form. Switching language does not rewrite existing output files; choose a new output directory to generate another report.

Plot labels remain ASCII English for PDF font compatibility. Native messages from R, Python, third-party packages and the operating system follow their own environment. Source comments, bundled data labels and historical validation records retain their original text.

Both languages run the same algorithms. Runtime localization uses a bundled catalog and has no translation-service or model dependency. Historical validation counts are not reruns of all public cohorts.
