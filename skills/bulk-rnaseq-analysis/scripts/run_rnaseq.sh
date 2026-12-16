#!/usr/bin/env bash
# Shared runtime setup for bulk RNA-seq analysis.
set -uo pipefail

SELF="${BASH_SOURCE[0]:-$0}"
SELF="${SELF//\\//}"
case "$SELF" in */*) SELF_DIR="${SELF%/*}" ;; *) SELF_DIR="." ;; esac
SCRIPT_DIR="$(cd "$SELF_DIR" && pwd -P)"
_TOOLKIT_SCRIPTS_DIR="$SCRIPT_DIR"
source "$SCRIPT_DIR/../../_lib_r_env.sh"

TOOLKIT_PATH_KEYS=" counts sample_file outdir "
TOOLKIT_PATH_LIST_KEYS=""
export TOOLKIT_PATH_KEYS TOOLKIT_PATH_LIST_KEYS
if [ -n "$_toolkit_is_win" ]; then
  export RNASEQ_SKILL_SCRIPTS="$(winpath "$SCRIPT_DIR")"
else
  export RNASEQ_SKILL_SCRIPTS="$SCRIPT_DIR"
fi

toolkit_banner
if [ "${1:-}" = "01_bulk_deseq2.R" ]; then
  shift
fi
toolkit_run "01_bulk_deseq2.R" "$@"
