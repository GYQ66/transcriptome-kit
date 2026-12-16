#!/usr/bin/env bash
set -uo pipefail
SELF="${BASH_SOURCE[0]:-$0}"
SELF="${SELF//\\//}"
case "$SELF" in */*) SELF_DIR="${SELF%/*}" ;; *) SELF_DIR="." ;; esac
SCRIPT_DIR="$(cd "$SELF_DIR" && pwd -P)"
_TOOLKIT_SCRIPTS_DIR="$SCRIPT_DIR"
source "$SCRIPT_DIR/../../_lib_r_env.sh"
TOOLKIT_PATH_KEYS=" expr traits outdir "
TOOLKIT_PATH_LIST_KEYS=""
export TOOLKIT_PATH_KEYS TOOLKIT_PATH_LIST_KEYS
if [ -n "$_toolkit_is_win" ]; then export WGCNA_SKILL_SCRIPTS="$(winpath "$SCRIPT_DIR")";
else export WGCNA_SKILL_SCRIPTS="$SCRIPT_DIR"; fi
toolkit_banner
if [ "$#" -ge 1 ] && [[ "$1" == *.R ]]; then
  toolkit_run "$1" "${@:2}"
else
  toolkit_run "01_wgcna.R" "$@"
fi
