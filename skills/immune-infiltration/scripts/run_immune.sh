#!/usr/bin/env bash
# ===========================================================================
# run_immune.sh -- immune-infiltration environment wrapper
#
# Usage:
#   bash run_immune.sh 01_immune_deconv.R --expr=expr.csv --methods=cibersort,xcell,mcpcounter --outdir=./immune_out
#   bash run_immune.sh 02_immune_compare_plot.R --scores=./immune_out/immune_cibersort_scores.csv --group_file=group.csv --outdir=./immune_plots
#   bash run_immune.sh 03_omnideconv_sc.R --expr=bulk.csv --sc_expr=sc.rds --sc_meta=meta.csv --method=bayesprism --outdir=./omni_out
# ===========================================================================
set -uo pipefail

SELF="${BASH_SOURCE[0]:-$0}"
SELF="${SELF//\\//}"
case "$SELF" in */*) SELF_DIR="${SELF%/*}" ;; *) SELF_DIR="." ;; esac
SCRIPT_DIR="$(cd "$SELF_DIR" && pwd -P)"
_TOOLKIT_SCRIPTS_DIR="$SCRIPT_DIR"
source "$SCRIPT_DIR/../../_lib_r_env.sh"

TOOLKIT_PATH_KEYS=" expr group_file scores gmt outdir sc_expr sc_meta model_rds "
TOOLKIT_PATH_LIST_KEYS=""
export TOOLKIT_PATH_KEYS TOOLKIT_PATH_LIST_KEYS

if [ -n "$_toolkit_is_win" ]; then
  export IMMUNE_SKILL_SCRIPTS="$(winpath "$SCRIPT_DIR")"
else
  export IMMUNE_SKILL_SCRIPTS="$SCRIPT_DIR"
fi
export TOOLKIT_ENV_NOTE="TMP=${TMP:-${TMPDIR:-/tmp}}"

toolkit_banner
if [ "$#" -ge 1 ] && [[ "$1" == *.R ]]; then
  toolkit_run "$1" "${@:2}"
else
  toolkit_run "01_immune_deconv.R" "$@"
fi
