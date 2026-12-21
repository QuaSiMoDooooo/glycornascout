#!/usr/bin/env bash
# Purpose: plan and execute the full-library General Pipeline enrichment scenario.
# Created: 2026-12-21
# Creator: Quasimodo
# Last modified: 2026-12-21
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "usage: $0 <config.yml> <scratch-root>" >&2
  exit 2
fi

config=$1
scratch=$2
export TMPDIR="$scratch/tmp"
export XDG_CACHE_HOME="$scratch/cache/xdg"
export GLYCORNASCOUT_HOME="$scratch/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$scratch/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH || true
cd /tmp

output_dir="$scratch/scenarios/general-enrichment/full"
if [[ ! -d "$output_dir" ]]; then
  "$scratch/venv/bin/glycornascout" identify --config "$config" --dry-run
fi
if [[ ${PLAN_ONLY:-0} != 1 ]]; then
  /usr/bin/time -v \
    -o "$scratch/logs/general-enrichment-time.txt" \
    "$scratch/venv/bin/glycornascout" identify --config "$config"
fi
