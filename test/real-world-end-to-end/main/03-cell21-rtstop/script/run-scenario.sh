#!/usr/bin/env bash
# Purpose: build the isolated human RT-stop reference and run the approved eight-run scenario.
# Created: 2026-12-21
# Creator: Quasimodo
# Last modified: 2026-12-21
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "usage: $0 <reference-spec.yml> <analysis.yml> <scratch-root>" >&2
  exit 2
fi

spec=$1
config=$2
scratch=$3
export TMPDIR="$scratch/tmp"
export XDG_CACHE_HOME="$scratch/cache/xdg"
export GLYCORNASCOUT_HOME="$scratch/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$scratch/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH || true
cd /tmp

reference_dir="$scratch/scenarios/cell21-rtstop/reference-build-paperlike-7130b38"
if [[ ${SKIP_REFERENCE_BUILD:-0} != 1 ]]; then
  "$scratch/venv/bin/glycornascout" reference \
    --workflow "GlycoRNA RT-stop mapping" \
    --species human \
    --out "$reference_dir" \
    --spec "$spec" \
    --build \
    --offline
fi

if [[ ! -f "$reference_dir/public-reference.zip" ]]; then
  echo "reference build did not produce $reference_dir/public-reference.zip" >&2
  exit 3
fi

output_dir="$scratch/scenarios/cell21-rtstop/full"
if [[ ! -d "$output_dir" ]]; then
  "$scratch/venv/bin/glycornascout" identify --config "$config" --dry-run
fi
if [[ ${PLAN_ONLY:-0} != 1 ]]; then
  /usr/bin/time -v \
    -o "$scratch/logs/cell21-rtstop-time.txt" \
    "$scratch/venv/bin/glycornascout" identify --config "$config"
fi
