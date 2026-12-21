#!/usr/bin/env bash
# Purpose: install the approved wheel and bootstrap isolated native tools.
# Created: 2026-12-21
# Creator: Quasimodo
# Last modified: 2026-12-21
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "usage: $0 <wheel> <scratch-root> <conda>" >&2
  exit 2
fi

wheel=$1
scratch=$2
conda_bin=$3
python_bin=${PYTHON_BIN:-/usr/bin/python3.12}

test -f "$wheel"
test -x "$conda_bin"
install -d -m 750 \
  "$scratch/venv" \
  "$scratch/logs" \
  "$scratch/cache/pip" \
  "$scratch/cache/conda" \
  "$scratch/cache/xdg" \
  "$scratch/tmp" \
  "$scratch/runtime" \
  "$scratch/tools"

export TMPDIR="$scratch/tmp"
export XDG_CACHE_HOME="$scratch/cache/xdg"
export PIP_CACHE_DIR="$scratch/cache/pip"
export CONDA_PKGS_DIRS="$scratch/cache/conda/pkgs"
export CONDARC="$scratch/cache/condarc"
export GLYCORNASCOUT_HOME="$scratch/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$scratch/tools"
export PATH="$(dirname "$conda_bin"):$PATH"
export PYTHONNOUSERSITE=1
unset PYTHONPATH || true
: > "$CONDARC"

cd /tmp
"$python_bin" -m venv "$scratch/venv"
"$scratch/venv/bin/python" -m pip install --no-input --progress-bar off --upgrade pip
"$scratch/venv/bin/python" -m pip install \
  --no-input \
  --progress-bar off \
  --cache-dir "$PIP_CACHE_DIR" \
  --report "$scratch/logs/wheel-install-report.json" \
  "$wheel"
"$scratch/venv/bin/python" -m pip check
"$scratch/venv/bin/glycornascout" bootstrap --solver conda --json \
  > "$scratch/logs/bootstrap-plan.json"
"$scratch/venv/bin/glycornascout" bootstrap --solver conda --execute --json \
  > "$scratch/logs/bootstrap-execute.json"
"$scratch/venv/bin/glycornascout" doctor --json \
  > "$scratch/logs/doctor.json"
