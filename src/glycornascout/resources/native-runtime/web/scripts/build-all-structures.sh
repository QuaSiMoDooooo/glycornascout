#!/usr/bin/env bash
# Purpose: Build structure catalogues for every bundled RNA reference
# Created: 2026-10-15
# Creator: Quasimodo
# Last modified: 2026-10-16
set -euo pipefail

SERVER_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON_BIN="/mnt/raid/wutian/.conda/envs/glycorna/bin/python"
R2DT_WORKERS="${GLYCO_R2DT_WORKERS:-8}"
FOLD_WORKERS="${GLYCO_FOLD_WORKERS:-8}"
existing_args=()
if [[ -n "${GLYCO_EXISTING_STRUCTURE_TSV:-}" ]]; then
  [[ -s "$GLYCO_EXISTING_STRUCTURE_TSV" ]] || {
    printf 'Existing structure TSV is missing or empty: %s\n' "$GLYCO_EXISTING_STRUCTURE_TSV" >&2
    exit 2
  }
  existing_args=(--existing-tsv "$(realpath -e "$GLYCO_EXISTING_STRUCTURE_TSV")")
fi
cd "$SERVER_ROOT"

species_order=(fruit-fly yeast zebrafish mouse human rat arabidopsis)
if [[ -n "${GLYCO_BUILD_SPECIES:-}" ]]; then
  case "$GLYCO_BUILD_SPECIES" in
    fruit-fly|yeast|zebrafish|mouse|human|rat|arabidopsis)
      species_order=("$GLYCO_BUILD_SPECIES") ;;
    *)
      printf 'Unsupported build species: %s\n' "$GLYCO_BUILD_SPECIES" >&2
      exit 2 ;;
  esac
fi

for species in "${species_order[@]}"; do
  printf '%s starting %s\n' "$(date --iso-8601=seconds)" "$species"
  nice -n 15 "$PYTHON_BIN" scripts/build_reference_structures.py \
    --species "$species" --route both --reference-source all \
    --batch-size 256 --r2dt-workers "$R2DT_WORKERS" --fold-workers "$FOLD_WORKERS" \
    "${existing_args[@]}"
  printf '%s completed %s\n' "$(date --iso-8601=seconds)" "$species"
done
