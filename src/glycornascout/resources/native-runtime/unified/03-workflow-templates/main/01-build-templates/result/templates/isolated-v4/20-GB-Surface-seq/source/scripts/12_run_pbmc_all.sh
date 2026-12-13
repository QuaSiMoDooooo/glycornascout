#!/usr/bin/env bash
# Purpose: run the 14 PBMC Surface-FISHseq libraries (4 at a time)
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

JOBS="${PBMC_JOBS:-4}"
STAR_THREADS="${STAR_THREADS:-16}"
TRIM_THREADS="${TRIM_THREADS:-4}"
FC_THREADS="${FC_THREADS:-4}"

mkdir -p "$WORKDIR/logs"
mapfile -t SAMPLES < <(awk 'NR>1{print $1}' "$WORKDIR/metadata/pbmc_samples.tsv")
if ((${#SAMPLES[@]} == 0)); then echo "no PBMC samples in metadata" >&2; exit 2; fi

printf '%s\n' "${SAMPLES[@]}" | xargs -P "$JOBS" -I{} bash -c '
  S="$1"; W="$2"; ST="$3"; TT="$4"; FT="$5"
  "$W/scripts/11_process_pbmc_sample.sh" "$S" > "$W/logs/pbmc_${S}.log" 2>&1
  echo "finished $S"
' _ {} "$WORKDIR" "$STAR_THREADS" "$TRIM_THREADS" "$FC_THREADS"

log_msg "all PBMC jobs finished"
