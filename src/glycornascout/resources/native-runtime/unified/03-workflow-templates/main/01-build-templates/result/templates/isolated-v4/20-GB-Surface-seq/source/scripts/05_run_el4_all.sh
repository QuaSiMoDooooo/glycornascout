#!/usr/bin/env bash
# Purpose: run the five EL4 Surface-seq libraries in parallel
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

THREADS_TOTAL="${THREADS_TOTAL:-160}"
STAR_THREADS="${STAR_THREADS:-24}"
TRIM_THREADS="${TRIM_THREADS:-8}"
FC_THREADS="${FC_THREADS:-8}"

mkdir -p "$WORKDIR/logs"
pids=()
for s in A1 A2 A3 B1 B2; do
  (
    TRIM_THREADS="$TRIM_THREADS" STAR_THREADS="$STAR_THREADS" FC_THREADS="$FC_THREADS" \
      "$WORKDIR/scripts/04_process_el4_sample.sh" "$s"
  ) > "$WORKDIR/logs/el4_${s}.log" 2>&1 &
  pids+=($!)
  log_msg "launched $s pid=${pids[-1]}"
done
status=0
for pid in "${pids[@]}"; do
  if ! wait "$pid"; then status=1; fi
done
log_msg "all EL4 jobs finished (status=$status)"
exit "$status"
