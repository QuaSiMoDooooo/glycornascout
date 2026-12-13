#!/usr/bin/env bash
# Purpose: wait until all five EL4 featureCounts files are non-empty, then run
#          the EL4 DESeq2 + comparison downstream in one shot.
# Created: 2026-10-29
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

for i in $(seq 1 240); do
  ok=1
  for s in A1 A2 A3 B1 B2; do
    [[ -s "$WORKDIR/results/counts/${s}.featureCounts.txt" ]] || ok=0
  done
  if [[ "$ok" -eq 1 ]]; then
    log_msg "all five EL4 counts present; running downstream"
    "$WORKDIR/scripts/20_run_el4_downstream.sh" > "$WORKDIR/logs/20_run_el4_downstream.log" 2>&1
    log_msg "EL4 downstream complete"
    exit 0
  fi
  sleep 30
done
echo "timed out waiting for EL4 counts" >&2
exit 1
