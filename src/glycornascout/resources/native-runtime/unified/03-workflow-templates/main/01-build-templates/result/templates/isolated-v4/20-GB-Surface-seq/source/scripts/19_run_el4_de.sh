#!/usr/bin/env bash
# Purpose: wait for the five EL4 featureCounts tables, then run DESeq2 (alpha 0.1/0.05)
#          and the comparison with author counts/paper statistics.
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

OUT="$WORKDIR/results/deseq2/el4_raw"
mkdir -p "$OUT"

for s in A1 A2 A3 B1 B2; do
  f="$WORKDIR/results/counts/${s}.featureCounts.txt"
  while [[ ! -s "$f" ]]; do
    log_msg "waiting for $f"
    sleep 20
  done
done

for a in 0.1 0.05; do
  log_msg "DESeq2 alpha=$a"
  "$RSCRIPT" "$WORKDIR/scripts/06_deseq2_el4.R" \
    "$WORKDIR/metadata/el4_raw_counts.tsv" "$EL4_GTF" \
    "$OUT/EL4_raw_alpha${a}" "$a"
done

log_msg "comparison"
"$RSCRIPT" "$WORKDIR/scripts/13_compare_el4.R" "$WORKDIR"
log_msg "EL4 DE and comparison finished"
