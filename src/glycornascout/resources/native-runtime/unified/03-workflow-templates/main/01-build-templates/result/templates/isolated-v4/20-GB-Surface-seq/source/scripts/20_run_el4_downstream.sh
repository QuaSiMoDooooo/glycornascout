#!/usr/bin/env bash
# Purpose: run EL4 DESeq2 + comparison once all five from-FASTQ count files exist.
# Created: 2026-10-29
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

GTF="$EL4_GTF"
for s in A1 A2 A3 B1 B2; do
  [[ -s "$WORKDIR/results/counts/${s}.featureCounts.txt" ]] || { echo "missing counts for $s"; exit 2; }
done

mkdir -p "$WORKDIR/results/deseq2/el4_raw"
for a in 0.1 0.05; do
  "$RSCRIPT" "$WORKDIR/scripts/06_deseq2_el4.R" \
    "$WORKDIR/metadata/el4_raw_counts.tsv" "$GTF" \
    "$WORKDIR/results/deseq2/el4_raw/EL4_raw_alpha${a}" "$a"
done

"$RSCRIPT" "$WORKDIR/scripts/13_compare_el4.R" "$WORKDIR"
log_msg "EL4 downstream done"
