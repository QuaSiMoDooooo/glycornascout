#!/usr/bin/env bash
# Purpose: wait for all 14 PBMC v29/v33 featureCounts tables, then run DESeq2
#          (three comparisons x two annotations), a donor-adjusted Membrane
#          sensitivity analysis, and the comparison scripts.
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

mapfile -t SAMPLES < <(awk 'NR>1{print $1}' "$WORKDIR/metadata/pbmc_samples.tsv")
for s in "${SAMPLES[@]}"; do
  for a in v29 v33; do
    f="$WORKDIR/results/pbmc/counts/${s}.${a}.featureCounts.txt"
    while [[ ! -s "$f" ]]; do
      log_msg "waiting for $f"
      sleep 20
    done
  done
done

"$WORKDIR/scripts/15_make_pbmc_manifests.sh"

mkdir -p "$WORKDIR/results/deseq2/pbmc_raw"
for a in v29 v33; do
  for cmp in Membrane FACS Psoralen; do
    log_msg "DESeq2 $cmp $a"
    "$RSCRIPT" "$WORKDIR/scripts/10_deseq2_pbmc.R" \
      "$WORKDIR/metadata/pbmc_raw_${a}.tsv" "$cmp" \
      "$WORKDIR/results/deseq2/pbmc_raw/${cmp}_${a}" 0.15 "~condition"
  done
done

log_msg "Membrane donor-adjusted sensitivity (v29)"
"$RSCRIPT" "$WORKDIR/scripts/10_deseq2_pbmc.R" \
  "$WORKDIR/metadata/pbmc_raw_v29.tsv" Membrane \
  "$WORKDIR/results/deseq2/pbmc_raw/Membrane_v29_donor" 0.15 "~donor+condition"

log_msg "PBMC comparison v29"
"$RSCRIPT" "$WORKDIR/scripts/16_compare_pbmc.R" "$WORKDIR" v29
log_msg "PBMC comparison v33"
"$RSCRIPT" "$WORKDIR/scripts/16_compare_pbmc.R" "$WORKDIR" v33
log_msg "PBMC count correlation"
"$RSCRIPT" "$WORKDIR/scripts/17_pbmc_count_correlation.R" "$WORKDIR"
log_msg "PBMC v29 vs v33"
"$RSCRIPT" "$WORKDIR/scripts/18_pbmc_v29_v33.R" "$WORKDIR"
log_msg "PBMC DE and comparisons finished"
