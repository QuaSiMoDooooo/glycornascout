#!/usr/bin/env bash
# Purpose: run PBMC DESeq2 (v29 + v33) + comparison + annotation comparison
#          once the 14 from-FASTQ count files exist.
# Created: 2026-10-29
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

mkdir -p "$WORKDIR/results/deseq2/pbmc_raw"
for annot in v29 v33; do
  [[ -s "$WORKDIR/metadata/pbmc_raw_${annot}.tsv" ]] || "$WORKDIR/scripts/15_make_pbmc_manifests.sh"
  for cmp in Membrane FACS Psoralen; do
    "$RSCRIPT" "$WORKDIR/scripts/10_deseq2_pbmc.R" \
      "$WORKDIR/metadata/pbmc_raw_${annot}.tsv" "$cmp" \
      "$WORKDIR/results/deseq2/pbmc_raw/${cmp}_${annot}" 0.15 "~condition"
  done
done

"$RSCRIPT" "$WORKDIR/scripts/16_compare_pbmc.R" "$WORKDIR" v29
"$RSCRIPT" "$WORKDIR/scripts/16_compare_pbmc.R" "$WORKDIR" v33
"$RSCRIPT" "$WORKDIR/scripts/18_pbmc_v29_v33.R" "$WORKDIR"
"$RSCRIPT" "$WORKDIR/scripts/17_pbmc_count_correlation.R" "$WORKDIR"
log_msg "PBMC downstream done"
