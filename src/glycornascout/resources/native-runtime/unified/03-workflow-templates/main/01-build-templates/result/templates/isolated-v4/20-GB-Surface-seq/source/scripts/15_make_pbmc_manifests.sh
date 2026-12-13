#!/usr/bin/env bash
# Purpose: build PBMC DESeq2 manifests pointing at from-FASTQ featureCounts tables
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

for annot in v29 v33; do
  out="$WORKDIR/metadata/pbmc_raw_${annot}.tsv"
  awk -F'\t' -v OFS='\t' -v W="$WORKDIR" -v a="$annot" '
    NR==1 {print; next}
    {$6 = W "/results/pbmc/counts/" $1 "." a ".featureCounts.txt"; print}
  ' "$WORKDIR/metadata/pbmc_samples.tsv" > "$out"
  echo "wrote $out"
done
