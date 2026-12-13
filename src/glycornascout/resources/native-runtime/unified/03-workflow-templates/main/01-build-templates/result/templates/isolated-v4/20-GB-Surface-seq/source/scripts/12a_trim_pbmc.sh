#!/usr/bin/env bash
# Purpose: trim the 14 PBMC libraries ahead of STAR index completion
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

OUTDIR="$WORKDIR/results/pbmc/trimmed"
mkdir -p "$OUTDIR" "$WORKDIR/logs"
ADAPTER="$TRIM_ADAPTER_DIR/TruSeq3-PE-2.fa"

trim_one() {
  local sample="$1" run="$2"
  local r1="$GSE/${run}_1.fastq.gz" r2="$GSE/${run}_2.fastq.gz"
  local log="$OUTDIR/${sample}.trimmomatic.log"
  if [[ -s "$OUTDIR/${sample}_1P.fastq.gz" && -s "$OUTDIR/${sample}_2P.fastq.gz" ]]; then
    echo "skip $sample (trimmed exists)"; return 0
  fi
  "$TRIMMOMATIC" PE -threads 4 -phred33 "$r1" "$r2" \
    "$OUTDIR/${sample}_1P.fastq.gz" "$OUTDIR/${sample}_1U.fastq.gz" \
    "$OUTDIR/${sample}_2P.fastq.gz" "$OUTDIR/${sample}_2U.fastq.gz" \
    "ILLUMINACLIP:${ADAPTER}:2:30:10" SLIDINGWINDOW:4:15 MINLEN:50 \
    > /dev/null 2> "$log"
  echo "done $sample"
}
export -f trim_one
export GSE OUTDIR TRIMMOMATIC ADAPTER

awk -F'\t' 'NR>1{print $1"\t"$2}' "$WORKDIR/metadata/pbmc_samples.tsv" | \
  xargs -P 4 -n 2 bash -c 'trim_one "$0" "$1"'
log_msg "PBMC trimming finished"
