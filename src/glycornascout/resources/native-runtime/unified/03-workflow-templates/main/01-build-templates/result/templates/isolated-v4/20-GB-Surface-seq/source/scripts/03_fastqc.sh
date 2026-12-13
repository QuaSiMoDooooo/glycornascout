#!/usr/bin/env bash
# Purpose: FastQC on EL4 raw and/or trimmed FASTQ
# Usage: 03_fastqc.sh raw|trimmed
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

MODE="${1:-raw}"
THREADS="${FASTQC_THREADS:-8}"
case "$MODE" in
  raw)
    INDIR="$GSE"; SUFFIX=".fastq.gz"; OUTDIR="$WORKDIR/results/qc/fastqc_raw"
    FILES=("$GSE/SRR11749400.fastq.gz" "$GSE/SRR11749401.fastq.gz" "$GSE/SRR11749402.fastq.gz" \
           "$GSE/SRR11749403.fastq.gz" "$GSE/SRR11749404.fastq.gz")
    ;;
  trimmed)
    INDIR="$WORKDIR/results/trimmed"; SUFFIX=".trimmed.fastq.gz"; OUTDIR="$WORKDIR/results/qc/fastqc_trimmed"
    FILES=("$INDIR"/SRR117494*.trimmed.fastq.gz)
    ;;
  *) echo "usage: $0 raw|trimmed" >&2; exit 2 ;;
esac
mkdir -p "$OUTDIR"
"$FASTQC" --threads "$THREADS" --outdir "$OUTDIR" "${FILES[@]}"
