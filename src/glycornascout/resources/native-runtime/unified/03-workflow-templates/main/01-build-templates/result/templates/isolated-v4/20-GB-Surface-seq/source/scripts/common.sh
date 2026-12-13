#!/usr/bin/env bash
# Purpose: shared paths and tool resolution for the GSE150237 reproduction
# Created: 2026-10-28
set -Eeuo pipefail

WORKDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW="/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/20 GB Surface-seq"
GSE="$RAW/GSE150237"

GLYCORNA_ENV="${GLYCORNA_ENV:-/mnt/raid/wutian/.conda/envs/glycorna}"
GLYCORNA_BIN="$GLYCORNA_ENV/bin"
export PATH="$GLYCORNA_BIN:$PATH"

TRIMMOMATIC="$GLYCORNA_BIN/trimmomatic"
STAR="$GLYCORNA_BIN/STAR"
FEATURECOUNTS="$GLYCORNA_BIN/featureCounts"
FASTQC="$GLYCORNA_BIN/fastqc"
SAMTOOLS="$GLYCORNA_BIN/samtools"
RSCRIPT="$GLYCORNA_BIN/Rscript"
PYTHON="$GLYCORNA_BIN/python"

EL4_ADAPTER="$GSE/reference/surface_seq_3prime_adapter.fa"
TRIM_ADAPTER_DIR="$GLYCORNA_ENV/share/trimmomatic/adapters"

EL4_REF="$WORKDIR/reference/el4"
EL4_INDEX="$EL4_REF/star_index"
EL4_FASTA="$GSE/reference/mm10.fa"
EL4_GTF="$GSE/reference/gencode.vM24.annotation.gtf"

HUMAN_REF="$WORKDIR/reference/human"

mkdir -p "$WORKDIR/logs"

log_msg() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

check_tools() {
  local missing=0 t
  for t in "$TRIMMOMATIC" "$STAR" "$FEATURECOUNTS" "$FASTQC" "$SAMTOOLS" "$RSCRIPT"; do
    if [[ ! -x "$t" ]]; then echo "missing executable: $t" >&2; missing=1; fi
  done
  return "$missing"
}
