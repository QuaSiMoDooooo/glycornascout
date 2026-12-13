#!/usr/bin/env bash
# End-to-end preprocessing, alignment and UMI deduplication for GSE279647.
#
# For every sample:
#   pigz -dc FASTQ | cutadapt (remove 6-nt 5' UMI, trim 3' linker, rename read
#   with UMI) | bowtie2 -k 10 to the custom human sncRNA reference |
#   align-dedup-count.py (best-scoring alignment, dedup by UMI+position).
#
# Usage:
#   bash run-all.sh [--mode end|local] [--min-length N] [--label NAME]
#                   [--jobs N] [--cutadapt-threads N]
#                   [--bowtie-threads N] [--samples "input-1 vegf-1"]
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STAGE="$(dirname "$HERE")"
PROJECT="$(cd "$STAGE/../.." && pwd)"
REPO="$(cd "$PROJECT/../.." && pwd)"           # GlycoRNA_pipeline/
CONFIG="$PROJECT/main/config"
REF="$STAGE/data/reference/human_sncRNA"
OUT="$STAGE/result"
LOG="$OUT/logs"
COUNT_DIR="$OUT/counts"

MODE="end"
MIN_LENGTH=15
LABEL=""
DEDUP_MODE="best"
JOBS=9
CA_THREADS=6
BT_THREADS=20
SAMPLES=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode) MODE="$2"; shift 2 ;;
        --min-length) MIN_LENGTH="$2"; shift 2 ;;
        --dedup-mode) DEDUP_MODE="$2"; shift 2 ;;
        --label) LABEL="$2"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --cutadapt-threads) CA_THREADS="$2"; shift 2 ;;
        --bowtie-threads) BT_THREADS="$2"; shift 2 ;;
        --samples) SAMPLES="$2"; shift 2 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done

case "$MODE" in
    end)   BT_MODE="--end-to-end" ;;
    local) BT_MODE="--local" ;;
    *) echo "mode must be end or local" >&2; exit 2 ;;
esac

PY="${CONDA_PREFIX:-/mnt/raid/wutian/.conda/envs/glycorna}/bin/python"
CUTADAPT="${CUTADAPT:-cutadapt}"
BOWTIE2="${BOWTIE2:-bowtie2}"
PIGZ_BIN="${PIGZ_BIN:-pigz}"
ADAPTER="AGATCGGTTGAGCACACGTCTGAACTCCAGTCAC"
LABEL="${LABEL:-$MODE}"

mkdir -p "$COUNT_DIR" "$LOG" "$OUT/$MODE"

if [[ -z "$SAMPLES" ]]; then
    SAMPLES=$(awk -F'\t' 'NR>1{print $1}' "$CONFIG/samples.tsv")
fi

run_one() {
    local sample="$1"
    local row fastq
    row=$(awk -F'\t' -v s="$sample" '$1==s{print; exit}' "$CONFIG/samples.tsv")
    if [[ -z "$row" ]]; then echo "unknown sample $sample" >&2; return 2; fi
    fastq=$(echo "$row" | cut -f6)
    local out="$COUNT_DIR/${sample}.${LABEL}.counts.tsv"
    local seed
    seed=$(printf '%s' "$sample" | cksum | cut -d' ' -f1)
    local t0 t1
    t0=$(date +%s)

    echo "[$(date '+%F %T')] START $sample ($LABEL)" >&2
    "$PIGZ_BIN" -dc "$REPO/$fastq" \
      | "$CUTADAPT" -j "$CA_THREADS" \
            -u 6 --rename='{id}_{cut_prefix}' \
            -a "$ADAPTER" -e 0.1 -O 5 -m "$MIN_LENGTH" \
            -o - - 2> "$LOG/${sample}.${LABEL}.cutadapt.log" \
      | "$BOWTIE2" -x "$REF" -U - "$BT_MODE" -k 10 --no-unal -p "$BT_THREADS" \
            2> "$LOG/${sample}.${LABEL}.bowtie2.log" \
      | "$PY" "$HERE/align-dedup-count.py" --seed "$seed" --dedup-mode "$DEDUP_MODE" --out "$out"

    t1=$(date +%s)
    echo "[$(date '+%F %T')] DONE  $sample ($LABEL) in $((t1-t0)) s" >&2
}

export -f run_one
export HERE STAGE PROJECT REPO CONFIG REF COUNT_DIR LOG MODE LABEL MIN_LENGTH DEDUP_MODE CA_THREADS BT_THREADS BT_MODE PY CUTADAPT BOWTIE2 PIGZ_BIN ADAPTER

# Simple job pool.
running=0
for s in $SAMPLES; do
    run_one "$s" &
    running=$((running+1))
    if (( running >= JOBS )); then
        wait -n
        running=$((running-1))
    fi
done
wait

echo "[$(date '+%F %T')] all samples finished ($LABEL)" >&2
