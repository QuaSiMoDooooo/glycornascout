#!/usr/bin/env bash
# Build the count matrix, fit the two DESeq2 models, aggregate families, and
# compare with the author's results.
#
# Usage: bash run-all.sh [--mode end|local]
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STAGE="$(dirname "$HERE")"
PROJECT="$(cd "$STAGE/../.." && pwd)"
PY="${CONDA_PREFIX:-/mnt/raid/wutian/.conda/envs/glycorna}/bin/python"
RSCRIPT="${CONDA_PREFIX:-/mnt/raid/wutian/.conda/envs/glycorna}/bin/Rscript"

MODE="end"
COUNT_LABEL=""
OUT_LABEL=""
NORM="deseq"
DSF=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --mode) MODE="$2"; shift 2 ;;
        --counts-label) COUNT_LABEL="$2"; shift 2 ;;
        --out-label) OUT_LABEL="$2"; shift 2 ;;
        --normalization) NORM="$2"; shift 2 ;;
        --dsf) DSF="$2"; shift 2 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done

ALIGN="$PROJECT/main/02-align-count"
CONFIG="$PROJECT/main/config"
COUNT_LABEL="${COUNT_LABEL:-$MODE}"
OUT_LABEL="${OUT_LABEL:-$MODE}"
OUT="$STAGE/result/$OUT_LABEL"
mkdir -p "$OUT"

"$PY" "$ALIGN/script/build-matrix.py" \
    --samples "$CONFIG/samples.tsv" \
    --counts-dir "$ALIGN/result/counts" \
    --mode "$COUNT_LABEL" \
    --transcripts "$ALIGN/data/reference/transcripts.tsv" \
    --log-dir "$ALIGN/result/logs" \
    --expected-reads "$CONFIG/expected_reads.tsv" \
    --out "$ALIGN/result/count-matrix.$COUNT_LABEL.tsv" \
    --qc-out "$ALIGN/result/qc-summary.$COUNT_LABEL.tsv"

R_EXTRA=()
[[ "$NORM" != "deseq" ]] && R_EXTRA+=(--normalization "$NORM")
[[ -n "$DSF" ]] && R_EXTRA+=(--dsf "$DSF")

"$RSCRIPT" "$HERE/fit-deseq2.R" \
    "$ALIGN/result/count-matrix.$COUNT_LABEL.tsv" \
    "$CONFIG/samples.tsv" \
    "$ALIGN/data/reference/transcripts.tsv" \
    "$OUT" "${R_EXTRA[@]}"

"$PY" "$HERE/aggregate-families.py" \
    --reference "$ALIGN/data/reference/Homo_sapiens.GRCh38.sncRNA.fa" \
    --combined "$OUT/deseq2-combined.tsv" \
    --outdir "$OUT"

RAW="$(cd "$PROJECT/../.." && pwd)/rawdata/newdata/26 Nature VEGF"
"$PY" "$HERE/compare-author.py" \
    --reproduced "$OUT/deseq2-combined.tsv" \
    --reproduced-families "$OUT/family-hits.tsv" \
    --transcripts "$ALIGN/data/reference/transcripts.tsv" \
    --author-xlsx "$RAW/GSE279647/GSE279647_GEO_VEGFA_IP_seq.xlsx" \
    --author-families "$RAW/GSE279647/author_VEGFA165_RIP_families.tsv" \
    --author-glyco "$RAW/GSE279647/author_VEGFA165_glycoRNA_overlap.tsv" \
    --outdir "$OUT/comparison"

echo "done: $OUT"
