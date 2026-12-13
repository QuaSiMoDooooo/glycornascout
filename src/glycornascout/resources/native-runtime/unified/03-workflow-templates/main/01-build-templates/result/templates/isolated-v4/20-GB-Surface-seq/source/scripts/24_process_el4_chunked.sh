#!/usr/bin/env bash
# Purpose: EL4 B1/B2 fallback — split the trimmed FASTQ into 25M-read chunks,
#          STAR-align each chunk (unsorted BAM), featureCounts each, then sum
#          the per-gene counts. Avoids the STAR 2.7.11b hang seen with 100M
#          reads in one run; per-gene counts are identical to a single run
#          because featureCounts counts each read independently.
# Usage: 24_process_el4_chunked.sh <sample B1|B2>
# Created: 2026-10-29
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2}' "$WORKDIR/metadata/el4_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="$ROW"
TRIMMED="$WORKDIR/results/trimmed/${RUN}.trimmed.fastq.gz"
CHUNK_DIR="$WORKDIR/results/trimmed/chunks/${SAMPLE}"
STARDIR="$WORKDIR/results/star/chunks/${SAMPLE}"
FCDIR="$WORKDIR/results/counts/chunks/${SAMPLE}"
OUT="$WORKDIR/results/counts/${SAMPLE}.featureCounts.txt"
mkdir -p "$CHUNK_DIR" "$STARDIR" "$FCDIR" "$WORKDIR/logs"

[[ -s "$TRIMMED" ]] || { echo "missing trimmed FASTQ" >&2; exit 2; }
[[ -s "$EL4_INDEX/SA" ]] || { echo "missing EL4 index" >&2; exit 2; }

# 1) split into chunks of 25M reads (100M lines) if not already present
if ! ls "$CHUNK_DIR"/${SAMPLE}.chunk.* >/dev/null 2>&1; then
  log_msg "[$SAMPLE] splitting $TRIMMED into 25M-read chunks"
  pigz -dc "$TRIMMED" | split -l 100000000 - "$CHUNK_DIR/${SAMPLE}.chunk."
fi

# 2) STAR + featureCounts per chunk
for chunk in "$CHUNK_DIR"/${SAMPLE}.chunk.*; do
  base=$(basename "$chunk")
  bam="$STARDIR/${base}_Aligned.out.bam"
  fc="$FCDIR/${base}.featureCounts.txt"
  if [[ ! -s "$fc" ]]; then
    if [[ ! -s "$bam" ]]; then
      log_msg "[$SAMPLE] STAR $base"
      "$STAR" --runMode alignReads \
        --runThreadN "${CHUNK_STAR_THREADS:-24}" \
        --genomeDir "$EL4_INDEX" \
        --readFilesIn "$chunk" \
        --outFileNamePrefix "$STARDIR/${base}_" \
        --outSAMtype BAM Unsorted \
        --quantMode GeneCounts \
        > "$WORKDIR/logs/star_${SAMPLE}_${base}.stdout.log" 2>&1
    fi
    log_msg "[$SAMPLE] featureCounts $base"
    "$FEATURECOUNTS" -T "${CHUNK_FC_THREADS:-8}" -t exon -g gene_id \
      -a "$EL4_GTF" -o "$fc" "$bam" \
      > "$WORKDIR/logs/featureCounts_${SAMPLE}_${base}.log" 2>&1
  fi
done

# 3) sum counts across chunks
log_msg "[$SAMPLE] summing chunk counts"
"$RSCRIPT" - "$FCDIR" "$OUT" <<'EOF'
args <- commandArgs(trailingOnly = TRUE)
fcdir <- args[[1]]; out <- args[[2]]
files <- sort(list.files(fcdir, pattern = "\\.featureCounts\\.txt$", full.names = TRUE))
stopifnot(length(files) > 0)
tabs <- lapply(files, function(f) read.delim(f, skip = 1, check.names = FALSE))
ref <- tabs[[1]]
for (t in tabs) stopifnot(identical(t[[1]], ref[[1]]))
counts <- Reduce(`+`, lapply(tabs, function(t) as.numeric(t[[ncol(t)]])))
res <- ref[, 1:(ncol(ref) - 1), drop = FALSE]
res[[ncol(res) + 1]] <- counts
colnames(res)[ncol(res)] <- "count"
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out, "with", nrow(res), "genes and", sum(counts), "counts from",
    length(files), "chunks\n")
EOF

log_msg "[$SAMPLE] done"
