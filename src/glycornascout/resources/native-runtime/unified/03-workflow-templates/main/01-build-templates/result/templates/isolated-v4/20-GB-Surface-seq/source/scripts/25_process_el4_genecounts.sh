#!/usr/bin/env bash
# Purpose: EL4 B1/B2 final fallback — per-chunk STAR with --outSAMtype None and
#          --quantMode GeneCounts (the exact mode that succeeded in the prior
#          independent reanalysis), then sum ReadsPerGene column 2 (unstranded
#          unique counts) across chunks into a featureCounts-like table.
# Usage: 25_process_el4_genecounts.sh <sample B1|B2>
# Created: 2026-10-29
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2}' "$WORKDIR/metadata/el4_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="$ROW"
CHUNK_DIR="$WORKDIR/results/trimmed/chunks/${SAMPLE}"
GCDIR="$WORKDIR/results/star/genecounts/${SAMPLE}"
OUT="$WORKDIR/results/counts/${SAMPLE}.featureCounts.txt"
mkdir -p "$GCDIR" "$WORKDIR/logs"

[[ -d "$CHUNK_DIR" ]] || { echo "missing chunks: $CHUNK_DIR" >&2; exit 2; }

for chunk in "$CHUNK_DIR"/${SAMPLE}.chunk.*; do
  base=$(basename "$chunk")
  rpg="$GCDIR/${base}_ReadsPerGene.out.tab"
  if [[ ! -s "$rpg" ]]; then
    log_msg "[$SAMPLE] STAR --outSAMtype None $base"
    "$STAR" --runMode alignReads \
      --runThreadN "${CHUNK_STAR_THREADS:-24}" \
      --genomeDir "$EL4_INDEX" \
      --readFilesIn "$chunk" \
      --outFileNamePrefix "$GCDIR/${base}_" \
      --outFilterMultimapNmax 1 \
      --quantMode GeneCounts \
      --outSAMtype None \
      > "$WORKDIR/logs/star_${SAMPLE}_${base}_genecounts.log" 2>&1
  fi
done

log_msg "[$SAMPLE] summing STAR GeneCounts"
"$RSCRIPT" - "$GCDIR" "$OUT" <<'EOF'
args <- commandArgs(trailingOnly = TRUE)
gcdir <- args[[1]]; out <- args[[2]]
files <- sort(list.files(gcdir, pattern = "_ReadsPerGene\\.out\\.tab$", full.names = TRUE))
stopifnot(length(files) > 0)
read_rpg <- function(f) {
  x <- read.delim(f, header = FALSE, skip = 4, stringsAsFactors = FALSE)
  setNames(as.numeric(x[[2]]), x[[1]])
}
lst <- lapply(files, read_rpg)
genes <- names(lst[[1]])
for (x in lst) stopifnot(identical(names(x), genes))
counts <- Reduce(`+`, lst)
res <- data.frame(Geneid = genes, count = counts, stringsAsFactors = FALSE)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", out, "with", nrow(res), "genes and", sum(counts), "counts from",
    length(files), "chunks\n")
EOF

log_msg "[$SAMPLE] done"
