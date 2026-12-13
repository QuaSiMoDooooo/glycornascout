#!/usr/bin/env bash
# Purpose: EL4 per-sample STAR alignment with UNSORTED BAM (featureCounts-compatible),
#          used when BAM sorting is the I/O bottleneck. Counts are unaffected by sort order.
# Usage: 04b_process_el4_unsorted.sh <sample>
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2}' "$WORKDIR/metadata/el4_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="$ROW"
TRIMMED="$WORKDIR/results/trimmed/${RUN}.trimmed.fastq.gz"
BAM="$WORKDIR/results/star/${SAMPLE}_Aligned.out.bam"
PREFIX="$WORKDIR/results/star/${SAMPLE}_"
FC_OUT="$WORKDIR/results/counts/${SAMPLE}.featureCounts.txt"
DONE="$WORKDIR/results/star/${SAMPLE}.counts.done"
STAR_THREADS="${STAR_THREADS:-24}"
FC_THREADS="${FC_THREADS:-8}"

mkdir -p "$WORKDIR/results/star" "$WORKDIR/results/counts" "$WORKDIR/results/qc/samtools"
[[ -s "$TRIMMED" ]] || { echo "missing trimmed FASTQ: $TRIMMED" >&2; exit 2; }
[[ -s "$EL4_INDEX/SA" ]] || { echo "missing STAR index" >&2; exit 2; }
gzip -t "$TRIMMED"

log_msg "[$SAMPLE/$RUN] STAR alignment (unsorted BAM)"
"$STAR" --runMode alignReads \
  --runThreadN "$STAR_THREADS" \
  --genomeDir "$EL4_INDEX" \
  --readFilesIn "$TRIMMED" \
  --readFilesCommand zcat \
  --outFileNamePrefix "$PREFIX" \
  --outSAMtype BAM Unsorted \
  --quantMode GeneCounts \
  2> "$WORKDIR/logs/star_${SAMPLE}.time.log"

"$SAMTOOLS" flagstat "$BAM" > "$WORKDIR/results/qc/samtools/${SAMPLE}.flagstat.txt"

log_msg "[$SAMPLE/$RUN] featureCounts"
"$FEATURECOUNTS" -T "$FC_THREADS" -t exon -g gene_id \
  -a "$EL4_GTF" -o "$FC_OUT" "$BAM" \
  > "$WORKDIR/logs/featureCounts_${SAMPLE}.stdout.log" 2>&1
touch "$DONE"
log_msg "[$SAMPLE/$RUN] done"
