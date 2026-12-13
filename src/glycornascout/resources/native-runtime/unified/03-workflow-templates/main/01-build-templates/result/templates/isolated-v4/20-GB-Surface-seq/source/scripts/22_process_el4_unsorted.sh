#!/usr/bin/env bash
# Purpose: EL4 B1/B2 fallback — STAR with UNSORTED BAM (avoids a STAR 2.7.11b
#          BAM-sort deadlock observed with 100M reads + SortedByCoordinate),
#          then featureCounts. Counts are equivalent: featureCounts does not
#          require coordinate-sorted input.
# Usage: 22_process_el4_unsorted.sh <sample B1|B2>
# Created: 2026-10-29
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2}' "$WORKDIR/metadata/el4_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="$ROW"
TRIMMED="$WORKDIR/results/trimmed/${RUN}.trimmed.fastq.gz"
BAM="$WORKDIR/results/star/${SAMPLE}_Aligned.unsorted.out.bam"
PREFIX="$WORKDIR/results/star/${SAMPLE}_"
FC_OUT="$WORKDIR/results/counts/${SAMPLE}.featureCounts.txt"

[[ -s "$TRIMMED" ]] || { echo "missing trimmed FASTQ: $TRIMMED" >&2; exit 2; }
[[ -s "$EL4_INDEX/SA" ]] || { echo "missing index" >&2; exit 2; }

log_msg "[$SAMPLE/$RUN] STAR (unsorted BAM)"
if [[ ! -s "$BAM" ]]; then
  "$STAR" --runMode alignReads \
    --runThreadN "${STAR_THREADS:-32}" \
    --genomeDir "$EL4_INDEX" \
    --readFilesIn "$TRIMMED" --readFilesCommand zcat \
    --outFileNamePrefix "$PREFIX" \
    --outSAMtype BAM Unsorted \
    --quantMode GeneCounts \
    > "$WORKDIR/logs/star_${SAMPLE}_unsorted.stdout.log" 2>&1
fi

log_msg "[$SAMPLE/$RUN] featureCounts"
if [[ ! -s "$FC_OUT" ]]; then
  "$FEATURECOUNTS" -T "${FC_THREADS:-8}" -t exon -g gene_id \
    -a "$EL4_GTF" -o "$FC_OUT" "$BAM" \
    > "$WORKDIR/logs/featureCounts_${SAMPLE}.stdout.log" 2>&1
fi
log_msg "[$SAMPLE/$RUN] done"
