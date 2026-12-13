#!/usr/bin/env bash
# Purpose: EL4 STAR alignment writing the BAM to /dev/shm (RAM) when the shared
#          RAID stalls on multi-GB BAM writes; counts are written to the workdir.
# Usage: 04d_process_el4_shm.sh <sample>
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2}' "$WORKDIR/metadata/el4_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="$ROW"
TRIMMED="$WORKDIR/results/trimmed/${RUN}.trimmed.fastq.gz"
SHM="/dev/shm/el4_${SAMPLE}"
PREFIX="$SHM/${SAMPLE}_"
BAM="${PREFIX}Aligned.out.bam"
FC_OUT="$WORKDIR/results/counts/${SAMPLE}.featureCounts.txt"
STAR_THREADS="${STAR_THREADS:-24}"
FC_THREADS="${FC_THREADS:-8}"

mkdir -p "$SHM" "$WORKDIR/results/star" "$WORKDIR/results/counts" "$WORKDIR/results/qc/samtools"
[[ -s "$TRIMMED" ]] || { echo "missing trimmed FASTQ: $TRIMMED" >&2; exit 2; }
[[ -s "$EL4_INDEX/SA" ]] || { echo "missing STAR index" >&2; exit 2; }
gzip -t "$TRIMMED"

log_msg "[$SAMPLE/$RUN] STAR alignment (BAM in /dev/shm)"
"$STAR" --runMode alignReads \
  --runThreadN "$STAR_THREADS" \
  --genomeDir "$EL4_INDEX" \
  --readFilesIn "$TRIMMED" \
  --readFilesCommand zcat \
  --outFileNamePrefix "$PREFIX" \
  --outSAMtype BAM Unsorted \
  --quantMode GeneCounts \
  2> "$WORKDIR/logs/star_${SAMPLE}.time.log"

for f in Log.out Log.progress.out Log.final.out ReadsPerGene.out.tab SJ.out.tab; do
  [[ -e "${PREFIX}${f}" ]] && mv "${PREFIX}${f}" "$WORKDIR/results/star/${SAMPLE}_${f}"
done

"$SAMTOOLS" flagstat "$BAM" > "$WORKDIR/results/qc/samtools/${SAMPLE}.flagstat.txt"

log_msg "[$SAMPLE/$RUN] featureCounts"
"$FEATURECOUNTS" -T "$FC_THREADS" -t exon -g gene_id \
  -a "$EL4_GTF" -o "$FC_OUT" "$BAM" \
  > "$WORKDIR/logs/featureCounts_${SAMPLE}.stdout.log" 2>&1

rm -rf "$SHM"
log_msg "[$SAMPLE/$RUN] done"
