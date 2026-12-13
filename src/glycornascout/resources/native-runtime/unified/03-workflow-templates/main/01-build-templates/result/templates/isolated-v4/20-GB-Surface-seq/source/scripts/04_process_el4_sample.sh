#!/usr/bin/env bash
# Purpose: EL4 Surface-seq per-sample Trimmomatic -> STAR -> featureCounts
# Usage: 04_process_el4_sample.sh <sample A1|A2|A3|B1|B2>
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2"\t"$3}' "$WORKDIR/metadata/el4_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="${ROW%%$'\t'*}"
VARIATION="${ROW##*$'\t'}"
FASTQ="$GSE/${RUN}.fastq.gz"
TRIMMED="$WORKDIR/results/trimmed/${RUN}.trimmed.fastq.gz"
TRIM_LOG="$WORKDIR/results/trimmed/${RUN}.trimmomatic.log"
BAM="$WORKDIR/results/star/${SAMPLE}_Aligned.sortedByCoord.out.bam"
PREFIX="$WORKDIR/results/star/${SAMPLE}_"
FC_OUT="$WORKDIR/results/counts/${SAMPLE}.featureCounts.txt"

TRIM_THREADS="${TRIM_THREADS:-8}"
STAR_THREADS="${STAR_THREADS:-24}"
BAM_SORT_THREADS="${BAM_SORT_THREADS:-8}"
FC_THREADS="${FC_THREADS:-8}"

mkdir -p "$WORKDIR/results/trimmed" "$WORKDIR/results/star" "$WORKDIR/results/counts" \
         "$WORKDIR/results/qc/samtools"

[[ -s "$FASTQ" ]] || { echo "missing FASTQ: $FASTQ" >&2; exit 2; }
[[ -s "$EL4_INDEX/SA" ]] || { echo "missing STAR index: $EL4_INDEX" >&2; exit 2; }

log_msg "[$SAMPLE/$RUN] Trimmomatic SE (adapter + sliding window)"
if [[ ! -s "$TRIMMED" ]] || ! gzip -t "$TRIMMED" 2>/dev/null; then
  "$TRIMMOMATIC" SE -threads "$TRIM_THREADS" -phred33 \
    "$FASTQ" "$TRIMMED" \
    "ILLUMINACLIP:${EL4_ADAPTER}:2:20:7" SLIDINGWINDOW:4:15 MINLEN:20 \
    > /dev/null 2> "$TRIM_LOG"
fi
gzip -t "$TRIMMED"

log_msg "[$SAMPLE/$RUN] STAR alignment"
if [[ ! -s "${BAM}.bai" ]]; then
  /usr/bin/time -v "$STAR" --runMode alignReads \
    --runThreadN "$STAR_THREADS" \
    --genomeDir "$EL4_INDEX" \
    --readFilesIn "$TRIMMED" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$PREFIX" \
    --outSAMtype BAM SortedByCoordinate \
    --outBAMsortingThreadN "$BAM_SORT_THREADS" \
    --limitBAMsortRAM 20000000000 \
    --quantMode GeneCounts \
    2> "$WORKDIR/logs/star_${SAMPLE}.time.log"
  "$SAMTOOLS" index "$BAM"
fi
"$SAMTOOLS" flagstat "$BAM" > "$WORKDIR/results/qc/samtools/${SAMPLE}.flagstat.txt"
"$SAMTOOLS" idxstats "$BAM" > "$WORKDIR/results/qc/samtools/${SAMPLE}.idxstats.txt"

log_msg "[$SAMPLE/$RUN] featureCounts (exon, gene_id, unstranded, unique)"
if [[ ! -s "$FC_OUT" ]]; then
  "$FEATURECOUNTS" -T "$FC_THREADS" -t exon -g gene_id \
    -a "$EL4_GTF" -o "$FC_OUT" "$BAM" \
    > "$WORKDIR/logs/featureCounts_${SAMPLE}.stdout.log" 2>&1
fi

log_msg "[$SAMPLE/$RUN] done"
