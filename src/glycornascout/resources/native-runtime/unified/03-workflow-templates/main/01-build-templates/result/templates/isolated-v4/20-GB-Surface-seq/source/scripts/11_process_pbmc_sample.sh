#!/usr/bin/env bash
# Purpose: PBMC Surface-FISHseq per-sample Trimmomatic PE -> STAR -> featureCounts
# Usage: 11_process_pbmc_sample.sh <sample>
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

SAMPLE="${1:?usage: $0 <sample>}"
ROW=$(awk -v s="$SAMPLE" 'NR>1 && $1==s {print $2}' "$WORKDIR/metadata/pbmc_samples.tsv")
[[ -n "$ROW" ]] || { echo "unknown sample: $SAMPLE" >&2; exit 2; }
RUN="$ROW"
R1="$GSE/${RUN}_1.fastq.gz"
R2="$GSE/${RUN}_2.fastq.gz"
OUTDIR="$WORKDIR/results/pbmc"
TRIMMED="$OUTDIR/trimmed"
STARDIR="$OUTDIR/star"
COUNTDIR="$OUTDIR/counts"
TRIM_LOG="$TRIMMED/${SAMPLE}.trimmomatic.log"
SHM="/dev/shm/pbmc_${SAMPLE}"
PREFIX="$SHM/${SAMPLE}_"
BAM="${PREFIX}Aligned.out.bam"

TRIM_THREADS="${TRIM_THREADS:-4}"
STAR_THREADS="${STAR_THREADS:-16}"
FC_THREADS="${FC_THREADS:-4}"
ADAPTER="${PBMC_ADAPTER:-$TRIM_ADAPTER_DIR/TruSeq3-PE-2.fa}"
INDEX="$HUMAN_REF/star_index_v29"
GTF29="$HUMAN_REF/gencode.v29.chr_patch_hapl_scaff.annotation.gtf"
GTF33="$HUMAN_REF/gencode.v33.annotation.gtf"

mkdir -p "$TRIMMED" "$STARDIR" "$COUNTDIR" "$WORKDIR/results/qc/samtools" "$WORKDIR/logs"
[[ -s "$R1" && -s "$R2" ]] || { echo "missing FASTQ for $SAMPLE" >&2; exit 2; }
[[ -s "$INDEX/SA" ]] || { echo "missing human STAR index: $INDEX" >&2; exit 2; }
[[ -s "$GTF29" ]] || { echo "missing v29 GTF: $GTF29" >&2; exit 2; }

log_msg "[$SAMPLE/$RUN] Trimmomatic PE"
if [[ ! -s "$TRIMMED/${SAMPLE}_1P.fastq.gz" ]] || [[ ! -s "$TRIMMED/${SAMPLE}_2P.fastq.gz" ]]; then
  "$TRIMMOMATIC" PE -threads "$TRIM_THREADS" -phred33 \
    "$R1" "$R2" \
    "$TRIMMED/${SAMPLE}_1P.fastq.gz" "$TRIMMED/${SAMPLE}_1U.fastq.gz" \
    "$TRIMMED/${SAMPLE}_2P.fastq.gz" "$TRIMMED/${SAMPLE}_2U.fastq.gz" \
    "ILLUMINACLIP:${ADAPTER}:2:30:10" SLIDINGWINDOW:4:15 MINLEN:50 \
    > /dev/null 2> "$TRIM_LOG"
fi

need_star=1
if [[ -s "$COUNTDIR/${SAMPLE}.v29.featureCounts.txt" && -s "$COUNTDIR/${SAMPLE}.v33.featureCounts.txt" ]]; then
  need_star=0
fi

if [[ "$need_star" -eq 1 ]]; then
  mkdir -p "$SHM"
  log_msg "[$SAMPLE/$RUN] STAR PE alignment (BAM in /dev/shm)"
  /usr/bin/time -v "$STAR" --runMode alignReads \
    --runThreadN "$STAR_THREADS" \
    --genomeDir "$INDEX" \
    --readFilesIn "$TRIMMED/${SAMPLE}_1P.fastq.gz" "$TRIMMED/${SAMPLE}_2P.fastq.gz" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$PREFIX" \
    --outSAMtype BAM Unsorted \
    --quantMode GeneCounts \
    2> "$WORKDIR/logs/star_pbmc_${SAMPLE}.time.log"
  for f in Log.out Log.progress.out Log.final.out ReadsPerGene.out.tab SJ.out.tab; do
    [[ -e "${PREFIX}${f}" ]] && mv "${PREFIX}${f}" "$STARDIR/${SAMPLE}_${f}"
  done
  "$SAMTOOLS" flagstat "$BAM" > "$WORKDIR/results/qc/samtools/pbmc_${SAMPLE}.flagstat.txt"

  log_msg "[$SAMPLE/$RUN] featureCounts v29 (author annotation)"
  if [[ ! -s "$COUNTDIR/${SAMPLE}.v29.featureCounts.txt" ]]; then
    "$FEATURECOUNTS" -T "$FC_THREADS" -p -t exon -g gene_id \
      -a "$GTF29" -o "$COUNTDIR/${SAMPLE}.v29.featureCounts.txt" "$BAM" \
      > "$WORKDIR/logs/featureCounts_pbmc_${SAMPLE}.v29.log" 2>&1
  fi

  if [[ -s "$GTF33" ]]; then
    log_msg "[$SAMPLE/$RUN] featureCounts v33 (paper annotation)"
    if [[ ! -s "$COUNTDIR/${SAMPLE}.v33.featureCounts.txt" ]]; then
      "$FEATURECOUNTS" -T "$FC_THREADS" -p -t exon -g gene_id \
        -a "$GTF33" -o "$COUNTDIR/${SAMPLE}.v33.featureCounts.txt" "$BAM" \
        > "$WORKDIR/logs/featureCounts_pbmc_${SAMPLE}.v33.log" 2>&1
    fi
  fi
  rm -rf "$SHM"
fi
log_msg "[$SAMPLE/$RUN] done"
