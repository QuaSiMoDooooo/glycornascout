#!/usr/bin/env bash
# STAR + featureCounts branch of the published AMOUR processing (mouse surface samples).
# Uses the dedup FASTQ kept in /dev/shm and writes the unsorted BAM there to avoid RAID stalls.
set -uo pipefail
WL=/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour
B=/mnt/raid/wutian/.conda/envs/glycorna/bin
export PATH="$B:$PATH"
REF=$WL/data/reference
IDX=$REF/star_M33
GTF=$REF/gencode.vM33.annotation.gtf
TMP=/dev/shm/ds1017_amour_work
CNT=$WL/data/counts
LOG=$WL/logs
mkdir -p "$IDX" "$CNT" "$LOG"

if [ "${1:-}" = "index" ]; then
  STAR --runMode genomeGenerate --runThreadN 32 --genomeDir "$IDX" \
    --genomeFastaFiles "$REF/GRCm39.genome.fa" \
    --sjdbGTFfile "$GTF" --sjdbOverhang 100 \
    --outFileNamePrefix "$IDX/" > "$LOG/ds1017_star_index.log" 2>&1
  echo "index done"
  exit 0
fi

SAMPLES=$(cut -f3 "$WL/metadata/sample-map.tsv" | tail -n +2 | paste -sd,)
[ $# -gt 0 ] && SAMPLES=$1

one () {
  local s=$1
  local fq=$TMP/${s}.dedup.fq.gz
  local bam=$TMP/${s}.Aligned.out.bam
  local cnt=$CNT/${s}.counts.txt
  {
    echo "[$(date -Is)] START $s"
    if [ ! -s "$fq" ]; then echo "missing $fq"; exit 1; fi
    if [ ! -s "$cnt" ]; then
      STAR --runThreadN 12 --genomeDir "$IDX" --readFilesIn "$fq" --readFilesCommand zcat \
        --outFileNamePrefix "$TMP/${s}." --outFilterMultimapNmax 20 \
        --outSAMtype BAM Unsorted > "$LOG/${s}.star.log" 2>&1
      featureCounts -T 6 -t exon -g gene_id -a "$GTF" -o "$cnt" "$bam" > "$LOG/${s}.featurecounts.log" 2>&1
      rm -f "$bam"
    fi
    echo "[$(date -Is)] DONE $s"
  } > "$LOG/${s}.star_branch.log" 2>&1
}
export -f one
export WL B REF IDX GTF TMP CNT LOG
echo "$SAMPLES" | tr ',' '\n' | xargs -P 4 -I{} bash -c 'one {}'
echo "[$(date -Is)] STAR BRANCH COMPLETE"
