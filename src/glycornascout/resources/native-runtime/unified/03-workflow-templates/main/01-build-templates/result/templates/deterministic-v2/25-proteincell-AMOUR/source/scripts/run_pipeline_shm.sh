#!/usr/bin/env bash
# Final AMOUR reproduction pipeline: clumpify exact-duplicate removal -> kallisto SE.
# The dedup FASTA is written to /dev/shm (RAM) because the RAID writeback stalls under
# concurrent multi-group clumpify output. Only the small kallisto output stays on disk.
set -uo pipefail
WL=/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour
RAW=/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR/sequencing/GSE252429
B=/mnt/raid/wutian/.conda/envs/glycorna/bin
export PATH="$B:$PATH"
IDX=$WL/data/reference/gencode.vM33.idx
KOUT=$WL/data/kallisto
TMP=/dev/shm/ds1017_amour_work
LOG=$WL/logs
mkdir -p "$KOUT" "$LOG" "$TMP"
SAMPLES=$(cut -f3 "$WL/metadata/sample-map.tsv" | tail -n +2 | paste -sd,)
[ $# -gt 0 ] && SAMPLES=$1
PAR=${PAR:-4}

one () {
  local s=$1
  local r1=$RAW/${s}_1.fastq.gz
  local d=$TMP/${s}.dedup.fq.gz
  local k=$KOUT/$s
  local l=$LOG/${s}.final.log
  {
    echo "[$(date -Is)] START $s"
    if [ ! -s "$k/abundance.tsv" ]; then
      rm -f "$d"
      $B/clumpify.sh qin=auto in="$r1" out="$d" threads=8 -Xmx48g \
        dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t
      mkdir -p "$k"
      $B/kallisto quant -i "$IDX" -o "$k" --single -l 30 -s 10 -t 12 "$d"
    else
      echo "skip (exists)"
    fi
    echo "[$(date -Is)] DONE $s"
  } > "$l" 2>&1
}
export -f one
export WL RAW B IDX KOUT TMP LOG
echo "$SAMPLES" | tr ',' '\n' | xargs -P $PAR -I{} bash -c 'one {}'
echo "[$(date -Is)] FINAL PIPELINE COMPLETE"
