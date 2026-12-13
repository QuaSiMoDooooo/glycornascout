#!/usr/bin/env bash
# AMOUR mouse surface-RNA reproduction: exact-sequence dedup with seqkit + kallisto SE.
# seqkit rmdup -s is used as a fast, exact-duplicate equivalent of clumpify dedupe=t.
set -uo pipefail
WL=/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour
RAW=/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR/sequencing/GSE252429
B=/mnt/raid/wutian/.conda/envs/glycorna/bin
SEQKIT=/mnt/raid/wutian/miniconda3/bin/seqkit
export PATH="$B:$PATH"
IDX=$WL/data/reference/gencode.vM33.idx
DDIR=$WL/data/dedup/seqkit
KOUT=$WL/data/kallisto
LOG=$WL/logs
mkdir -p "$DDIR" "$KOUT" "$LOG"
SAMPLES=$(cut -f3 "$WL/metadata/sample-map.tsv" | tail -n +2 | paste -sd,)
[ $# -gt 0 ] && SAMPLES=$1

one () {
  local s=$1
  local r1=$RAW/${s}_1.fastq.gz
  local d=$DDIR/${s}.dedup.fq.gz
  local k=$KOUT/$s
  local l=$LOG/${s}.seqkit.log
  {
    echo "[$(date -Is)] START $s seqkit"
    if [ ! -s "$d" ]; then
      $SEQKIT rmdup -s -j 12 -o "$d" "$r1"
    else
      echo "skip dedup (exists)"
    fi
    if [ ! -s "$k/abundance.tsv" ]; then
      mkdir -p "$k"
      $B/kallisto quant -i "$IDX" -o "$k" --single -l 30 -s 10 -t 8 "$d"
    else
      echo "skip kallisto (exists)"
    fi
    echo "[$(date -Is)] DONE $s"
  } > "$l" 2>&1
}
export -f one
export WL RAW B SEQKIT IDX DDIR KOUT LOG
echo "$SAMPLES" | tr ',' '\n' | xargs -P 6 -I{} bash -c 'one {}'
echo "[$(date -Is)] SEQKIT PIPELINE COMPLETE"
