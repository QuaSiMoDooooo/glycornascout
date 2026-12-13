#!/usr/bin/env bash
# AMOUR mouse surface-RNA reproduction pipeline.
# Steps (per sample): adapter/quality trim -> PCR duplicate removal (clumpify) -> kallisto SE TPM.
# Usage: run_pipeline.sh --method tg|trimmo --samples SRR1,SRR2,... [--fastqc]
set -uo pipefail

WL=/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour
RAW=/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR/sequencing/GSE252429
B=/mnt/raid/wutian/.conda/envs/glycorna/bin
export PATH="$B:$PATH"
IDX=$WL/data/reference/gencode.vM33.idx
METHOD=tg
SAMPLES=""
FASTQC=0
while [ $# -gt 0 ]; do
  case "$1" in
    --method) METHOD=$2; shift 2;;
    --samples) SAMPLES=$2; shift 2;;
    --fastqc) FASTQC=1; shift;;
    *) echo "unknown arg $1"; exit 1;;
  esac
done
case "$METHOD" in
  tg)     TDIR=$WL/data/trimmed/tg;     DDIR=$WL/data/dedup/tg;;
  trimmo) TDIR=$WL/data/trimmed/trimmo; DDIR=$WL/data/dedup/trimmo;;
  q)      TDIR=$WL/data/trimmed/q;      DDIR=$WL/data/dedup/q;;
  dedup)  TDIR=$WL/data/trimmed/dedup;  DDIR=$WL/data/dedup/dedup;;
  *) echo "bad method"; exit 1;;
esac
LOG=$WL/logs
mkdir -p "$TDIR" "$DDIR" "$WL/data/kallisto" "$LOG"
[ -z "$SAMPLES" ] && SAMPLES=$(cut -f3 "$WL/metadata/sample-map.tsv" | tail -n +2 | paste -sd,)

ADS=/mnt/raid/wutian/.conda/envs/glycorna/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa

one () {
  local s=$1
  local r1=$RAW/${s}_1.fastq.gz
  local t=$TDIR/${s}.trimmed.fq.gz
  local d=$DDIR/${s}.dedup.fq.gz
  local k=$WL/data/kallisto/$s
  local l=$LOG/${s}.${METHOD}.log
  {
    echo "[$(date -Is)] START $s method=$METHOD"
    if [ ! -s "$t" ]; then
      if [ "$METHOD" = trimmo ]; then
        $B/trimmomatic SE -threads 12 -phred33 "$r1" "$t" \
          ILLUMINACLIP:$ADS:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:15
      elif [ "$METHOD" = q ]; then
        $B/trimmomatic SE -threads 12 -phred33 "$r1" "$t" \
          LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:15
      elif [ "$METHOD" = dedup ]; then
        ln -sf "$r1" "$t"
      else
        $B/trim_galore --quality 20 --phred33 --length 15 -o "$TDIR" "$r1"
        mv "$TDIR/${s}_1_trimmed.fq.gz" "$t"
      fi
    else
      echo "skip trim (exists)"
    fi
    if [ ! -s "$d" ]; then
      $B/clumpify.sh qin=auto in="$t" out="$d" threads=8 -Xmx48g \
        dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t
    else
      echo "skip dedup (exists)"
    fi
    if [ ! -s "$k/abundance.tsv" ]; then
      mkdir -p "$k"
      $B/kallisto quant -i "$IDX" -o "$k" --single -l 30 -s 10 -t 8 "$d"
    else
      echo "skip kallisto (exists)"
    fi
    if [ "$FASTQC" = 1 ]; then
      mkdir -p "$WL/data/fastqc"
      [ -s "$WL/data/fastqc/${s}_raw_fastqc.zip" ] || $B/fastqc -t 2 -o "$WL/data/fastqc" "$r1"
      [ -s "$WL/data/fastqc/${s}.trimmed_fastqc.zip" ] || $B/fastqc -t 2 -o "$WL/data/fastqc" "$t"
    fi
    echo "[$(date -Is)] DONE $s"
  } > "$l" 2>&1
}
export -f one
export WL RAW B IDX METHOD TDIR DDIR LOG ADS FASTQC

echo "$SAMPLES" | tr ',' '\n' | xargs -P 4 -I{} bash -c 'one {}'
echo "[$(date -Is)] PIPELINE COMPLETE method=$METHOD"
