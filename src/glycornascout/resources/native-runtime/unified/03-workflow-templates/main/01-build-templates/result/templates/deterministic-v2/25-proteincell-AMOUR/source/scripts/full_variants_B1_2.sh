#!/usr/bin/env bash
# Second-round variants: Trimmomatic quality-only vs adapter-only, then clumpify + kallisto.
set -uo pipefail
WL=/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour
R=/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR/sequencing/GSE252429
B=/mnt/raid/wutian/.conda/envs/glycorna/bin
export PATH="$B:$PATH"
IDX=$WL/data/reference/gencode.vM33.idx
O=$WL/data/fulltest
cd $O
T=16
ADS=/mnt/raid/wutian/.conda/envs/glycorna/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa

# quality-only (no adapter clipping)
(
  mkdir -p trim_q dedup_q k_q
  $B/trimmomatic SE -threads $T -phred33 $R/SRR27407681_1.fastq.gz trim_q/B1.fq.gz \
     LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:15 > trim_q/trim.log 2>&1
  $B/clumpify.sh qin=auto in=trim_q/B1.fq.gz out=dedup_q/B1.fq.gz threads=$T -Xmx24g \
     dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > dedup_q/dedup.log 2>&1
  $B/kallisto quant -i $IDX -o k_q --single -l 30 -s 10 -t $T dedup_q/B1.fq.gz > k_q.log 2>&1
  echo q_done
) > log_q.txt 2>&1 &

# adapter-only (no quality trimming)
(
  mkdir -p trim_a dedup_a k_a
  $B/trimmomatic SE -threads $T -phred33 $R/SRR27407681_1.fastq.gz trim_a/B1.fq.gz \
     ILLUMINACLIP:$ADS:2:30:10 MINLEN:15 > trim_a/trim.log 2>&1
  $B/clumpify.sh qin=auto in=trim_a/B1.fq.gz out=dedup_a/B1.fq.gz threads=$T -Xmx24g \
     dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > dedup_a/dedup.log 2>&1
  $B/kallisto quant -i $IDX -o k_a --single -l 30 -s 10 -t $T dedup_a/B1.fq.gz > k_a.log 2>&1
  echo a_done
) > log_a.txt 2>&1 &

wait
echo ALL_DONE
