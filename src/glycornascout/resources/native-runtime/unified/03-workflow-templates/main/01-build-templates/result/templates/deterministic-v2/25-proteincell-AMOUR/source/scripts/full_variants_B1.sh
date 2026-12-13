#!/usr/bin/env bash
# Full-depth variant benchmark on mouse B rep1 (SRR27407681).
set -uo pipefail
WL=/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/.ds1017_amour
R=/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-proteincell-AMOUR/sequencing/GSE252429
B=/mnt/raid/wutian/.conda/envs/glycorna/bin
IDX=$WL/data/reference/gencode.vM33.idx
O=$WL/data/fulltest
mkdir -p $O
cd $O
T=16
ADS=/mnt/raid/wutian/.conda/envs/glycorna/share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa

# 1. Trimmomatic SE -> clumpify -> kallisto SE
(
  mkdir -p trimmo
  $B/trimmomatic SE -threads $T -phred33 $R/SRR27407681_1.fastq.gz trimmo/B1.fq.gz \
     ILLUMINACLIP:$ADS:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:15 > trimmo/trim.log 2>&1
  mkdir -p dedup_trimmo
  $B/clumpify.sh qin=auto in=trimmo/B1.fq.gz out=dedup_trimmo/B1.fq.gz threads=$T \
     dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > dedup_trimmo/dedup.log 2>&1
  mkdir -p k_trimmo
  $B/kallisto quant -i $IDX -o k_trimmo --single -l 30 -s 10 -t $T dedup_trimmo/B1.fq.gz > k_trimmo.log 2>&1
  echo trimmo_done
) > log_trimmo.txt 2>&1 &

# 2. trim_galore SE -> clumpify -> kallisto SE
(
  mkdir -p tg
  $B/trim_galore --quality 20 --phred33 --length 15 -o tg $R/SRR27407681_1.fastq.gz > tg/trim.log 2>&1
  mkdir -p dedup_tg
  $B/clumpify.sh qin=auto in=tg/SRR27407681_1_trimmed.fq.gz out=dedup_tg/B1.fq.gz threads=$T \
     dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > dedup_tg/dedup.log 2>&1
  mkdir -p k_tg
  $B/kallisto quant -i $IDX -o k_tg --single -l 30 -s 10 -t $T dedup_tg/B1.fq.gz > k_tg.log 2>&1
  echo tg_done
) > log_tg.txt 2>&1 &

# 3. raw R1 -> kallisto SE
(
  mkdir -p k_raw
  $B/kallisto quant -i $IDX -o k_raw --single -l 30 -s 10 -t $T $R/SRR27407681_1.fastq.gz > k_raw.log 2>&1
  echo raw_done
) > log_raw.txt 2>&1 &

# 4. raw R1 -> clumpify -> kallisto SE
(
  mkdir -p dedup_raw
  $B/clumpify.sh qin=auto in=$R/SRR27407681_1.fastq.gz out=dedup_raw/B1.fq.gz threads=$T \
     dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > dedup_raw/dedup.log 2>&1
  mkdir -p k_rawdedup
  $B/kallisto quant -i $IDX -o k_rawdedup --single -l 30 -s 10 -t $T dedup_raw/B1.fq.gz > k_rawdedup.log 2>&1
  echo rawdedup_done
) > log_rawdedup.txt 2>&1 &

# 5. trim_galore on R2 -> clumpify -> kallisto SE (test orientation)
(
  mkdir -p tgR2
  $B/trim_galore --quality 20 --phred33 --length 15 -o tgR2 $R/SRR27407681_2.fastq.gz > tgR2/trim.log 2>&1
  mkdir -p dedup_tgR2
  $B/clumpify.sh qin=auto in=tgR2/SRR27407681_2_trimmed.fq.gz out=dedup_tgR2/B1.fq.gz threads=$T \
     dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > dedup_tgR2/dedup.log 2>&1
  mkdir -p k_tgR2
  $B/kallisto quant -i $IDX -o k_tgR2 --single -l 30 -s 10 -t $T dedup_tgR2/B1.fq.gz > k_tgR2.log 2>&1
  echo tgR2_done
) > log_tgR2.txt 2>&1 &

wait
echo ALL_DONE
