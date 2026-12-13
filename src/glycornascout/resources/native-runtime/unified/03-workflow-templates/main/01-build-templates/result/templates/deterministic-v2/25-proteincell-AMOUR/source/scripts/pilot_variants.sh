#!/usr/bin/env bash
# Pilot: compare trimming/library variants against author TPM (mouse B rep1).
set -euo pipefail
W="/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/ds1017 - 25-proteincell-AMOUR"
BIN=/mnt/raid/wutian/.conda/envs/glycorna/bin
export PATH="$BIN:$PATH"
IDX="$W/data/reference/gencode.vM33.idx"
P="$W/data/pilot"
AD="$BIN/../share/trimmomatic-0.39-2/adapters/TruSeq3-PE.fa"
ADS="$BIN/../share/trimmomatic-0.39-2/adapters/TruSeq3-SE.fa"
T=8

run_trimmo_pe () { # name R1 R2
  local n=$1 r1=$2 r2=$3
  mkdir -p "$P/trim_$n"
  trimmomatic PE -threads $T -phred33 "$r1" "$r2" \
    "$P/trim_$n/${n}_1P.fq.gz" "$P/trim_$n/${n}_1U.fq.gz" \
    "$P/trim_$n/${n}_2P.fq.gz" "$P/trim_$n/${n}_2U.fq.gz" \
    ILLUMINACLIP:"$AD":2:30:10:2:keepBothReads LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:15 \
    > "$P/trim_$n.log" 2>&1
}
run_trimmo_se () { # name R1
  local n=$1 r1=$2
  mkdir -p "$P/trim_$n"
  trimmomatic SE -threads $T -phred33 "$r1" "$P/trim_$n/${n}.fq.gz" \
    ILLUMINACLIP:"$ADS":2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:15 \
    > "$P/trim_$n.log" 2>&1
}
run_dedup_se () { # name
  local n=$1
  mkdir -p "$P/dedup_$n"
  clumpify.sh qin=auto in="$P/trim_$n/${n}.fq.gz" out="$P/dedup_$n/${n}.dedup.fq.gz" \
    dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t \
    > "$P/dedup_$n.log" 2>&1
}
run_dedup_pe () { # name
  local n=$1
  mkdir -p "$P/dedup_$n"
  clumpify.sh qin=auto in="$P/trim_$n/${n}_1P.fq.gz" in2="$P/trim_$n/${n}_2P.fq.gz" \
    out="$P/dedup_$n/${n}_1.dedup.fq.gz" out2="$P/dedup_$n/${n}_2.dedup.fq.gz" \
    dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t \
    > "$P/dedup_$n.log" 2>&1
}
run_kallisto_se () { # name fq
  local n=$1 fq=$2
  mkdir -p "$P/kallisto_$n"
  kallisto quant -i "$IDX" -o "$P/kallisto_$n" --single -l 30 -s 10 -t $T "$fq" \
    > "$P/kallisto_$n.log" 2>&1
}
run_kallisto_pe () { # name r1 r2
  local n=$1 r1=$2 r2=$3
  mkdir -p "$P/kallisto_$n"
  kallisto quant -i "$IDX" -o "$P/kallisto_$n" -t $T "$r1" "$r2" \
    > "$P/kallisto_$n.log" 2>&1
}

# B1 variants
run_trimmo_pe B1 "$P/B1_R1.sub.fq.gz" "$P/B1_R2.sub.fq.gz" &
run_trimmo_se B1 "$P/B1_R1.sub.fq.gz" &
wait
mkdir -p "$P/dedup_B1_pe"
clumpify.sh qin=auto in="$P/trim_B1/B1_1P.fq.gz" in2="$P/trim_B1/B1_2P.fq.gz" \
  out="$P/dedup_B1_pe/B1_pe_1.dedup.fq.gz" out2="$P/dedup_B1_pe/B1_pe_2.dedup.fq.gz" \
  dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > "$P/dedup_B1_pe.log" 2>&1 &
mkdir -p "$P/dedup_B1_se"
clumpify.sh qin=auto in="$P/trim_B1/B1.fq.gz" out="$P/dedup_B1_se/B1.dedup.fq.gz" \
  dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > "$P/dedup_B1_se.log" 2>&1 &
# trim_galore SE already done: tg_test/B1_R1.sub_trimmed.fq.gz
mkdir -p "$P/dedup_B1_tg"
clumpify.sh qin=auto in="$P/tg_test/B1_R1.sub_trimmed.fq.gz" out="$P/dedup_B1_tg/B1.dedup.fq.gz" \
  dedupe=t repair=f lowcomplexity=f rcomp=f deleteinput=f deletetemp=t > "$P/dedup_B1_tg.log" 2>&1 &
wait
run_kallisto_pe B1_trimmo_pe "$P/dedup_B1_pe/B1_pe_1.dedup.fq.gz" "$P/dedup_B1_pe/B1_pe_2.dedup.fq.gz" &
run_kallisto_se B1_trimmo_se "$P/dedup_B1_se/B1.dedup.fq.gz" &
run_kallisto_se B1_tg_se "$P/dedup_B1_tg/B1.dedup.fq.gz" &
run_kallisto_se B1_raw_se "$P/B1_R1.sub.fq.gz" &
wait
echo DONE
