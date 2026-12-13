#!/usr/bin/env bash
# Purpose: Reproduce N libraries using the current O-study primary workflow
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
set -Eeuo pipefail
TASK_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd -- "$TASK_ROOT"
source /mnt/raid/wutian/miniconda3/etc/profile.d/conda.sh
conda activate glycorna
RAW_ROOT='/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/23-AnalChem-N-glycosylated -SPCgRNA/GSE277697'
for tool in trimmomatic cutadapt blastn makeblastdb blastdbcmd quantifier.pl python; do
    command -v "$tool" >/dev/null
done
mkdir -p data result reference config logs
python script/verify-inputs.py > logs/verify-inputs.log 2>&1
python script/prepare-mirna-reference.py > logs/prepare-mirna-reference.log 2>&1
python script/prepare-short-target.py > logs/prepare-short-target.log 2>&1
python script/build-target-db.py > logs/make-short-target.log 2>&1
python script/audit-reference.py > logs/audit-reference.log 2>&1
python script/audit-normalization.py > logs/audit-normalization.log 2>&1
for run in SRR30750802 SRR30750801; do
    if [[ ! -s "data/$run.clean.fastq.gz" ]]; then
        trimmomatic SE -threads 8 -phred33 "$RAW_ROOT/fastq/$run.fastq.gz" \
            "data/$run.clean.fastq.gz" LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:17 \
            > "logs/$run.trimmomatic.log" 2>&1
    fi
    if [[ ! -s "data/$run.adapter.fastq.gz" ]]; then
        cutadapt -j 8 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC -O 8 -e 0.1 -m 17 \
            -o "data/$run.adapter.fastq.gz" "data/$run.clean.fastq.gz" \
            > "logs/$run.cutadapt.log" 2>&1
    fi
    python script/collapse-reads.py "data/$run.adapter.fastq.gz" "data/$run.adapter"
done
python script/run-mirdeep.py > logs/run-mirdeep.log 2>&1
python script/run-blast-short-unique.py \
    --prefix data/SRR30750802.adapter --prefix data/SRR30750801.adapter \
    --workers "${BLAST_WORKERS:-16}" --chunk-size 5000 --max-target-seqs 100 \
    --db reference/short-target --metadata reference/short-target-metadata.tsv \
    --output-root data/blast-short-unique-target > logs/run-blast-short-unique-target.log 2>&1
python script/compare-mirna.py > logs/compare-mirna.log 2>&1
python script/compare-short-unique.py \
    --metadata reference/short-target-metadata.tsv \
    --output-root data/blast-short-unique-target \
    --result-root result --result-prefix short-unique-target \
    --branches adapter > logs/compare-short-unique-target.log 2>&1
python script/summarize-mainline.py > logs/summarize-mainline.log 2>&1
python script/report-mainline.py > logs/report-mainline.log 2>&1
python script/validate-results.py > logs/validate-results.log 2>&1
