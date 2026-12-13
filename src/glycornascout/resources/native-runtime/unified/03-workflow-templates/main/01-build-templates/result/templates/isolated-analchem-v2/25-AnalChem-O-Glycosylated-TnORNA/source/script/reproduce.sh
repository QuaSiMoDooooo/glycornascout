#!/usr/bin/env bash
# Purpose: Reproduce both TnORNA libraries and compare estimates with original GEO tables
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-29
set -Eeuo pipefail
TASK_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd -- "$TASK_ROOT"
source /mnt/raid/wutian/miniconda3/etc/profile.d/conda.sh
conda activate glycorna
RAW_ROOT='/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25-AnalChem-O‑Glycosylated -TnORNA/GSE277697'
for tool in trimmomatic cutadapt blastn makeblastdb quantifier.pl python; do
    command -v "$tool" >/dev/null
done
mkdir -p data result reference config logs
bash script/fetch-reference.sh > logs/fetch-reference.log 2>&1
python script/download-rfam.py > logs/download-rfam.log 2>&1
python script/prepare-reference.py > logs/prepare-reference.log 2>&1
makeblastdb -in reference/ncrna.fa -dbtype nucl -out reference/ncrna > logs/makeblastdb.log 2>&1
python script/audit-reference.py > logs/audit-reference.log 2>&1
python script/audit-normalization.py > logs/audit-normalization.log 2>&1
for run in SRR30750800 SRR30750799; do
    if [[ ! -s "data/$run.clean.fastq.gz" ]]; then
        trimmomatic SE -threads 8 -phred33 "$RAW_ROOT/fastq/$run.fastq.gz" \
            "data/$run.clean.fastq.gz" LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:17 \
            > "logs/$run.trimmomatic.log" 2>&1
    fi
    python script/collapse-reads.py "data/$run.clean.fastq.gz" "data/$run"
    if [[ ! -s "data/$run.adapter.fastq.gz" ]]; then
        cutadapt -j 8 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC -O 8 -e 0.1 -m 17 \
            -o "data/$run.adapter.fastq.gz" "data/$run.clean.fastq.gz" \
            > "logs/$run.cutadapt.log" 2>&1
    fi
    python script/collapse-reads.py "data/$run.adapter.fastq.gz" "data/$run.adapter"
done
python script/run-mirdeep.py > logs/run-mirdeep.log 2>&1
python script/run-blast.py --prefix data/SRR30750800 --prefix data/SRR30750799 \
    --prefix data/SRR30750800.adapter --prefix data/SRR30750799.adapter \
    --workers "${BLAST_WORKERS:-16}" > logs/run-blast.log 2>&1
python script/compare-results.py > logs/compare-results.log 2>&1
python script/prepare-short-target.py > logs/prepare-short-target.log 2>&1
makeblastdb -in reference/short-target.fa -dbtype nucl -out reference/short-target > logs/make-short-target.log 2>&1
python script/run-blast-short-unique.py \
    --prefix data/SRR30750800 --prefix data/SRR30750799 \
    --prefix data/SRR30750800.adapter --prefix data/SRR30750799.adapter \
    --workers "${BLAST_WORKERS:-16}" --chunk-size 5000 --max-target-seqs 100 \
    --db reference/short-target --metadata reference/short-target-metadata.tsv \
    --output-root data/blast-short-unique-target-v5 > logs/run-blast-short-unique-target.log 2>&1
python script/compare-short-unique.py \
    --metadata reference/short-target-metadata.tsv \
    --output-root data/blast-short-unique-target-v5 \
    --result-root result --result-prefix short-unique-target \
    --branches literal adapter > logs/compare-short-unique-target.log 2>&1
python script/summarize-mainline.py > logs/summarize-mainline.log 2>&1
python script/validate-results.py > logs/validate-results.log 2>&1
