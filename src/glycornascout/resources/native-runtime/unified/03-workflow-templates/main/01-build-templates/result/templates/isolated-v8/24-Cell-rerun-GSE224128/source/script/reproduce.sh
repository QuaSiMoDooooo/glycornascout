#!/usr/bin/env bash
# Purpose: Execute the complete GSE224128 rerun and comparison in one command
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
set -Eeuo pipefail
cd "$(dirname "$0")/.."
export PATH=/mnt/raid/wutian/.conda/envs/glycorna/bin:$PATH
mkdir -p config docs reference data result figure logs
if [[ "$#" -eq 0 ]] || [[ "$1" != "--compare-only" ]]; then
    g++ -O3 -std=c++17 script/collapse-fastq.cpp -lz -o data/collapse-fastq
    python script/audit-inputs.py > logs/input-audit.log 2>&1
    python script/test-trimming.py > logs/trimming-test.log 2>&1
    python script/test-statistics.py > logs/statistics-test.log 2>&1
    python script/preprocess.py > logs/preprocess.log 2>&1
    bash script/prepare-reference.sh > logs/reference.log 2>&1
    python script/audit-provenance.py > logs/provenance.log 2>&1
    python script/align-small-rna.py > logs/small-rna.log 2>&1 &
    small_pid=$!
    python script/rerun-rnaseq-ucsc.py > logs/rnaseq-ucsc.log 2>&1 &
    rna_pid=$!
    python script/paper-grcm39.py > logs/paper-grcm39.log 2>&1 &
    grcm39_pid=$!
    wait "$small_pid"
    wait "$rna_pid"
fi
python script/summarize-small-rna.py > logs/small-rna-summary.log 2>&1
python script/diagnose-small-rna.py > logs/small-rna-diagnosis.log 2>&1
python script/compare-rnaseq.py > logs/rnaseq-comparison.log 2>&1
Rscript script/normalize-rnaseq.R . > logs/deseq2.log 2>&1
if [[ "$#" -eq 0 ]] || [[ "$1" != "--compare-only" ]]; then wait "$grcm39_pid"; fi
python script/compare-grcm39.py > logs/grcm39-comparison.log 2>&1
python script/audit-provenance.py > logs/provenance.log 2>&1
python script/write-report.py
python script/validate-delivery.py > logs/delivery-validation.log 2>&1
