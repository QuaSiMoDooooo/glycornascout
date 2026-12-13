#!/usr/bin/env bash
# Purpose: Build independent ncRNA/mm10 Bowtie2 indexes and GENCODE M21 STAR/RSEM
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
set -Eeuo pipefail
cd "$(dirname "$0")/.."
export PATH=/mnt/raid/wutian/.conda/envs/glycorna/bin:$PATH
python script/prepare-reference.py
bowtie2-build --threads 16 reference/rnacentral20-mouse-50flank-45s.fa reference/ncrna > logs/build-ncrna.log 2>&1 &
a=$!
bowtie2-build --threads 24 reference/mm10.fa reference/mm10 > logs/build-mm10.log 2>&1 &
b=$!
if [[ ! -s reference/gencode.vM21.primary_assembly.annotation.gtf.gz ]]; then
 curl -fL --retry 3 --connect-timeout 30 https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M21/gencode.vM21.primary_assembly.annotation.gtf.gz -o reference/gencode.vM21.primary_assembly.annotation.gtf.gz
fi
gzip -dc reference/gencode.vM21.primary_assembly.annotation.gtf.gz > reference/gencode.vM21.primary_assembly.annotation.gtf
rsem-prepare-reference --gtf reference/gencode.vM21.primary_assembly.annotation.gtf --star --star-path /mnt/raid/wutian/.conda/envs/glycorna/bin -p 24 reference/mm10.fa reference/rsem-mm10-m21 > logs/build-rsem-star.log 2>&1
wait "$a"
wait "$b"
printf 'all references complete
'
