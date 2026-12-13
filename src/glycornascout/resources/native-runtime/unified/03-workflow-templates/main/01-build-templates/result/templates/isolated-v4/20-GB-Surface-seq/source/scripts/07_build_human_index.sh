#!/usr/bin/env bash
# Purpose: build STAR index for human GRCh38.p12 + GENCODE v29 (author count files used v29)
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

THREADS="${STAR_INDEX_THREADS:-48}"
OVERHANG="${HUMAN_SJDB_OVERHANG:-74}"   # 2x75 bp reads -> read length - 1
SAINDEX="${GENOME_SAINDEX_NBASES:-14}"

mkdir -p "$HUMAN_REF"
FASTA="$HUMAN_REF/GRCh38.p12.genome.fa"
GTF_GZ="$WORKDIR/reference/downloads/gencode.v29.chr_patch_hapl_scaff.annotation.gtf.gz"
GTF="$HUMAN_REF/gencode.v29.chr_patch_hapl_scaff.annotation.gtf"
INDEX="$HUMAN_REF/star_index_v29"

if [[ ! -s "$FASTA" ]]; then
  pigz -dc "$WORKDIR/reference/downloads/GRCh38.p12.genome.fa.gz" > "$FASTA"
fi
if [[ ! -s "$GTF" ]]; then
  pigz -dc "$GTF_GZ" > "$GTF"
fi
if [[ -s "$INDEX/SA" && -s "$INDEX/Genome" ]]; then
  echo "human STAR index already exists: $INDEX"
  exit 0
fi
mkdir -p "$INDEX"
"$STAR" --runMode genomeGenerate \
  --runThreadN "$THREADS" \
  --genomeDir "$INDEX" \
  --genomeFastaFiles "$FASTA" \
  --sjdbGTFfile "$GTF" \
  --sjdbOverhang "$OVERHANG" \
  --genomeSAindexNbases "$SAINDEX" \
  --outFileNamePrefix "$WORKDIR/logs/star_genomeGenerate_human."
