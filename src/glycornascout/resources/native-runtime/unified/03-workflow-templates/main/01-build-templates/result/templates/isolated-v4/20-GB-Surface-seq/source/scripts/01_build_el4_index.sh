#!/usr/bin/env bash
# Purpose: build a fresh STAR index for mouse mm10 + GENCODE vM24 (paper: STAR v2.7.3a)
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

THREADS="${STAR_INDEX_THREADS:-64}"
OVERHANG="${SJDB_OVERHANG:-99}"   # 100-bp single-end reads -> read length - 1
SAINDEX="${GENOME_SAINDEX_NBASES:-14}"

mkdir -p "$EL4_REF"
ln -sfn "$EL4_FASTA" "$EL4_REF/mm10.fa"
ln -sfn "$EL4_GTF" "$EL4_REF/gencode.vM24.annotation.gtf"

if [[ -s "$EL4_INDEX/SA" && -s "$EL4_INDEX/Genome" ]]; then
  echo "STAR index already exists: $EL4_INDEX"
  exit 0
fi
if [[ ! -s "$EL4_FASTA" || ! -s "$EL4_GTF" ]]; then
  echo "missing reference FASTA or GTF" >&2
  exit 2
fi

mkdir -p "$EL4_INDEX"
"$STAR" --runMode genomeGenerate \
  --runThreadN "$THREADS" \
  --genomeDir "$EL4_INDEX" \
  --genomeFastaFiles "$EL4_REF/mm10.fa" \
  --sjdbGTFfile "$EL4_REF/gencode.vM24.annotation.gtf" \
  --sjdbOverhang "$OVERHANG" \
  --genomeSAindexNbases "$SAINDEX" \
  --outFileNamePrefix "$WORKDIR/logs/star_genomeGenerate_el4."
