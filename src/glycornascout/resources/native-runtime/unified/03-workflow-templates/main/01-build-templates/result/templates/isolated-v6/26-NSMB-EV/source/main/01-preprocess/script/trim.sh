#!/usr/bin/env bash
# Trim the small-RNA adapter from one single-end FASTQ.
#
# Two library structures occur in GSE297960:
#
#   linker   (input libraries)
#     5'-[insert]-AACTGTAGGCACCATCAAT-[12N UMI]-AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3'
#     Trim at the 19-nt AACTGTAGGCACCATCAAT element.  Trimming only
#     CTGTAGGCACCATCAAT leaves an adapter-derived A on 98% of inserts and
#     collapses the genome mapping rate from 95% to 57%.
#
#   illumina (enriched libraries)
#     5'-[insert]-AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC-[index]-3'
#     No linker is present; trim at the Illumina 3' adapter directly.
#
# Usage:
#   trim.sh <input.fastq.gz> <sample> <outdir> [threads] [linker|illumina]
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "usage: $0 <input.fastq.gz> <sample> <outdir> [threads] [linker|illumina]" >&2
  exit 2
fi

input=$1
sample=$2
outdir=$3
threads=${4:-8}
structure=${5:-linker}

case "$structure" in
  linker) adapter=AACTGTAGGCACCATCAAT ;;
  illumina) adapter=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC ;;
  *) echo "unknown library structure: $structure" >&2; exit 2 ;;
esac

mkdir -p "$outdir"
out_fastq="$outdir/${sample}.trimmed.fastq.gz"

cutadapt \
  -j "$threads" \
  -a "$adapter" \
  -O 8 \
  -m 15 \
  --discard-untrimmed \
  --json "$outdir/${sample}.cutadapt.json" \
  -o "$out_fastq" \
  "$input" \
  > "$outdir/${sample}.cutadapt.log" 2>&1

printf '%s\t%s\t%s\t%s\n' "$sample" "$input" "$out_fastq" "$structure"
