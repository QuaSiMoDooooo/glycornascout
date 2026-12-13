#!/usr/bin/env bash
# Purpose: verify FASTQ byte size, ENA MD5 and gzip integrity against the run manifest
# Usage: 02_validate_fastq.sh [SRR ...]   (default: all runs in manifest)
# Created: 2026-10-28
set -Eeuo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"

MANIFEST="$WORKDIR/metadata/input_manifest.tsv"
OUT="$WORKDIR/results/qc/fastq_validation.tsv"
mkdir -p "$(dirname "$OUT")"
printf 'run_accession\tfastq_file\texpected_bytes\tobserved_bytes\tmd5_expected\tmd5_observed\tsize_ok\tmd5_ok\tgzip_ok\n' > "$OUT"

requested=("$@")
while IFS=$'\t' read -r geo sample subseries experiment run layout instrument filename bytes md5 url; do
  [[ "$run" == "run_accession" ]] && continue
  if ((${#requested[@]})) && [[ ! " ${requested[*]} " =~ " $run " ]]; then
    continue
  fi
  fastq="$GSE/$filename"
  if [[ ! -s "$fastq" ]]; then
    printf '%s\t%s\t%s\tNA\t%s\tNA\tNA\tNA\tNA\n' "$run" "$filename" "$bytes" "$md5" >> "$OUT"
    continue
  fi
  observed_bytes=$(stat -c %s "$fastq")
  size_ok=$([[ "$observed_bytes" == "$bytes" ]] && echo TRUE || echo FALSE)
  md5_obs=$(md5sum "$fastq" | cut -d' ' -f1)
  md5_ok=$([[ "$md5_obs" == "$md5" ]] && echo TRUE || echo FALSE)
  if gzip -t "$fastq" 2>/dev/null; then gz_ok=TRUE; else gz_ok=FALSE; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$run" "$filename" "$bytes" "$observed_bytes" "$md5" "$md5_obs" "$size_ok" "$md5_ok" "$gz_ok" >> "$OUT"
  echo "checked $run ($filename): size=$size_ok md5=$md5_ok gzip=$gz_ok"
done < "$MANIFEST"
