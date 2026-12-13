#!/usr/bin/env bash
# Isolated final scheme: one Bowtie2 GRCh38.p14 alignment, raw RNAcentral 28
# positional annotation without piRNA, one feature per RNAcentral locus
# (no cluster merging), priority miRNA > rRNA > tRNA > snRNA > snoRNA.
#
# This entry point runs the whole project from raw FASTQ:
#   1. Cutadapt trimming (skipped if trimmed FASTQ already exists)
#   2. Positional annotation build (skipped if it already exists)
#   3. Feature -> author gene mapping (skipped if it already exists)
#   4. Genome alignment, counting, matrices, edgeR, author comparison,
#      author-effective library-size normalization and summary JSON.
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
project_root=$(cd "$script_dir/.." && pwd)
repo_root=$(cd "$script_dir/../../.." && pwd)
cd "$project_root"

env_prefix="${CONDA_PREFIX:-}"
PY="${PY:-${env_prefix:+$env_prefix/bin/python}}"
PY="${PY:-python}"
RSCRIPT="${RSCRIPT:-${env_prefix:+$env_prefix/bin/Rscript}}"
RSCRIPT="${RSCRIPT:-Rscript}"
BOWTIE2="${BOWTIE2:-${env_prefix:+$env_prefix/bin/bowtie2}}"
BOWTIE2="${BOWTIE2:-bowtie2}"
export PY RSCRIPT BOWTIE2
export PATH="${env_prefix:+$env_prefix/bin:}$PATH"

REFROOT="${REFROOT:-$repo_root/test/reference-rebuild/26 Nature VEGF/human-official}"
threads="${THREADS:-32}"
jobs="${JOBS:-6}"

trim_out=main/01-preprocess/result/full
annotation=main/02-align-count/data/annotation-locus
count_dir=main/02-align-count/result/position-locus
mkdir -p "$trim_out" "$annotation" "$count_dir"

# 1) Adapter trimming (parallel, one sample per worker).
mkdir -p "$trim_out"
export REPO_ROOT="$repo_root" TRIM_OUT="$trim_out" TRIM_THREADS="$threads"
tail -n +2 main/config/samples.tsv |
  awk -F'\t' '{print $1"\t"$7"\t"$6}' |
  xargs -d '\n' -P "$jobs" -I{} bash -c '
    set -euo pipefail
    IFS=$'"'"'\t'"'"' read -r sample fastq structure <<< "{}"
    if [[ ! -s "$TRIM_OUT/${sample}.trimmed.fastq.gz" ]]; then
      bash main/01-preprocess/script/trim.sh \
        "$REPO_ROOT/$fastq" "$sample" "$TRIM_OUT" "$TRIM_THREADS" "$structure" \
        > "$TRIM_OUT/${sample}.trim-summary.tsv"
    fi
  '

# 2) Positional annotation: no piRNA, no cluster merge.
if [[ ! -s "$annotation/features.raw.bed" ]]; then
  "$PY" main/02-align-count/script/build-raw-annotation.py \
    --bed "$REFROOT/main/01-download/data/raw/rnacentral-28.0/homo_sapiens.GRCh38.bed.gz" \
    --mirbase-tsv "$REFROOT/main/01-download/data/raw/rnacentral-28.0/mirbase.tsv" \
    --assembly-report "$repo_root/rawdata/GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_report.txt" \
    --outdir "$annotation" \
    --drop-classes piRNA --no-merge
fi

# 3) Independent locus -> author gene mapping (comparison only).
if [[ ! -s "$annotation/feature-author-map.raw.tsv" ]]; then
  "$PY" main/02-align-count/script/map-features-to-author.py \
    --author-gene-map main/config/author-gene-map.tsv \
    --ensembl-gtf "$repo_root/rawdata/reference-bundles/ensembl-113/Homo_sapiens.GRCh38.113.gtf.gz" \
    --assembly-report "$repo_root/rawdata/GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_report.txt" \
    --features "$annotation/features.raw.tsv" \
    --out "$annotation/feature-author-map.raw.tsv" \
    --summary "$annotation/feature-author-map-summary.raw.json"
fi

# 4) Alignment, counting, matrices, DE and author comparison.
bash main/02-align-count/script/run-position.sh \
  --jobs "$jobs" --threads "$threads" \
  --features "$annotation/features.raw.bed" \
  --align-data main/02-align-count/data/position-locus \
  --count-dir "$count_dir"

"$PY" main/02-align-count/script/summarize-qc.py \
  --samples main/config/samples.tsv \
  --expected main/config/expected_reads.tsv \
  --trim-dir "$trim_out" \
  --count-dir "$count_dir" \
  --out main/02-align-count/result/position-locus-qc-summary.tsv

"$PY" main/02-align-count/script/build-matrix.py \
  --samples main/config/samples.tsv \
  --counts-dir "$count_dir" \
  --features "$annotation/features.raw.tsv" \
  --out "$count_dir/count-matrix.tsv"

"$PY" main/02-align-count/script/build-gene-matrix.py \
  --samples main/config/samples.tsv \
  --counts-dir "$count_dir" \
  --feature-gene-map "$annotation/feature-gene-map.raw.tsv" \
  --feature-author-map "$annotation/feature-author-map.raw.tsv" \
  --out "$count_dir/gene-matrix.tsv" \
  --out-map "$count_dir/gene-key-map.tsv" \
  --out-author-shared "$count_dir/gene-matrix.author-shared.tsv"

for universe in full author-shared; do
  mkdir -p "main/03-differential-compare/result/position-locus-$universe"
  if [[ "$universe" == "author-shared" ]]; then
    matrix="$count_dir/gene-matrix.author-shared.tsv"
  else
    matrix="$count_dir/gene-matrix.tsv"
  fi
  "$RSCRIPT" main/03-differential-compare/script/fit-edger.R \
    "$matrix" main/config/samples.tsv \
    "main/03-differential-compare/result/position-locus-$universe"
done

for universe in full author-shared; do
  mkdir -p "main/03-differential-compare/result/position-locus-$universe/comparison"
  if [[ "$universe" == "author-shared" ]]; then
    matrix="$count_dir/gene-matrix.author-shared.tsv"
  else
    matrix="$count_dir/gene-matrix.tsv"
  fi
  "$PY" main/03-differential-compare/script/compare-author-rnacentral.py \
    --reproduced-gene-matrix "$matrix" \
    --reproduced-de "main/03-differential-compare/result/position-locus-$universe/edger-results.tsv" \
    --gene-key-map "$count_dir/gene-key-map.tsv" \
    --author-counts "$repo_root/rawdata/newdata/26 NSMB EV/GSE297960/GSE297960_raw_count_all.txt.gz" \
    --author-gene-map main/config/author-gene-map.tsv \
    --author-xlsx "$repo_root/rawdata/newdata/26 NSMB EV/supplementary/41594_2026_1897_MOESM9_ESM.xlsx" \
    --author-candidates "$repo_root/rawdata/newdata/26 NSMB EV/GSE297960/author_reported_glycoRNA_candidates.tsv" \
    --column-map main/config/author_column_map.tsv \
    --outdir "main/03-differential-compare/result/position-locus-$universe/comparison"
done

if [[ ! -s main/config/author-tmm-factors.tsv ]]; then
  "$RSCRIPT" main/03-differential-compare/script/make-author-tmm-factors.R \
    "$repo_root/rawdata/newdata/26 NSMB EV/GSE297960/GSE297960_raw_count_all.txt.gz" \
    main/config/author-tmm-factors.tsv
fi
"$PY" main/03-differential-compare/script/make-author-norm-factors.py \
  --author-tmm main/config/author-tmm-factors.tsv \
  --column-map main/config/author_column_map.tsv \
  --model-summary main/03-differential-compare/result/position-locus-author-shared/edger-model-summary.tsv \
  --out main/config/author-effective-norm-factors-scheme4-locus.tsv

mkdir -p main/03-differential-compare/result/position-locus-author-normalized-shared
"$RSCRIPT" main/03-differential-compare/script/fit-edger.R \
  "$count_dir/gene-matrix.author-shared.tsv" \
  main/config/samples.tsv \
  main/03-differential-compare/result/position-locus-author-normalized-shared \
  main/config/author-effective-norm-factors-scheme4-locus.tsv
mkdir -p main/03-differential-compare/result/position-locus-author-normalized-shared/comparison
"$PY" main/03-differential-compare/script/compare-author-rnacentral.py \
  --reproduced-gene-matrix "$count_dir/gene-matrix.author-shared.tsv" \
  --reproduced-de main/03-differential-compare/result/position-locus-author-normalized-shared/edger-results.tsv \
  --gene-key-map "$count_dir/gene-key-map.tsv" \
  --author-counts "$repo_root/rawdata/newdata/26 NSMB EV/GSE297960/GSE297960_raw_count_all.txt.gz" \
  --author-gene-map main/config/author-gene-map.tsv \
  --author-xlsx "$repo_root/rawdata/newdata/26 NSMB EV/supplementary/41594_2026_1897_MOESM9_ESM.xlsx" \
  --author-candidates "$repo_root/rawdata/newdata/26 NSMB EV/GSE297960/author_reported_glycoRNA_candidates.tsv" \
  --column-map main/config/author_column_map.tsv \
  --outdir main/03-differential-compare/result/position-locus-author-normalized-shared/comparison

"$PY" main/03-differential-compare/script/summarize-reproduction.py \
  --project-root . \
  --qc main/02-align-count/result/position-locus-qc-summary.tsv \
  --result-prefix position-locus- \
  --out main/03-differential-compare/result/position-locus-reproduction-summary.json

echo "isolated final scheme done"
