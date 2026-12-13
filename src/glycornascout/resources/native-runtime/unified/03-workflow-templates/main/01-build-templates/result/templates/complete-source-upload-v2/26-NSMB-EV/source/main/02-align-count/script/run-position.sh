#!/usr/bin/env bash
# Genome-position + raw RNAcentral annotation scheme.
#
# Each trimmed sample is mapped to GRCh38.p14 once with Bowtie2 (default
# end-to-end, one best alignment per read, no --no-unal so unmapped reads are
# retained).  count-reads-position.py assigns each alignment to one raw
# RNAcentral 28 feature by the priority stored in the feature BED.
# No XS/multi-mapping filter and no separate ncRNA sequence alignment.
#
# Usage:
#   run-position.sh [--jobs N] [--threads N] [--samples FILE]
#                   [--genome-index PREFIX] [--features BED]
#                   [--align-data DIR] [--count-dir DIR]
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$script_dir/../../../../.." && pwd)
stage_root=$(cd "$script_dir/../.." && pwd)

jobs=1
threads=32
samples_file="$stage_root/config/samples.tsv"
genome_index="${GENOME_INDEX:-$stage_root/02-align-count/data/reference/grch38-p14/grch38_p14}"
features="${FEATURES:-$stage_root/02-align-count/data/annotation-locus/features.raw.bed}"
align_data="$stage_root/02-align-count/data/position-locus"
count_out="$stage_root/02-align-count/result/position-locus"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --jobs) jobs=$2; shift 2 ;;
    --threads) threads=$2; shift 2 ;;
    --samples) samples_file=$2; shift 2 ;;
    --genome-index) genome_index=$2; shift 2 ;;
    --features) features=$2; shift 2 ;;
    --align-data) align_data=$2; shift 2 ;;
    --count-dir) count_out=$2; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

trim_out="$stage_root/01-preprocess/result/full"
mkdir -p "$align_data" "$count_out"

env_prefix="${CONDA_PREFIX:-}"
PYTHON="${PYTHON:-${env_prefix:+$env_prefix/bin/python}}"
PYTHON="${PYTHON:-python}"
BOWTIE2="${BOWTIE2:-${env_prefix:+$env_prefix/bin/bowtie2}}"
BOWTIE2="${BOWTIE2:-bowtie2}"

[[ -s "$features" ]] || { echo "missing raw annotation: $features" >&2; exit 1; }

process_sample() {
  local sample=$1 run=$2 structure=$3
  local trimmed="$trim_out/${sample}.trimmed.fastq.gz"
  local genome_sam="$align_data/${sample}.genome.sam"
  local counts="$count_out/${sample}.counts.tsv"
  local stats="$count_out/${sample}.count-stats.json"

  [[ -s "$trimmed" ]] || { echo "missing trimmed FASTQ: $trimmed" >&2; exit 1; }

  if [[ ! -s "$genome_sam" ]]; then
    "$BOWTIE2" -p "$threads" \
      -x "$genome_index" \
      -U "$trimmed" \
      -S "$genome_sam" \
      2> "$count_out/${sample}.genome.bowtie2.log"
  fi
  if [[ ! -s "$counts" ]]; then
    "$PYTHON" "$stage_root/02-align-count/script/count-reads-position.py" \
      --genome-sam "$genome_sam" \
      --features "$features" \
      --sample "$sample" \
      --min-mapq 0 \
      --strand-mode same \
      --out "$counts" --stats "$stats" > /dev/null
  fi
  rm -f "$genome_sam"
}
export -f process_sample
export repo_root stage_root trim_out align_data count_out features genome_index
export threads PYTHON BOWTIE2

tail -n +2 "$samples_file" | awk -F'\t' '{print $1"\t"$2"\t"$6}' |
  xargs -d '\n' -P "$jobs" -I{} bash -c '
    set -euo pipefail
    IFS=$'"'"'\t'"'"' read -r sample run structure <<< "{}"
    process_sample "$sample" "$run" "$structure"
  '

echo "genome-position counting done"
