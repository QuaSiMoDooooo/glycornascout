#!/usr/bin/env bash
# Purpose: Reproduce and verify all 18 supplied GalNAz ONT libraries from immutable FASTQ
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-27
set -Eeuo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PROJECT="$(cd -- "$ROOT/../.." && pwd)"
RAW="$PROJECT/rawdata/newdata/25 NCB GalNAz-seq exosome ONT/SRA"
source /mnt/raid/wutian/miniconda3/etc/profile.d/conda.sh
conda activate glycorna
THREADS="${THREADS:-8}"
JOBS="${JOBS:-3}"
SALMON="${SALMON:-$PROJECT/bin/salmon-1.10.0-release/bin/salmon}"
[[ -x "$SALMON" ]] || { printf 'Missing Salmon executable: %s; see README installation notes.\n' "$SALMON" >&2; exit 2; }
python "$ROOT/main/01-input-audit/script/validate_fastq.py" \
  --fastq-dir "$RAW/fastq" --manifest "$RAW/PRJNA1132718_ENA_run_manifest.tsv" \
  --output "$ROOT/main/01-input-audit/result/input_fastq_audit.tsv"
GENOME="$ROOT/main/02-align-count/data/reference/GRCh38.primary_assembly.genome.fa.gz"
if [[ ! -s "$GENOME" ]]; then
  mkdir -p "$(dirname -- "$GENOME")"
  curl -fL --retry 4 -C - -o "$GENOME.part" \
    'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_43/GRCh38.primary_assembly.genome.fa.gz'
  printf '%s  %s\n' '13ad5c68bcd3e940c3cbcb050628b48e' "$GENOME.part" | md5sum -c -
  mv -- "$GENOME.part" "$GENOME"
fi
printf '%s  %s\n' '13ad5c68bcd3e940c3cbcb050628b48e' "$GENOME" | md5sum -c -
python "$ROOT/main/02-align-count/script/workflow.py" --steps all --threads "$THREADS" --jobs "$JOBS" --salmon "$SALMON"
python "$ROOT/main/02-align-count/script/workflow.py" --steps quant --salmon-mode default --threads "$THREADS" --jobs "$JOBS" --salmon "$SALMON"
python "$ROOT/main/02-align-count/script/summarize_salmon.py" \
  --samples "$ROOT/main/config/samples.tsv" --quant-dir "$ROOT/main/02-align-count/result/salmon_default" \
  --gtf "$RAW/reference/gencode.v43.annotation.gtf.gz" --output-dir "$ROOT/main/02-align-count/data/salmon_default"
for mode in ont default; do
  DATA="$ROOT/main/02-align-count/data"
  OUT="$ROOT/main/03-compare/result"
  if [[ "$mode" == default ]]; then DATA="$DATA/salmon_default"; OUT="$OUT/salmon_default"; fi
  Rscript "$ROOT/main/03-compare/script/run_edger.R" "$ROOT/main/config/samples.tsv" \
    "$DATA/transcript_numreads.tsv" "$DATA/gene_numreads.tsv" "$OUT"
done
python "$ROOT/main/03-compare/script/compare_author.py"
python "$ROOT/main/03-compare/script/verify_results.py"
python "$ROOT/main/03-compare/script/plot_sample_qc.py"
python "$ROOT/main/03-compare/script/report_rna_types.py"
python "$ROOT/main/03-compare/script/audit_final_artifacts.py"
