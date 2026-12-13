#!/usr/bin/env bash
# Purpose: Reproduce all GSE308686 rPAL-seq libraries and generate the comparison report
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-26
set -Eeuo pipefail
# All descendants inherit the shared-server scheduling priorities.
renice 19 -p "$$" >/dev/null
ionice -c 3 -p "$$"
ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
export PATH="/mnt/raid/wutian/.conda/envs/glycorna/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
S="$ROOT/main/03-differential-compare/script"
python "$ROOT/main/02-align-quantify/script/verify-umi-cases.py"
python "$ROOT/main/02-align-quantify/script/verify-checkpoint-recovery.py"
python "$ROOT/main/01-preprocess/script/verify-inputs.py"
python "$ROOT/main/02-align-quantify/script/run-libraries.py" --workers 2 --threads 4
python "$ROOT/main/02-align-quantify/script/diagnose-run-dedup.py" --library VA3h
python "$ROOT/main/02-align-quantify/script/run-pileups.py" --workers 1
python "$S/summarize-and-compare.py" --aggregate-only
Rscript "$S/run-enrichment.R" "$ROOT" raw raw-reanalysis
Rscript "$S/run-enrichment.R" "$ROOT" author author-paper-reanalysis
python "$S/prepare-variant-matrices.py" --source raw
python "$S/prepare-variant-matrices.py" --source author
Rscript "$S/run-variants.R" "$ROOT" raw
Rscript "$S/run-variants.R" "$ROOT" author
python "$S/run-sequence-context.py" --source raw
python "$S/run-sequence-context.py" --source author
Rscript "$S/run-clustering.R" "$ROOT" raw-reanalysis
Rscript "$S/run-clustering.R" "$ROOT" author-paper-reanalysis
python "$S/summarize-and-compare.py"
python "$S/verify-completion.py"
python "$ROOT/main/01-preprocess/script/capture-provenance.py"
python "$S/write-report.py"
