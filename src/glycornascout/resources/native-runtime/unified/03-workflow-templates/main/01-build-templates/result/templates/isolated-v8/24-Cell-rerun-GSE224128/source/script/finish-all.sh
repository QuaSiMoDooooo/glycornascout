#!/usr/bin/env bash
# Purpose: Finalize both reference-build branches and generate the complete report
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
set -Eeuo pipefail
cd "$(dirname "$0")/.."
export PATH=/mnt/raid/wutian/.conda/envs/glycorna/bin:$PATH
python - <<'PY'
from pathlib import Path
import time
runs=['SRR23286303','SRR23286302','SRR23286301','SRR23286300']
while not all((Path('config')/(s+'.ucsc-completed.json')).exists() for s in runs):time.sleep(10)
while not Path('result/small-rna-summary.json').exists():time.sleep(10)
PY
python script/compare-rnaseq.py > logs/rnaseq-comparison.log 2>&1
Rscript script/normalize-rnaseq.R . > logs/deseq2.log 2>&1
python - <<'PY'
from pathlib import Path
import time
while not Path('result/grcm39-deseq2-results.tsv').exists():time.sleep(10)
PY
python script/compare-grcm39.py > logs/grcm39-comparison.log 2>&1
python script/write-report.py
python script/validate-delivery.py > logs/delivery-validation.log 2>&1
printf 'all results and validation complete\n'
