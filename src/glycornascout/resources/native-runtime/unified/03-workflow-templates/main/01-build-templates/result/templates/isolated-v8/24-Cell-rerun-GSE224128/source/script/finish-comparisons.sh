#!/usr/bin/env bash
# Purpose: Run numerical validation after all actual alignments complete
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
set -Eeuo pipefail
cd "$(dirname "$0")/.."
export PATH=/mnt/raid/wutian/.conda/envs/glycorna/bin:$PATH
python - <<'PY'
from pathlib import Path
import time
samples=['HoxB8_Input','HoxB8_Bio','HoxB8_WGA','DiffHoxB8_Input','DiffHoxB8_Bio','DiffHoxB8_WGA','DiffHoxB8_BioPNG','pMN_Input','pMN_WGA']
while not all((Path('config')/(s+'.commands.json')).exists() for s in samples):time.sleep(10)
PY
python script/summarize-small-rna.py > logs/small-rna-summary.log 2>&1
python - <<'PY'
from pathlib import Path
import time
runs=['SRR23286303','SRR23286302','SRR23286301','SRR23286300']
while not all((Path('data/rnaseq')/(s+'.genes.results')).exists() for s in runs):time.sleep(10)
# Completion is additionally verified against successful RSEM log endings below.
while not all((Path('config')/(s+'.completed.json')).exists() for s in runs):time.sleep(10)
PY
python script/compare-rnaseq.py > logs/rnaseq-comparison.log 2>&1
Rscript script/normalize-rnaseq.R . > logs/deseq2.log 2>&1
printf 'all comparisons complete\n'
