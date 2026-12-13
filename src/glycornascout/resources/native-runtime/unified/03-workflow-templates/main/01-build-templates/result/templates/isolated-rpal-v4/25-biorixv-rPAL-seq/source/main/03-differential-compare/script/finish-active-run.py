#!/usr/bin/env python3
# Purpose: Wait for this workspace's active library jobs and finish downstream reproduction
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import json
import logging
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / 'main/03-differential-compare/script'
RESULT = ROOT / 'main/03-differential-compare/result'
sys.path.insert(0, str(ROOT / 'main/02-align-quantify/script'))
from recovery_gates import recovery_gate
os.environ['PATH'] = '/mnt/raid/wutian/.conda/envs/glycorna/bin:' + os.environ['PATH']
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'


def run(name, command):
    logging.info('START %s', name)
    with (RESULT / f'{name}.log').open('w') as log:
        subprocess.run([str(x) for x in command], stdout=log, stderr=subprocess.STDOUT, check=True)
    logging.info('COMPLETE %s', name)


def main():
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    previous = None
    while True:
        libraries = len(list((ROOT / 'main/02-align-quantify/result').glob('*/complete.json')))
        pileups = len(list((ROOT / 'main/03-differential-compare/data/pileup').glob('*.complete.json')))
        repairs = recovery_gate(ROOT)
        current = (libraries, pileups, repairs['passed'], repairs['required'])
        if current != previous:
            logging.info('PROGRESS libraries=%d/244 pileups=%d/244 repairs=%d/%d', *current)
            previous = current
        if libraries == pileups == 244 and repairs['status'] == 'PASS':
            break
        time.sleep(900)
    run('aggregate-complete', ['python', SCRIPT / 'summarize-and-compare.py', '--aggregate-only'])
    run('raw-enrichment', ['Rscript', SCRIPT / 'run-enrichment.R', ROOT, 'raw', 'raw-reanalysis'])
    run('raw-variant-prepare', ['python', SCRIPT / 'prepare-variant-matrices.py', '--source', 'raw'])
    run('raw-variants', ['Rscript', SCRIPT / 'run-variants.R', ROOT, 'raw'])
    run('raw-sequence-context', ['python', SCRIPT / 'run-sequence-context.py', '--source', 'raw'])
    run('author-sequence-context', ['python', SCRIPT / 'run-sequence-context.py', '--source', 'author'])
    run('raw-clustering', ['Rscript', SCRIPT / 'run-clustering.R', ROOT, 'raw-reanalysis'])
    run('author-clustering', ['Rscript', SCRIPT / 'run-clustering.R', ROOT, 'author-paper-reanalysis'])
    run('final-comparison', ['python', SCRIPT / 'summarize-and-compare.py'])
    run('final-validation', ['python', SCRIPT / 'verify-completion.py'])
    run('capture-provenance', ['python', ROOT / 'main/01-preprocess/script/capture-provenance.py'])
    run('write-report', ['python', SCRIPT / 'write-report.py'])
    (RESULT / 'workflow-complete.json').write_text(json.dumps({'status': 'complete', 'libraries': libraries, 'pileups': pileups}, indent=2))
    logging.info('WORKFLOW COMPLETE')


if __name__ == '__main__':
    main()
