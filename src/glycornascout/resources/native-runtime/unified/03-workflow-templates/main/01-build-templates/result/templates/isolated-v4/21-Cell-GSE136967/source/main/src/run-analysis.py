#!/usr/bin/env python3
# Purpose: Execute the complete scoped RNA analysis with identification frozen before any historical comparison
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import argparse
import json
import logging
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from common import CALLS, COMPARE, CONFIG, POLICY, READS, REF, ROOT, save_json, sha


def execute(script, *arguments):
    logging.info('Executing %s %s', script.name, ' '.join(map(str, arguments)))
    subprocess.run([sys.executable, str(script), *map(str, arguments)], check=True)


def await_owned_process(pid, token, completion):
    proc = Path('/proc') / str(pid)
    if not proc.exists():
        raise RuntimeError('Cannot adopt missing process '+str(pid))
    command = (proc / 'cmdline').read_bytes().replace(b'\0', b' ').decode()
    assert token in command and 'process-reads.py' in command, command
    while proc.exists():
        status = (proc / 'stat').read_text().split()[2]
        if status == 'Z':
            break
        if completion.exists():
            break
        logging.info('Verified active %s process %s; waiting for %s', token, pid, completion.name)
        time.sleep(30)
    assert completion.exists() and json.loads(completion.read_text())['status'] == 'PASS', 'Process ended without success receipt'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--adopt-mapping-pid', type=int)
    args = parser.parse_args()
    receipt = COMPARE / 'result/analysis-complete.json'
    record = {'status': 'RUNNING', 'started_utc': datetime.now(timezone.utc).isoformat(),
              'policy_sha256': sha(POLICY), 'completed_operations': []}
    save_json(receipt, record)
    try:
        reference = REF / 'result/reference-complete.json'
        if not reference.exists():
            execute(REF / 'script/build-references.py', '--threads', CONFIG['threads_per_job'])
        assert json.loads(reference.read_text())['status'] == 'PASS'
        assert json.loads(reference.read_text())['policy_sha256'] == sha(POLICY)
        execute(CALLS / 'script/validate-identification.py', '--references-only')
        record['completed_operations'].append('references_built_and_independently_validated')
        if args.adopt_mapping_pid:
            await_owned_process(args.adopt_mapping_pid, '--mode map', READS / 'result/mapping-complete.json')
        else:
            execute(READS / 'script/process-reads.py', '--mode', 'all', '--jobs', CONFIG['jobs'], '--threads', CONFIG['threads_per_job'])
        record['completed_operations'].append('original_FASTQ_preprocessed_and_56_cascade_stages_run')
        execute(CALLS / 'script/identify-rna.py')
        execute(CALLS / 'script/validate-identification.py')
        record['completed_operations'].append('RNA_identification_independently_validated_and_frozen')
        execute(COMPARE / 'script/compare-results.py')
        execute(COMPARE / 'script/write-report.py')
        execute(COMPARE / 'script/audit-deliverables.py')
        record['completed_operations'].append('post_identification_comparison_report_and_deliverable_audit')
        record['status'] = 'PASS'
    except Exception as error:
        record['status'] = 'FAILED'
        record['error'] = str(error)
        raise
    finally:
        record['finished_utc'] = datetime.now(timezone.utc).isoformat()
        save_json(receipt, record)


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    main()
