#!/usr/bin/env python3
# Purpose: Verify and aggregate all completed preprocessing checkpoints independently of delayed temporary-file cleanup
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import csv
import json
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import POLICY, READS, SAMPLES, read, sha


def publish(path, text):
    # A unique temporary file avoids colliding with the active producer.
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as handle:
        handle.write(text)
        temporary = Path(handle.name)
    os.replace(temporary, path)


def main():
    samples = read(SAMPLES)
    states, pending = [], []
    for sample in samples:
        folder = READS / 'data/preprocess' / sample['run']
        state = json.loads((folder / 'complete.json').read_text())
        assert state['status'] == 'PASS' and state['run'] == sample['run']
        assert state['signature']['policy_sha256'] == sha(POLICY)
        assert sha(folder / 'f18.fastq') == state['output_sha256']
        assert (0 < state['processed_records'] <= state['collapsed_unique_records'] <=
                state['quality_pass_reads'] <= state['raw_reads_official_metadata'])
        states.append(state)
        pending.extend(str(folder / name) for name in state['temporary_files_removed'] if (folder / name).exists())
    assert len(states) == 8 and len({state['run'] for state in states}) == 8
    rows = [{key: value for key, value in state.items() if key not in {'signature', 'temporary_files_removed'}}
            for state in sorted(states, key=lambda state: state['run'])]
    target = READS / 'result/preprocessing-counts.tsv'
    with tempfile.NamedTemporaryFile(mode='w', dir=target.parent, delete=False) as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
        temporary = Path(handle.name)
    os.replace(temporary, target)
    receipt = {'status': 'PASS', 'runs': 8, 'input': 'original_FASTQ_not_archived_processed_reads',
               'all_processed_FASTQ_sha256_reverified': True,
               'cleanup_pending_paths_at_publication': pending,
               'cleanup_is_independent_of_preprocessing_scientific_completion': True}
    publish(READS / 'result/preprocessing-complete.json', json.dumps(receipt, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(receipt, ensure_ascii=False))


if __name__ == '__main__':
    main()
