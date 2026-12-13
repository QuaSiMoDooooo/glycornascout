#!/usr/bin/env python3
# Purpose: Compare cached and baseline EM/hard-BAM implementations on complete real QNAME groups
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import hashlib
import json
from pathlib import Path
import subprocess
import shutil
import time
import pysam

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / 'main/02-align-quantify/data/cache-validation'
PYTHON = '/mnt/raid/wutian/.conda/envs/glycorna/bin/python'


def record_digest(path):
    digest = hashlib.sha256()
    count = 0
    with pysam.AlignmentFile(str(path), 'rb') as handle:
        for record in handle:
            digest.update(record.to_string().encode() + b'\n')
            count += 1
    return count, digest.hexdigest()


def main():
    prefix = DATA / 'real-prefix.qname.bam'
    if not prefix.is_file() or not (DATA / 'prefix.json').is_file():
        raise FileNotFoundError('A complete prefix fixture must be prepared first')
    runs = {}
    for name, script in [('baseline', 'umi-em-before-cache.py'), ('cached', 'umi-em-cached-candidate.py')]:
        folder = DATA / name
        if folder.exists():
            shutil.rmtree(folder)
        folder.mkdir(exist_ok=True)
        command = [PYTHON, DATA / script, prefix, '--phase', 'all', '--out-counts', folder / 'counts.tsv',
                   '--tempdb', folder / 'marker', '--umi-from', 'qname', '--qname-umi-split', '_',
                   '--umi-length', '12', '--weight-mode', 'AS', '--beta', '.1', '--gamma', '1',
                   '--min-mapq', '0', '--max-iters', '30', '--tol', '.001', '--perread-delta-as', '2',
                   '--perread-topk', '0', '--shards', '64', '--tmpdir', folder,
                   '--out-bam', folder / 'hard.bam', '--assigned-mapq', '255', '--no-tags',
                   '--assign-workers', '2', '--io-threads', '2']
        started = time.monotonic()
        with (folder / 'run.log').open('w') as log:
            subprocess.run([str(x) for x in command], stdout=log, stderr=subprocess.STDOUT, check=True)
        count, digest = record_digest(folder / 'hard.bam')
        runs[name] = dict(seconds=time.monotonic() - started, hard_records=count, hard_SAM_sha256=digest,
                          count_file_sha256=hashlib.sha256((folder / 'counts.tsv').read_bytes()).hexdigest())
    if runs['baseline']['count_file_sha256'] != runs['cached']['count_file_sha256']:
        raise ValueError('Candidate count output differs')
    if runs['baseline']['hard_SAM_sha256'] != runs['cached']['hard_SAM_sha256']:
        raise ValueError('Candidate hard BAM records differ')
    reduced = []
    for base in (DATA / 'baseline/marker.state').glob('shard.*.reduced.tsv'):
        candidate = DATA / 'cached/marker.state' / base.name
        if base.read_bytes() != candidate.read_bytes():
            raise ValueError(f'Reduced shard differs: {base.name}')
        reduced.append(base.name)
    report = dict(status='PASS', fixture=json.loads((DATA / 'prefix.json').read_text()), runs=runs,
                  counts_byte_identical=True, all_hard_SAM_records_identical=True, reduced_shards_identical=len(reduced))
    (ROOT / 'main/02-align-quantify/result/cache-optimization-verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
