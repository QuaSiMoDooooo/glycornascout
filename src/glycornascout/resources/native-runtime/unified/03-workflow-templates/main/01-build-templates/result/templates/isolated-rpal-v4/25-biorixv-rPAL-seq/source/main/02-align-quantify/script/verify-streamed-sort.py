#!/usr/bin/env python3
# Purpose: Verify streamed GNU sort against existing real shards, counts and hard assignments
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import time

import pysam

ROOT = Path(__file__).resolve().parents[3]
ALIGN = ROOT / 'main/02-align-quantify'
DATA = ALIGN / 'data/streamed-sort-validation'
CACHE = ALIGN / 'data/cache-validation'
PYTHON = '/mnt/raid/wutian/.conda/envs/glycorna/bin/python'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bam_digest(path):
    digest = hashlib.sha256()
    count = 0
    with pysam.AlignmentFile(path, 'rb') as handle:
        for record in handle:
            digest.update(record.to_string().encode() + b'\n')
            count += 1
    return count, digest.hexdigest()


def main():
    candidate = DATA / 'umi-em-streamed-candidate.py'
    spec = importlib.util.spec_from_file_location('streamed_sort', candidate)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    large = []
    fixtures = json.loads((ROOT / 'main/config/streamed-sort-fixture.json').read_text())
    if len(fixtures) != 4:
        raise ValueError('Four preserved real-shard fixtures are required')
    for row in fixtures:
        number = row['shard']
        source = DATA / row['raw_path']
        if sha(source) != row['raw_sha256']:
            raise ValueError(f'Real-shard input has changed: {source}')
        expected_sha = row['reduced_sha256']
        target = DATA / f'large-shard.{number:03d}.reduced.tsv'
        module.external_sort_reduce(str(source), str(target), tmpdir=str(DATA))
        if sha(target) != expected_sha:
            raise ValueError(f'Real-shard reduction differs: {source}')
        large.append(dict(shard=number, raw_bytes=source.stat().st_size, reduced_bytes=target.stat().st_size,
                          reduced_sha256=expected_sha))
    prior = json.loads((ALIGN / 'result/cache-optimization-verification.json').read_text())['runs']['cached']
    baseline = CACHE / 'cached'
    if sha(baseline / 'counts.tsv') != prior['count_file_sha256']:
        raise ValueError('Cached baseline fixture has changed')
    baseline_count, baseline_digest = bam_digest(baseline / 'hard.bam')
    if baseline_digest != prior['hard_SAM_sha256']:
        raise ValueError('Cached baseline hard BAM has changed')
    folder = DATA / 'candidate'
    if folder.exists():
        shutil.rmtree(folder)
    state = folder / 'marker.state'
    state.mkdir(parents=True)
    raws = list((baseline / 'marker.state').glob('shard.*.raw.tsv'))
    if len(raws) != 64:
        raise ValueError('Incomplete real-prefix raw-shard fixture')
    for raw in raws:
        shutil.copyfile(raw, state / raw.name)
    command = [PYTHON, candidate, CACHE / 'real-prefix.qname.bam', '--phase', 'all',
               '--out-counts', folder / 'counts.tsv', '--tempdb', folder / 'marker',
               '--umi-from', 'qname', '--qname-umi-split', '_', '--umi-length', '12',
               '--weight-mode', 'AS', '--beta', '.1', '--gamma', '1', '--min-mapq', '0',
               '--max-iters', '30', '--tol', '.001', '--perread-delta-as', '2',
               '--perread-topk', '0', '--shards', '64', '--tmpdir', folder,
               '--out-bam', folder / 'hard.bam', '--assigned-mapq', '255', '--no-tags',
               '--assign-workers', '2', '--io-threads', '2']
    started = time.monotonic()
    with (folder / 'run.log').open('w') as log:
        subprocess.run([str(x) for x in command], stdout=log, stderr=subprocess.STDOUT, check=True)
    for raw in raws:
        reduced = raw.with_name(raw.name.replace('.raw.tsv', '.reduced.tsv'))
        if sha(state / reduced.name) != sha(reduced):
            raise ValueError(f'Real-prefix reduced shard differs: {reduced.name}')
    hard_count, hard_digest = bam_digest(folder / 'hard.bam')
    if sha(folder / 'counts.tsv') != prior['count_file_sha256']:
        raise ValueError('Real-prefix EM counts differ')
    if hard_count != baseline_count or hard_digest != baseline_digest:
        raise ValueError('Real-prefix hard SAM records differ')
    if list(DATA.rglob('*.sorted')):
        raise ValueError('A redundant sorted output file was created')
    report = dict(status='PASS', candidate_sha256=sha(candidate),
                  baseline_source_sha256=sha(DATA / 'umi-em-baseline.py'),
                  larger_real_shards=large, prefix=json.loads((CACHE / 'prefix.json').read_text()),
                  prefix_reduced_shards_byte_identical=64, counts_byte_identical=True,
                  hard_records=hard_count, hard_SAM_sha256=hard_digest,
                  all_hard_SAM_records_identical=True, sorted_intermediate_files=0,
                  seconds=time.monotonic() - started,
                  interpretation='Identical GNU sort keys and LC_ALL=C; only redundant sorted-file materialization removed.')
    (ALIGN / 'result/streamed-sort-verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
