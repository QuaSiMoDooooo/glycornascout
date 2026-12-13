#!/usr/bin/env python3
# Purpose: Quantify known human miRNAs with miRDeep2 in both preprocessing branches
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-29
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def run(job):
    run_id, branch, tag = job
    directory = ROOT / 'result/mirdeep' / branch / run_id
    directory.mkdir(parents=True, exist_ok=True)
    prefix = run_id + ('.adapter' if branch == 'adapter' else '')
    weights = ROOT / 'data' / (prefix + '.weights.tsv')
    config = json.loads((ROOT / 'config/mirna-reference.json').read_text())
    reference = json.loads((ROOT / 'reference/mirna-reference-manifest.json').read_text())
    if config['release'] != reference['release'] or config['sources'] != reference['source_files']:
        raise RuntimeError('miRNA reference configuration changed; run prepare-mirna-reference.py')
    fingerprint = {'mirbase_release': config['release']}
    for kind in ('mature', 'hairpin'):
        with (ROOT / f'reference/hsa-{kind}.fa').open('rb') as handle:
            fingerprint[f'{kind}_sha256'] = hashlib.file_digest(handle, 'sha256').hexdigest()
        if fingerprint[f'{kind}_sha256'] != reference['human_files'][kind]['sha256']:
            raise RuntimeError(f'Human {kind} reference changed; run prepare-mirna-reference.py')
    with weights.open('rb') as handle:
        fingerprint['weights_sha256'] = hashlib.file_digest(handle, 'sha256').hexdigest()
    success = directory / 'success.json'
    expected = directory / 'miRNAs_expressed_all_samples_reproduce.csv'
    if success.exists():
        previous = json.loads(success.read_text())
        if previous.get('input_fingerprint') != fingerprint:
            raise RuntimeError(f'Reference/input changed; archive the previous run directory: {directory}')
        if not expected.exists() or expected.stat().st_size == 0:
            raise RuntimeError(f'Completed run output missing: {expected}')
        return
    with weights.open() as inp, (directory / 'reads.fa').open('w') as out:
        for i, row in enumerate(csv.DictReader(inp, delimiter='\t')):
            out.write(f'>{tag}_{i}_x{row["count"]}\n{row["sequence"]}\n')
    for kind in ['mature', 'hairpin']:
        link = directory / f'{kind}.fa'
        if not link.exists():
            link.symlink_to(ROOT / f'reference/hsa-{kind}.fa')
    cmd = ['quantifier.pl', '-p', 'hairpin.fa', '-m', 'mature.fa', '-r', 'reads.fa',
           '-t', 'hsa', '-y', 'reproduce', '-j', '-T', '8']
    with (directory / 'quantifier.log').open('w') as out:
        subprocess.run(cmd, cwd=directory, stdout=out, stderr=subprocess.STDOUT, check=True)
    if not expected.exists() or expected.stat().st_size == 0:
        raise RuntimeError(f'miRDeep2 output missing: {directory}')
    success.write_text(json.dumps(dict(command=cmd, output=str(expected),
                                      input_fingerprint=fingerprint), indent=2) + '\n')


def main():
    jobs = [(run_id, branch, tag) for run_id, tag in [('SRR30750800', 'cao'), ('SRR30750799', 'pco')]
            for branch in ['literal', 'adapter']]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(run, jobs))


if __name__ == '__main__':
    main()
