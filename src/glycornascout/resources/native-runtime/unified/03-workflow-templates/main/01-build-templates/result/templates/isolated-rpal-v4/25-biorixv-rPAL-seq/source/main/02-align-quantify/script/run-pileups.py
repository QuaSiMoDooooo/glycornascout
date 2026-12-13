#!/usr/bin/env python3
# Purpose: Generate cpup per-base counts from completed rPAL-seq hard-assigned BAMs
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
import concurrent.futures
import gzip
import json
import logging
import os
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parents[3]
ALIGN = ROOT / 'main/02-align-quantify'
OUT = ROOT / 'main/03-differential-compare/data/pileup'
ENV = Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
CPUP = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/bin/rpal-cpup-source/cpup')


def process(sample):
    name = sample['library_name']
    target = OUT / f'{name}.cpup.tsv.gz'
    mark = OUT / f'{name}.complete.json'
    if mark.is_file():
        return json.loads(mark.read_text())
    part = target.with_suffix('.gz.partial')
    cmd = [str(ENV / 'samtools'), 'mpileup', '-d', '10000', '-Q', '10', '--reverse-del',
           '-f', str(ALIGN / 'data/reference' / f'ncrna_{sample["species"]}.fa'),
           str(ALIGN / 'result' / name / 'hard.coord.bam')]
    with (OUT / f'{name}.log').open('w') as log, part.open('wb') as output:
        log.write(json.dumps({'mpileup': cmd, 'cpup': str(CPUP)}) + '\n')
        log.flush()
        a = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log)
        b = subprocess.Popen([str(CPUP)], stdin=a.stdout, stdout=subprocess.PIPE, stderr=log)
        a.stdout.close()
        c = subprocess.Popen([str(ENV / 'pigz'), '-n', '-p', '1', '-c'], stdin=b.stdout, stdout=output, stderr=log)
        b.stdout.close()
        codes = [c.wait(), b.wait(), a.wait()]
    if any(codes):
        raise RuntimeError(f'{name}: mpileup/cpup pipeline failed {codes}')
    # Scan compressed result to validate schema, coordinates and CRC.
    n = 0
    with gzip.open(part, 'rt') as handle:
        header = next(handle).rstrip().split('\t')
        if header[:3] != ['chr', 'pos', 'ref_base']:
            raise ValueError(f'Unexpected cpup schema: {header}')
        for line in handle:
            fields = line.rstrip().split('\t')
            if len(fields) != 4 or int(fields[1]) < 1:
                raise ValueError(f'Invalid cpup row in {name}')
            counts = list(map(int, fields[3].split(',')))
            if len(counts) != 19 or min(counts) < 0:
                raise ValueError(f'Invalid cpup counts in {name}')
            n += 1
    part.replace(target)
    status = {'library': name, 'species': sample['species'], 'positions': n, 'bytes': target.stat().st_size, 'status': 'PASS'}
    mark.write_text(json.dumps(status, indent=2))
    logging.info('PILEUP %s positions=%d', name, n)
    return status


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--watch', action='store_true')
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    OUT.mkdir(parents=True, exist_ok=True)
    samples = json.loads((ROOT / 'main/config/samples.json').read_text())
    done = set()
    running = {}
    failures = []
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        while True:
            for sample in samples:
                name = sample['library_name']
                if name not in done and name not in running.values() and (ALIGN / 'result' / name / 'complete.json').is_file():
                    running[pool.submit(process, sample)] = name
            ready = [f for f in running if f.done()]
            for f in ready:
                name = running.pop(f)
                try:
                    f.result()
                except Exception as exc:
                    logging.exception('PILEUP FAILED %s', name)
                    failures.append({'library': name, 'error': str(exc)})
                done.add(name)
            if len(done) == len(samples) or (not args.watch and not running):
                break
            time.sleep(10)
    (OUT / 'failures.json').write_text(json.dumps(failures, indent=2))
    if failures:
        raise RuntimeError(f'{len(failures)} pileups failed')
    logging.info('Finished %d pileups', len(done))


if __name__ == '__main__':
    main()
