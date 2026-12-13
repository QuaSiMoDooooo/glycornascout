#!/usr/bin/env python3
# Purpose: Independently verify all raw FASTQ SHA-256 hashes against the archive manifest
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
RAW = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq')


def verify(row):
    path = RAW / 'FASTQ' / row['filename']
    hasher = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b''):
            hasher.update(chunk)
    size = path.stat().st_size
    digest = hasher.hexdigest()
    valid = size == int(row['actual_bytes']) and digest == row['sha256']
    return {'run': row['run_accession'], 'bytes': size, 'sha256': digest,
            'archive_method': row['validation_method'], 'status': 'PASS' if valid else 'FAIL'}


def main():
    with (ROOT / 'main/config/GSE308686_fastq_validation.tsv').open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        results = list(pool.map(verify, rows))
    output = ROOT / 'main/01-preprocess/result/input-sha256-verification.tsv'
    with output.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(results)
    summary = {'runs': len(results), 'passed': sum(r['status'] == 'PASS' for r in results),
               'bytes': sum(r['bytes'] for r in results)}
    (output.parent / 'input-verification.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary), flush=True)
    if summary['passed'] != 624 or summary['runs'] != 624:
        raise RuntimeError('FASTQ archive integrity verification failed')


if __name__ == '__main__':
    main()
