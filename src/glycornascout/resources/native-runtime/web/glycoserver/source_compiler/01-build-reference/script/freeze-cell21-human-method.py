#!/usr/bin/env python3
# Purpose: Freeze the accepted human Cell21 method resources without copying reference sequences
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-14
"""The runtime compiler uses these fixed rules; it never reads the test reference."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import tempfile


RESOURCES = {
    'annotation-admission.tsv': 'sources/annotation-scope-audit.tsv',
    'repeat-segments.tsv': 'sources/repeat-segments.tsv',
    'trna-sequences.tsv': 'sources/trna-sequences.tsv',
    'reference-policy.json': 'reference-policy.json',
}


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def verify(reference):
    report = json.loads((reference / 'complete.json').read_text())
    artifacts = {row['path']: row for row in report['artifacts']}
    for relative in RESOURCES.values():
        row = artifacts[relative]
        path = reference / relative
        if sha(path) != row['sha256'] or path.stat().st_size != row['bytes']:
            raise ValueError('Accepted reference artifact changed: ' + relative)
    if report['identity']['revision'] != 'paperlike-unified-sources-v3':
        raise ValueError('Accepted reference revision differs')
    with (reference / 'sources/annotation-scope-audit.tsv').open(encoding='utf-8', newline='') as stream:
        admission = list(csv.DictReader(stream, delimiter='\t'))
    with (reference / 'sources/repeat-segments.tsv').open(encoding='utf-8', newline='') as stream:
        repeat = list(csv.DictReader(stream, delimiter='\t'))
    with (reference / 'sources/trna-sequences.tsv').open(encoding='utf-8', newline='') as stream:
        trna = list(csv.DictReader(stream, delimiter='\t'))
    if len(admission) != 8509 or len(repeat) != 19 or len(trna) != 354:
        raise ValueError('Accepted method-resource scope differs')
    if sum(int(row['spacer_before_length']) for row in repeat) != 393:
        raise ValueError('Accepted Repeat spacer differs')
    return report


def freeze(reference, destination):
    reference = Path(reference).resolve()
    destination = Path(destination).resolve()
    if destination.exists():
        raise FileExistsError('Refusing to overwrite method resources: ' + str(destination))
    report = verify(reference)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix='.cell21-human-', dir=destination.parent))
    try:
        files = {}
        for name, relative in RESOURCES.items():
            target = temporary / name
            shutil.copyfile(reference / relative, target)
            files[name] = dict(bytes=target.stat().st_size, sha256=sha(target), accepted_reference_path=relative)
        receipt = dict(
            status='fixed_method_resources_verified',
            reference_revision='paperlike-unified-sources-v3',
            reference_schema='cell21-paperlike-repeat-trna-v1',
            accepted_reference_manifest_sha256=sha(reference / 'complete.json'),
            accepted_reference_artifacts_verified=len(report['artifacts']),
            scientific_use='Fixed RNA admission, Repeat representatives/spacer and mature GtRNAdb/CCA rules for human Cell21 source compilation',
            files=files,
        )
        (temporary / 'complete.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
        temporary.replace(destination)
    except Exception:
        shutil.rmtree(temporary, ignore_errors=True)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--accepted-reference', type=Path, required=True)
    parser.add_argument('--destination', type=Path, required=True)
    args = parser.parse_args()
    freeze(args.accepted_reference, args.destination)


if __name__ == '__main__':
    main()
