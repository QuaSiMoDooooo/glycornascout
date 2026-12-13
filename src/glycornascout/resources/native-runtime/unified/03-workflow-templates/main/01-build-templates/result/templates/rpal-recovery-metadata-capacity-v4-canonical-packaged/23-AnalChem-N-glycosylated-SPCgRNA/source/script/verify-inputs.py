#!/usr/bin/env python3
# Purpose: Verify immutable N inputs and O reference copies before the primary workflow
# Created: 2026-10-29
# Creator: Quasimodo
# Last modified: 2026-10-29
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]


def main():
    checked = {}
    for name, base in [('input-checksums.tsv', PROJECT), ('reference-copy-checksums.tsv', ROOT)]:
        with (ROOT / 'config' / name).open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        for row in rows:
            path = base / row['path']
            if path.stat().st_size != int(row['bytes']):
                raise ValueError(f'Input size mismatch: {path}')
            with path.open('rb') as handle:
                digest = hashlib.file_digest(handle, 'sha256').hexdigest()
            if digest != row['sha256']:
                raise ValueError(f'Input checksum mismatch: {path}')
        checked[name] = len(rows)
    assert checked == {'input-checksums.tsv': 8, 'reference-copy-checksums.tsv': 4}
    (ROOT / 'result/input-validation.json').write_text(json.dumps({'status': 'PASS', 'checked': checked}, indent=2) + '\n')
    print('Input and reference verification: PASS')


if __name__ == '__main__':
    main()
