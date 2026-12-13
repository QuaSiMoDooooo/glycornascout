#!/usr/bin/env python3
# Purpose: Record SHA256 for final task sources, reports, and generated analysis outputs
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    output = ROOT / 'results/output-manifest.tsv'
    paths = [ROOT / 'README.md', ROOT / '.gitignore']
    for folder in ['config', 'scripts', 'results']:
        paths.extend(p for p in (ROOT / folder).rglob('*')
                     if p.is_file() and '__pycache__' not in p.parts
                     and p != output)
    paths.extend(p for p in (ROOT / 'docs').glob('*.md'))
    with output.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=['path', 'bytes', 'sha256'], delimiter='\t')
        writer.writeheader()
        for path in sorted(set(paths)):
            digest = hashlib.sha256()
            with path.open('rb') as source:
                for block in iter(lambda: source.read(8 * 1024 * 1024), b''):
                    digest.update(block)
            writer.writerow({'path': str(path.relative_to(ROOT)),
                             'bytes': path.stat().st_size, 'sha256': digest.hexdigest()})
    print('Wrote', output)


if __name__ == '__main__':
    main()
