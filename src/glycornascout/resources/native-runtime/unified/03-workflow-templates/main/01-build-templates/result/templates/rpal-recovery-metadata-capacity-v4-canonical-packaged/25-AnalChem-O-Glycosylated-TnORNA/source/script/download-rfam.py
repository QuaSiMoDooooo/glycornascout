#!/usr/bin/env python3
# Purpose: Retrieve every Rfam 14.0 full-family FASTA from the official index
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
import concurrent.futures
import gzip
import hashlib
import logging
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BASE = 'https://ftp.ebi.ac.uk/pub/databases/Rfam/14.0/fasta_files/'


def retrieve(name):
    dest = ROOT / 'reference' / 'rfam-full' / name
    if not dest.exists():
        partial = dest.with_suffix('.partial')
        subprocess.run(['curl', '-LsSf', '-C', '-', '--retry', '3', '--max-time', '1200', BASE + name,
                        '-o', str(partial)], check=True)
        with gzip.open(partial, 'rb') as handle:
            while handle.read(1024 * 1024):
                pass
        partial.rename(dest)
    return name, dest.stat().st_size, hashlib.sha256(dest.read_bytes()).hexdigest()


def main():
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    names = sorted(set(re.findall(r'href="(RF\d+\.fa\.gz)"',
                                 (ROOT / 'reference/Rfam-14.0-fasta-index.html').read_text())))
    if len(names) != 2791:
        raise ValueError(f'Unexpected Rfam family count: {len(names)}')
    (ROOT / 'reference/rfam-full').mkdir(exist_ok=True)
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
        futures = [pool.submit(retrieve, name) for name in names]
        for future in concurrent.futures.as_completed(futures):
            rows.append(future.result())
            if len(rows) % 100 == 0:
                logging.info('Validated %d/%d families', len(rows), len(names))
    with (ROOT / 'config/rfam-downloads.tsv').open('w') as out:
        out.write('file\tbytes\tsha256\turl\n')
        for name, size, digest in sorted(rows):
            out.write(f'{name}\t{size}\t{digest}\t{BASE}{name}\n')


if __name__ == '__main__':
    main()
