#!/usr/bin/env python3
# Purpose: Build an offline, versioned source-molecule catalog for complete Rfam libraries
# Created: 2026-11-06
# Creator: Quasimodo
# Last modified: 2026-11-06
"""Explicit preparation only: no requests are made by analysis workers.

Downloads the official Rfam 14.0 database dump and stores every source record in
an indexed SQLite table. No nucleotide sequence alignment is performed.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import logging
import re
from pathlib import Path
import sqlite3
import sys
import subprocess

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
BASE = 'https://ftp.ebi.ac.uk/pub/databases/Rfam/14.0/database_files/'


def sha256(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def download(url, path, workers=8):
    """Download independent HTTP ranges, atomically publishing complete bytes."""
    length = {'rfamseq.sql': 2157, 'rfamseq.txt.gz': 369409202}[path.name]
    workers = min(max(1, workers), max(1, length // (1024 * 1024)))
    chunk = (length + workers - 1) // workers
    def part(index):
        start, end = index * chunk, min(length, (index + 1) * chunk) - 1
        target = path.with_suffix(path.suffix + '.part' + str(index))
        if target.is_file() and target.stat().st_size == end - start + 1:
            return target
        completed = subprocess.run(['curl', '-sSfL', '--retry', '3', '--connect-timeout', '30', '--max-time', '900', '-r', f'{start}-{end}', url, '-o', str(target), '-w', '%{http_code}'], check=True, capture_output=True, text=True)
        if completed.stdout != '206' or target.stat().st_size != end - start + 1:
            raise ValueError('Incomplete or unhonored Rfam source download range')
        return target
    with ThreadPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(part, range(workers)))
    temporary = path.with_suffix(path.suffix + '.tmp')
    with temporary.open('wb') as handle:
        for part_path in parts:
            with part_path.open('rb') as source:
                while block := source.read(1024 * 1024):
                    handle.write(block)
    temporary.replace(path)
    for part_path in parts:
        part_path.unlink()


def build_catalog(source, destination):
    from glycoserver.rfam_coordinates import classify_molecule_type
    temporary = destination.with_suffix('.tmp')
    temporary.unlink(missing_ok=True)
    counts = {}
    total = 0
    unversioned = 0
    with sqlite3.connect(temporary) as db:
        db.execute('PRAGMA journal_mode=OFF')
        db.execute('CREATE TABLE sources (accession_version TEXT PRIMARY KEY, accession TEXT NOT NULL, version INTEGER NOT NULL, taxon_id INTEGER NOT NULL, molecule_type TEXT NOT NULL, source_length INTEGER NOT NULL, title TEXT NOT NULL, source_database TEXT NOT NULL) WITHOUT ROWID')
        batch = []
        with gzip.open(source, 'rt', encoding='utf-8') as handle:
            for number, line in enumerate(handle, 1):
                values = line.rstrip('\n').split('\t')
                if len(values) != 9:
                    raise ValueError(f'Rfam source dump line {number}: expected 9 columns')
                key, accession, version, taxid, molecule, length, description, previous, database = values
                versioned = re.search(r'\.\d+$', key) is not None
                if (versioned and key != accession + '.' + version) or (not versioned and version != '0') or int(length) < 0:
                    raise ValueError(f'Invalid accession/version/length at Rfam source line {number}')
                if not versioned:
                    unversioned += 1
                classify_molecule_type(molecule)
                batch.append((key, accession, int(version), int(taxid), molecule, int(length), description, database))
                counts[molecule] = counts.get(molecule, 0) + 1
                total += 1
                if len(batch) == 10000:
                    db.executemany('INSERT INTO sources VALUES (?,?,?,?,?,?,?,?)', batch)
                    batch = []
                if total % 1000000 == 0:
                    logging.info('Indexed %s Rfam source records', total)
        db.executemany('INSERT INTO sources VALUES (?,?,?,?,?,?,?,?)', batch)
        db.execute('CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL)')
        db.executemany('INSERT INTO metadata VALUES (?,?)', [('release', '14.0'), ('source_sha256', sha256(source)), ('record_count', str(total))])
        db.commit()
    temporary.replace(destination)
    return dict(record_count=total, molecule_types=counts, unversioned_source_ids=unversioned)


def verify_extra_sources(directory, spec, fetch=False):
    """Pin original records omitted by the release dump, with exact identity checks."""
    provenance = {}
    for accession, extra in spec.get('extra_source_records', {}).items():
        path = directory/Path(extra['path']).name
        if not path.is_file():
            if not fetch:
                raise ValueError('Missing direct Rfam source supplement: '+str(path))
            temporary = path.with_suffix(path.suffix+'.tmp')
            subprocess.run(['curl', '-sSfL', '--retry', '3', '--connect-timeout', '30', '--max-time', '120', extra['url'], '-o', str(temporary)], check=True)
            temporary.replace(path)
        if sha256(path) != extra['sha256']:
            raise ValueError('Direct Rfam source supplement checksum mismatch: '+accession)
        text = path.read_text()
        record = extra['record']
        if not re.search(r'^VERSION\s+'+re.escape(accession)+r'\s*$', text, re.M):
            raise ValueError('Direct Rfam supplement returned a different accession/version: '+accession)
        if not re.search(r'^LOCUS\s+\S+\s+'+str(record['source_length'])+r' bp\s+DNA\s', text, re.M) or '/mol_type="genomic DNA"' not in text:
            raise ValueError('Direct Rfam supplement molecule/length mismatch: '+accession)
        provenance[accession] = dict(url=extra['url'], sha256=extra['sha256'])
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=ROOT/'runtime/reference-sources/rfam/14.0')
    parser.add_argument('--download', action='store_true', help='Explicitly fetch missing official files')
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    args.directory.mkdir(parents=True, exist_ok=True)
    spec_path = ROOT/'glycoserver/rfam-supplements.json'
    spec = json.loads(spec_path.read_text())
    for name in ('rfamseq.sql', 'rfamseq.txt.gz'):
        path = args.directory/name
        if not path.is_file():
            if not args.download:
                parser.error(f'Missing {path}; supply --download to fetch official sources')
            logging.info('Downloading %s', name)
            download(BASE+name, path, args.workers)
        expected = spec['sources'][name]['sha256']
        actual = sha256(path)
        if not expected or actual != expected:
            raise ValueError('Pinned Rfam source checksum mismatch: '+name)
    supplemental_sources = verify_extra_sources(args.directory, spec, fetch=args.download)
    database = args.directory/'source-catalog.sqlite'
    report = build_catalog(args.directory/'rfamseq.txt.gz', database)
    report.update(schema_version=1, release='14.0', sources={name: dict(url=BASE+name, sha256=sha256(args.directory/name)) for name in ('rfamseq.sql', 'rfamseq.txt.gz')}, catalog_sha256=sha256(database), supplemental_sources=supplemental_sources)
    (args.directory/'source-catalog.manifest.json').write_text(json.dumps(report, indent=2)+'\n')
    logging.info('Prepared %s source records', report['record_count'])


if __name__ == '__main__':
    main()
