#!/usr/bin/env python3
# Purpose: Catalogue all fixed-release Rfam family sequences and native source intervals without candidate filtering
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-27
"""Source intervals become genomic only after the independent molecular-origin join."""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import sqlite3
import tempfile

spec = importlib.util.spec_from_file_location('rfam_catalog_bundle_tools', Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)
MAIN = Path(__file__).resolve().parents[2]
REVISION = 'library-v2'


def native_category(source_type):
    """Use official family ontology tokens, retaining the complete type verbatim too."""
    tokens = {value.strip() for value in source_type.split(';') if value.strip()}
    for category in ('scaRNA', 'snoRNA', 'tRNA', 'rRNA', 'miRNA', 'snRNA', 'lncRNA', 'ribozyme', 'sRNA', 'antisense', 'CRISPR'):
        if category in tokens:
            return category
    return 'cis_regulatory_RNA' if 'Cis-reg' in tokens else 'other_Rfam_RNA'


def source_interval(header, length):
    identifier=header.split(maxsplit=1)[0] if header.split(maxsplit=1) else ''
    match = re.fullmatch(r'([^\s/]+)/([0-9]+)-([0-9]+)', identifier)
    if match is None:
        return '', None, None, '', 'source_header_has_no_exact_accession_interval'
    accession, first, last = match.groups()
    first, last = int(first), int(last)
    if min(first, last) < 1:
        return accession, None, None, '', 'source_interval_has_nonpositive_coordinates'
    start, end, strand = min(first, last)-1, max(first, last), '+' if first <= last else '-'
    return accession, start, end, strand, '' if end-start == length else 'source_interval_length_differs_from_full_rna_sequence'


def prepare(stage, sources):
    family_root = stage/'result/common/rfam/source-v1/family'
    family_report = json.loads((family_root/'complete.json').read_text())
    if builder.ensembl.digest(family_root/'metadata.sqlite') != family_report['sqlite_sha256']:
        raise ValueError('Rfam family ontology metadata changed')
    files = {}
    source_hashes = {}
    for identifier, row in sorted(sources.items()):
        if not re.fullmatch(r'rfam-RF[0-9]{5}', identifier):
            continue
        path, checksum = builder.ensembl.validated_source(identifier, stage, sources)
        files[identifier.removeprefix('rfam-')] = path
        source_hashes[identifier] = checksum
    with sqlite3.connect('file:'+str(family_root/'metadata.sqlite')+'?mode=ro', uri=True) as connection:
        families = {row[0]: row for row in connection.execute('SELECT rfam_acc,rfam_id,description,type FROM family')}
    selected_families = globals().get('SELECTED_FAMILIES')
    if selected_families is None:
        selected_families = set(families)
    if set(files) != set(selected_families) or not set(files) <= set(families):
        raise ValueError('Rfam family FASTA set differs from the selected complete-source family contract')
    family_config = json.loads((MAIN/'config/rfam-required-families.json').read_text())
    offsets = family_config['record_offsets']
    selection_path = MAIN/'config/rfam-required-families.json'
    identity = dict(release='15.1', family_metadata_sha256=family_report['sqlite_sha256'], sources=source_hashes,
                    selected_families=sorted(selected_families), family_selection_sha256=builder.ensembl.digest(selection_path),
                    preparation_script_sha256=builder.ensembl.digest(Path(__file__)))
    root = stage/'result/common/rfam'/REVISION
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete Rfam family catalog requires inspection')
        temporary = Path(tempfile.mkdtemp(prefix='family-library-', dir=root.parent))
        counts = Counter(); categories = Counter(); reasons = Counter(); family_counts = {}
        with sqlite3.connect(temporary/'library.sqlite') as connection:
            connection.execute('PRAGMA journal_mode=DELETE')
            connection.execute('CREATE TABLE family (accession TEXT PRIMARY KEY,name TEXT,description TEXT,source_type TEXT,rna_type TEXT)')
            connection.executemany('INSERT INTO family VALUES (?,?,?,?,?)', [(*row, native_category(row[3])) for row in families.values()])
            connection.execute('CREATE TABLE sequence (record_order INTEGER PRIMARY KEY,family_accession TEXT,source_reference_id TEXT,source_accession TEXT,source_start_0 INTEGER,source_end_exclusive INTEGER,source_strand TEXT,sequence TEXT,sequence_sha256 TEXT,sequence_length INTEGER,alignment_eligible INTEGER,source_interval_reason TEXT,sequence_reason TEXT,source_header TEXT)')
            insert = 'INSERT INTO sequence VALUES ('+','.join('?' for _ in range(14))+')'
            order = 0; batch = []
            for family, path in sorted(files.items()):
                family_counts[family] = 0
                source_family_index = 0
                for header, sequence in builder.ensembl.fasta(path, strict=False):
                    source_family_index += 1
                    order += 1
                    eligible = bool(sequence) and not re.search('[^ACGTNRYKMSWBDHV]', sequence)
                    sequence_reason = '' if eligible else 'source_sequence_contains_non_iupac_residues_or_is_empty'
                    accession, start, end, strand, interval_reason = source_interval(header, len(sequence))
                    if globals().get('SELECTED_ACCESSIONS') is not None and accession not in SELECTED_ACCESSIONS:
                        continue
                    source_order = int(offsets[family]) + source_family_index
                    checksum = hashlib.sha256(sequence.encode('ascii')).hexdigest()
                    identifier=header.split(maxsplit=1)[0] if header.split(maxsplit=1) else ''
                    batch.append((source_order, family, identifier, accession, start, end, strand, sequence, checksum, len(sequence), int(eligible), interval_reason, sequence_reason,header))
                    counts['source_records'] += 1; counts['alignment_eligible_records'] += bool(eligible)
                    family_counts[family] += 1; categories[native_category(families[family][3])] += 1
                    if interval_reason: reasons[interval_reason] += 1
                    if sequence_reason: reasons[sequence_reason] += 1
                    if len(batch) >= 10000:
                        connection.executemany(insert, batch); batch.clear()
                print(json.dumps(dict(family=family, records=family_counts[family], total_records=order)), flush=True)
            connection.executemany(insert, batch)
            connection.execute('CREATE INDEX source_accession_lookup ON sequence(source_accession)')
            connection.execute('CREATE INDEX family_lookup ON sequence(family_accession)')
            connection.execute('CREATE INDEX full_sequence_identity ON sequence(sequence_sha256)')
        (temporary/'family-counts.json').write_text(json.dumps(family_counts, indent=2)+'\n')
        report = dict(status='family_sequence_catalog_complete_pending_source_coordinate_join', identity=identity,preparation_revision=REVISION,
                      families=len(families), counts=dict(counts), type_counts=dict(categories), unresolved_source_reasons=dict(reasons),
                      coordinate_policy='Accession intervals are unclassified source intervals until exact molecular origin and assembly joins; no genome alignment',
                      artifacts=builder.artifacts(temporary), completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(report, indent=2)+'\n')
        temporary.rename(root)
        print(json.dumps({k: v for k, v in report.items() if k not in {'identity', 'artifacts'}}), flush=True)
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    sources = {row['id']: row for row in json.loads((MAIN/'config/rfam-sources.json').read_text())['sources']}
    prepare(Path(__file__).resolve().parents[1], sources)


if __name__ == '__main__':
    main()
