#!/usr/bin/env python3
# Purpose: Join every Rfam family record to fixed-release molecular origin, taxonomy and directly declared assemblies
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Preserve accession coordinates; neither infer chromosome names nor align RNAs."""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack, closing
from datetime import datetime, timezone
import fcntl
import importlib.util
import json
from pathlib import Path
import re
import sqlite3
import tempfile

_spec = importlib.util.spec_from_file_location('rfam_origin_library', Path(__file__).with_name('prepare-rfam-library.py'))
library = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(library)
builder = library.builder
REVISION = 'direct-origin-v1'
RNA_TYPES = {'mrna', 'trna', 'rrna', 'snrna', 'scrna', 'snorna', 'ncrna', 'transcribed rna',
             'precursor rna', 'other rna', 'cdna', 'antisense_rna', 'ribozyme',
             'viral crna', 'unassigned rna'}
SOURCE_FIELDS = ['source_accession', 'metadata_key', 'accession', 'version', 'match_method',
                 'source_taxid', 'source_species', 'molecular_type', 'source_length',
                 'source_description', 'source_database', 'molecular_origin', 'origin_reason']
ASSEMBLY_FIELDS = ['source_accession', 'upid', 'genseq_accession', 'rfam_release_membership',
                   'assembly_accession', 'assembly_name', 'assembly_level', 'assembly_taxid',
                   'assembly_species', 'chromosome_name', 'chromosome_type', 'reason']
RECORD_FIELDS = ['record_order', 'family_accession', 'rna_type', 'source_accession',
                 'source_reference_id', 'sequence_sha256', 'sequence_length', 'alignment_eligible',
                 'location_kind', 'chrom', 'start_0', 'end_exclusive', 'strand',
                 'location_reason', 'assembly_reason']


def readonly(path):
    connection = sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro', uri=True)
    connection.row_factory = sqlite3.Row
    return connection


def molecular_origin(value):
    token = (value or '').strip().lower()
    if token == 'genomic dna':
        return 'genomic_dna', ''
    if token == 'genomic rna':
        return 'genomic_rna', ''
    if token in RNA_TYPES:
        return 'rna_or_cdna', 'source_is_rna_or_cdna_without_direct_source_to_genome_annotation'
    return 'unclassified', 'source_molecular_type_does_not_establish_genomic_or_rna_origin'


def source_record(connection, accession):
    """A split version may link an exact version, never a different/unknown one."""
    row = connection.execute('SELECT * FROM rfamseq WHERE rfamseq_acc=?', (accession,)).fetchone()
    method = 'exact_rfamseq_key'
    if row is None:
        match = re.fullmatch(r'(.+)\.([0-9]+)', accession)
        if match:
            candidate = connection.execute('SELECT * FROM rfamseq WHERE rfamseq_acc=?', (match[1],)).fetchone()
            if (candidate is not None and candidate['accession'] == match[1]
                    and int(candidate['version']) == int(match[2]) and int(match[2]) > 0):
                row, method = candidate, 'exact_accession_and_separate_version'
    result = dict.fromkeys(SOURCE_FIELDS, '')
    result['source_accession'] = accession
    if row is None:
        result.update(molecular_origin='unclassified', origin_reason='source_accession_absent_from_fixed_release_rfamseq')
        return result
    # Recheck the source's own identity even for callers using independent tables.
    # The same small predicate is kept explicit here to avoid reparsing SQL or importing an executor.
    key, base, version = row['rfamseq_acc'], row['accession'], int(row['version'])
    valid = (version >= 0 and (key == base+'.'+str(version)
             or key == base and version > 0 and not re.search(r'\.\d+$', key)
             or version == 0 and not re.search(r'\.\d+$', key)))
    if not valid:
        raise ValueError('Rfam origin join found contradictory source accession/version: '+key)
    length = int(row['length'])
    if length < 0:
        raise ValueError('Negative complete Rfam source length: '+key)
    origin, reason = molecular_origin(row['mol_type'])
    result.update(metadata_key=key, accession=base, version=str(version), match_method=method,
                  source_taxid=row['ncbi_id'] or '', molecular_type=row['mol_type'] or '', source_length=length,
                  source_description=row['description'] or '', source_database=row['source'] or '',
                  molecular_origin=origin, origin_reason=reason)
    return result


def association_keys(source):
    keys = {source['source_accession'], source['metadata_key']}
    if source['metadata_key'] and int(source['version']) > 0:
        # This is a lookup key for a separately versioned official association,
        # not a rewritten FASTA/metadata source identifier.
        keys.add(source['accession']+'.'+source['version'])
    return sorted(keys-{''})


def versioned_assembly(accession, version):
    if not accession:
        return '', 'source_assembly_accession_not_supplied'
    if not version or int(version) <= 0:
        return '', 'source_assembly_version_not_supplied'
    match = re.fullmatch(r'(.+)\.([0-9]+)', accession)
    if match:
        if int(match[2]) != int(version):
            raise ValueError('Rfam source assembly accession/version disagree: '+accession)
        return accession, ''
    return accession+'.'+str(int(version)), ''


def assemblies(connection, genomes, source):
    keys = association_keys(source)
    result, seen = [], set()
    for key in keys:
        for row in connection.execute('SELECT * FROM genseq WHERE rfamseq_acc=?', (key,)):
            identity = tuple(row)
            if identity in seen:
                continue
            seen.add(identity)
            genome = genomes.get(row['upid'])
            record = dict.fromkeys(ASSEMBLY_FIELDS, '')
            record.update(source_accession=source['source_accession'], upid=row['upid'],
                          genseq_accession=row['rfamseq_acc'], rfam_release_membership=row['version'] or '',
                          chromosome_name=row['chromosome_name'] or '', chromosome_type=row['chromosome_type'] or '')
            # genseq.version is Rfam membership (e.g. 13.0), NOT nucleotide version.
            if genome is None:
                record['reason'] = 'genseq_genome_identifier_absent_from_fixed_release_genome_table'
            else:
                assembly, reason = versioned_assembly(genome['assembly_acc'], genome['assembly_version'])
                record.update(assembly_accession=assembly, assembly_name=genome['assembly_name'] or '',
                              assembly_level=genome['assembly_level'] or '', assembly_taxid=genome['ncbi_id'] or '',
                              assembly_species=genome['scientific_name'] or '', reason=reason)
            result.append(record)
    return result


def record_location(row):
    """Only the exact molecule's valid source interval is eligible for display."""
    reason = row['source_interval_reason'] or ''
    start, end, strand = row['source_start_0'], row['source_end_exclusive'], row['source_strand']
    if not reason and (start is None or end is None or start < 0 or end <= start or strand not in {'+', '-'}):
        reason = 'source_interval_geometry_is_invalid'
    if not reason and end-start != row['sequence_length']:
        reason = 'source_interval_length_differs_from_full_rna_sequence'
    if not reason and row['source_length'] != '' and end > int(row['source_length']):
        reason = 'source_interval_exceeds_declared_source_sequence_length'
    if reason:
        return 'sequence_reference', '', None, None, '', reason
    origin = row['molecular_origin']
    if origin in {'genomic_dna', 'genomic_rna'}:
        return 'genomic', row['source_accession'], start, end, strand, ''
    if origin == 'rna_or_cdna':
        return 'rna_reference', row['source_accession'], start, end, strand, row['origin_reason']
    return 'sequence_reference', row['source_accession'], start, end, strand, row['origin_reason']


def join(stage, revision=REVISION):
    if not re.fullmatch(r'[a-z0-9][a-z0-9-]*', revision):
        raise ValueError('Invalid Rfam origin revision')
    common = stage/'result/common/rfam'
    inputs = {'library': common/library.REVISION/'library.sqlite'}
    report = json.loads((inputs['library'].parent/'complete.json').read_text())
    builder.verify(inputs['library'].parent, report['identity'])
    identities = {'library_sha256': builder.ensembl.digest(inputs['library'])}
    tables = ['rfamseq', 'genseq', 'genome']
    if (common/'source-v1/taxonomy/complete.json').is_file():
        tables.append('taxonomy')
    for name in tables:
        folder = common/'source-v1'/name
        report = json.loads((folder/'complete.json').read_text())
        if (report['database'], report['release'], report['table'], report['status']) != ('Rfam', '15.1', name, 'prepared'):
            raise ValueError('Rfam origin join requires complete same-release metadata: '+name)
        inputs[name] = folder/'metadata.sqlite'
        checksum = builder.ensembl.digest(inputs[name])
        if checksum != report['sqlite_sha256']:
            raise ValueError('Fixed Rfam source metadata changed: '+name)
        identities[name] = dict(sqlite_sha256=checksum, source_sha256=report['source_sha256'])
    identity = dict(release='15.1', revision=revision, inputs=identities,
                    script_sha256=builder.ensembl.digest(Path(__file__)))
    root = common/revision
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete Rfam origin join requires inspection')
        temporary = Path(tempfile.mkdtemp(prefix='source-origin-', dir=common))
        with ExitStack() as stack:
            databases = {name: stack.enter_context(closing(readonly(path))) for name, path in inputs.items()}
            connection = stack.enter_context(closing(sqlite3.connect(temporary/'origins.sqlite', uri=True)))
            connection.row_factory = sqlite3.Row
            connection.execute('PRAGMA journal_mode=DELETE')
            connection.execute('CREATE TABLE source ('+','.join('"'+f+'" TEXT' for f in SOURCE_FIELDS)+',PRIMARY KEY(source_accession))')
            connection.execute('CREATE TABLE assembly ('+','.join('"'+f+'" TEXT' for f in ASSEMBLY_FIELDS)+')')
            genomes = {row['upid']: dict(row) for row in databases['genome'].execute('SELECT * FROM genome')}
            source_counts, assembly_counts = Counter(), Counter()
            total_sources = 0
            for entry in databases['library'].execute('SELECT DISTINCT source_accession FROM sequence ORDER BY source_accession'):
                source = source_record(databases['rfamseq'], entry[0])
                taxonomy = (databases['taxonomy'].execute('SELECT species FROM taxonomy WHERE ncbi_id=?', (source['source_taxid'],)).fetchone()
                            if 'taxonomy' in databases else None)
                source['source_species'] = taxonomy[0] if taxonomy else ''
                associations = assemblies(databases['genseq'], genomes, source)
                connection.execute('INSERT INTO source VALUES ('+','.join('?' for _ in SOURCE_FIELDS)+')', [source[f] for f in SOURCE_FIELDS])
                connection.executemany('INSERT INTO assembly VALUES ('+','.join('?' for _ in ASSEMBLY_FIELDS)+')',
                                       [[record[f] for f in ASSEMBLY_FIELDS] for record in associations])
                source_counts[source['molecular_origin']] += 1
                assembly_counts['source_accessions_with_direct_assembly'] += any(r['assembly_accession'] for r in associations)
                assembly_counts['associations'] += len(associations)
                total_sources += 1
                if total_sources % 10000 == 0:
                    connection.commit()
                    print(json.dumps(dict(stage='source_origins', source_accessions=total_sources)), flush=True)
            connection.execute('CREATE INDEX assembly_source ON assembly(source_accession)')
            connection.execute('CREATE INDEX source_taxonomy ON source(source_taxid)')
            numeric = {'record_order', 'sequence_length', 'alignment_eligible', 'start_0', 'end_exclusive'}
            connection.execute('CREATE TABLE record ('+','.join('"'+f+'" '+('INTEGER' if f in numeric else 'TEXT') for f in RECORD_FIELDS)+',PRIMARY KEY(record_order))')
            connection.execute('ATTACH DATABASE ? AS library', (inputs['library'].resolve().as_uri()+'?mode=ro',))
            query = '''SELECT q.*,s.molecular_origin,s.origin_reason,s.source_length,
                f.rna_type,EXISTS(SELECT 1 FROM assembly a WHERE a.source_accession=q.source_accession AND a.assembly_accession!='') AS has_assembly
                FROM library.sequence q JOIN source s ON s.source_accession=q.source_accession
                JOIN library.family f ON f.accession=q.family_accession ORDER BY q.record_order'''
            counts, types, reasons, batch = Counter(), Counter(), Counter(), []
            for row in connection.execute(query):
                kind, chrom, start, end, strand, reason = record_location(row)
                assembly_reason = '' if row['has_assembly'] else 'fixed_release_tables_supply_no_versioned_assembly_for_this_source'
                record = dict(record_order=row['record_order'], family_accession=row['family_accession'], rna_type=row['rna_type'],
                              source_accession=row['source_accession'], source_reference_id=row['source_reference_id'],
                              sequence_sha256=row['sequence_sha256'], sequence_length=row['sequence_length'], alignment_eligible=row['alignment_eligible'],
                              location_kind=kind, chrom=chrom, start_0=start, end_exclusive=end, strand=strand,
                              location_reason=reason, assembly_reason=assembly_reason)
                batch.append([record[f] for f in RECORD_FIELDS])
                counts['records'] += 1
                counts[kind] += 1
                counts['alignment_eligible_records'] += row['alignment_eligible']
                types[(row['rna_type'], kind)] += 1
                if reason:
                    reasons[reason] += 1
                if assembly_reason:
                    reasons[assembly_reason] += 1
                if len(batch) >= 10000:
                    connection.executemany('INSERT INTO record VALUES ('+','.join('?' for _ in RECORD_FIELDS)+')', batch)
                    connection.commit(); batch.clear()
                    if counts['records'] % 100000 == 0:
                        print(json.dumps(dict(stage='family_records', records=counts['records'])), flush=True)
            connection.executemany('INSERT INTO record VALUES ('+','.join('?' for _ in RECORD_FIELDS)+')', batch)
            expected = databases['library'].execute('SELECT count(*) FROM sequence').fetchone()[0]
            if counts['records'] != expected or sum(types.values()) != expected:
                raise ValueError('Rfam origin join did not preserve every complete-library record')
            connection.execute('CREATE INDEX record_family ON record(family_accession)')
            connection.execute('CREATE INDEX record_source ON record(source_accession)')
            connection.execute('CREATE INDEX record_sequence ON record(sequence_sha256)')
            connection.commit()
        report = dict(status='whole_rfam_library_source_origins_joined_not_workflow_execution_accepted', identity=identity,
                      source_accessions=total_sources, source_origin_counts=dict(source_counts), assembly_counts=dict(assembly_counts),
                      counts=dict(counts), category_locations=[dict(rna_type=category, location_kind=kind, records=count)
                          for (category, kind), count in sorted(types.items())], reasons=dict(reasons),
                      coordinate_policy='Exact original source accession intervals only; no assembly liftover, guessed chromosome alias, or sequence alignment',
                      artifacts=builder.artifacts(temporary), completed_at=datetime.now(timezone.utc).isoformat())
        (temporary/'complete.json').write_text(json.dumps(report, indent=2)+'\n')
        temporary.rename(root)
        print(json.dumps(dict(status=report['status'], counts=report['counts'], path=str(root))), flush=True)
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--revision', default=REVISION)
    args = parser.parse_args()
    join(Path(__file__).resolve().parents[1], args.revision)


if __name__ == '__main__':
    main()
