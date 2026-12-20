#!/usr/bin/env python3
# Purpose: Compile the human Cell21 reference from official unified sources and fixed method resources
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-15
"""Preserve the accepted Repeat/tRNA identities, annotation admission and direct coordinates."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import tempfile

MAIN = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    'cell21_paperlike_base', Path(__file__).with_name('prepare-cell21-sources.py'))
BASE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BASE)
builder = BASE.builder
csv.field_size_limit(64 * 1024 * 1024)

CATALOG_FIELDS = BASE.CATALOG_FIELDS + [
    'paper_rna_types', 'admission_basis', 'annotation_scope', 'repeat_label_rna_type',
    'unified_branch', 'alignment_reference_id',
]
METADATA_FIELDS = BASE.ANNOTATION_FIELDS + [
    'unified_rna_type', 'paper_rna_types', 'admission_basis', 'annotation_scope',
    'repeat_label_rna_type', 'alignment_reference_id', 'paper_label',
]
LOCUS_FIELDS = BASE.LOCUS_FIELDS + [
    'source_sequence_sha256', 'segment_order', 'paper_label', 'unified_reference_id',
    'source_start', 'source_end', 'target_offset', 'sequence_orientation',
    'projection_source', 'cca_added',
]
ELIGIBILITY_FIELDS = [
    'source_provider', 'source_reference_id', 'rna_type', 'branch', 'included',
    'reason', 'source_reason',
]


def sha(path):
    return builder.ensembl.digest(Path(path))


def sequence_sha(sequence):
    return hashlib.sha256(sequence.encode('ascii')).hexdigest()


def fasta(path):
    return dict(builder.ensembl.fasta(path))


def fields(rows, additions=()):
    result = list(rows[0]) if rows else []
    return result + [name for name in additions if name not in result]


def write_fasta(path, records):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.part')
    with temporary.open('w', encoding='ascii', newline='\n') as output:
        for identity, sequence in records:
            output.write('>' + identity + '\n' + sequence + '\n')
    temporary.replace(path)


def method_resources(policy):
    directory = MAIN / 'config' / 'cell21-human-reference'
    receipt = json.loads((directory / policy['method_receipt']).read_text())
    result = {}
    for name, relative in (
        ('admission', policy['annotation_admission']),
        ('repeat', policy['repeat_segments']),
        ('trna', policy['trna_sequences']),
        ('policy', 'reference-policy.json'),
    ):
        path = directory / relative
        recorded = receipt['files'][relative]
        if sha(path) != recorded['sha256'] or path.stat().st_size != recorded['bytes']:
            raise ValueError('Fixed human Cell21 method resource is missing or changed: ' + relative)
        result[name] = path
    return result


def repeat_container(rows, sequences):
    if len(rows) != 19 or [int(row['segment_order']) for row in rows] != list(range(1, 20)):
        raise ValueError('The fixed human Repeat panel must retain its nineteen ordered classes')
    parts = []
    offset = 0
    spacer_lengths = []
    for row in rows:
        checksum = row['source_sequence_sha256']
        sequence = sequences.get(checksum)
        length = int(row['source_length'])
        if sequence is None or len(sequence) != length:
            raise ValueError('Repeat representative is absent from the official source library: ' + row['source_reference_id'])
        spacer = row['spacer_before_sequence']
        if len(spacer) != int(row['spacer_before_length']):
            raise ValueError('Repeat spacer length differs from the fixed method resource')
        start = offset + len(spacer)
        end = start + length
        if int(row['segment_start_0']) != start or int(row['segment_end_0']) != end:
            raise ValueError('Repeat segment coordinates differ from the fixed method resource')
        parts.extend([spacer, sequence])
        spacer_lengths.append(len(spacer))
        offset = end
    if sum(spacer_lengths) != 393:
        raise ValueError('The fixed human Repeat panel must retain the 393 nt spacer')
    return ''.join(parts)


def trna_alignment(rows, source_fasta):
    records = []
    seen_source = set()
    for row in rows:
        source_checksum = row['source_sequence_sha256']
        source = source_fasta.get(source_checksum)
        if source is None or len(source) != int(row['source_length']):
            raise ValueError('tRNA member is absent from the official GtRNAdb source library')
        if source_checksum in seen_source:
            raise ValueError('The fixed tRNA panel contains a duplicate source sequence')
        seen_source.add(source_checksum)
        added = row['cca_added'] == 'True'
        post = source + ('CCA' if added else '')
        post_checksum = sequence_sha(post)
        if added == source.endswith('CCA') or post_checksum != row['post_cca_sequence_sha256']:
            raise ValueError('tRNA CCA supplementation differs from the fixed method resource')
        if len(post) != int(row['post_cca_length']) or row['alignment_reference_id'] != 'TRNA_' + post_checksum:
            raise ValueError('tRNA post-CCA identity differs from the fixed method resource')
        records.append((row['alignment_reference_id'], post))
    if len(records) != 354 or len({identity for identity, _ in records}) != 354:
        raise ValueError('The fixed human tRNA panel must retain its mature GtRNAdb members')
    return records


def prepare(species, stage, policy):
    if species['species'] != 'human' or policy['revision'] != 'paperlike-unified-sources-v3':
        raise ValueError('The selected human Cell21 policy is incompatible')
    common = stage / 'result/common'
    base_policy = json.loads((MAIN / 'config/cell21-reference-policy.json').read_text())
    full, _ = BASE.prepare(species, stage, base_policy)
    fixed = method_resources(policy)
    catalog_rows = list(BASE.table(full / 'rna-catalog.tsv'))
    metadata_rows = list(BASE.table(full / 'annotation-metadata.tsv'))
    locus_rows = list(BASE.table(full / 'reference-loci.tsv'))
    catalog_by_source = {row['source_reference_id']: row for row in catalog_rows}
    if len(catalog_by_source) != len(catalog_rows):
        raise ValueError('The official Cell21 catalog contains duplicate source identities')

    admission_rows = list(BASE.table(fixed['admission']))
    admission = {}
    for row in admission_rows:
        identity = row['primary_rna_id']
        if identity in admission or not row['paper_rna_type']:
            raise ValueError('The fixed annotation admission list is invalid')
        admission[identity] = row
    if len(admission) != 8509:
        raise ValueError('The fixed human annotation admission scope changed')

    repeat_rows = list(BASE.table(fixed['repeat']))
    trna_rows = list(BASE.table(fixed['trna']))
    repeat_by_source = {row['source_reference_id']: row for row in repeat_rows}
    trna_by_source = {row['source_reference_id']: row for row in trna_rows}
    if set(repeat_by_source) & set(trna_by_source):
        raise ValueError('Repeat and tRNA method panels overlap')

    rna_sequences = fasta(full / 'rna.fa')
    rna_by_sha = {sequence_sha(sequence): sequence for sequence in rna_sequences.values()}
    repeat_sequence = repeat_container(repeat_rows, rna_by_sha)
    trna_records = trna_alignment(trna_rows, {
        sequence_sha(sequence): sequence for identity, sequence in fasta(full / 'trna.fa').items()
        if identity.startswith('TRNA_')
    })

    repeat_labels = {identity: row['paper_label'] for identity, row in repeat_by_source.items()}
    repeat_types = {identity: row['paper_rna_type'] for identity, row in repeat_by_source.items()}
    scoped_catalog = []
    scoped_sha = set()
    for row in catalog_rows:
        identity = row['source_reference_id']
        if identity not in admission:
            continue
        updated = dict(row)
        updated.update(
            paper_rna_types=admission[identity]['paper_rna_type'],
            admission_basis=admission[identity]['admission_basis'],
            annotation_scope=policy['annotation_scope'],
            repeat_label_rna_type=repeat_types.get(identity, ''),
            unified_branch=row['branch'],
            alignment_reference_id='',
            branch='',
        )
        if identity in repeat_by_source:
            updated.update(branch='repeat', alignment_reference_id='Repeat_regions')
        elif identity in trna_by_source:
            updated.update(branch='trna', alignment_reference_id=trna_by_source[identity]['alignment_reference_id'])
        scoped_catalog.append(updated)
        scoped_sha.add(row['sequence_sha256'])

    scoped_metadata = []
    for row in metadata_rows:
        identity = row['primary_rna_id']
        if identity not in admission:
            continue
        updated = dict(row)
        updated.update(
            unified_rna_type=row['rna_type'],
            paper_rna_types=admission[identity]['paper_rna_type'],
            admission_basis=admission[identity]['admission_basis'],
            rna_type=admission[identity]['paper_rna_type'],
            annotation_scope=policy['annotation_scope'],
            repeat_label_rna_type=repeat_types.get(identity, ''),
            alignment_reference_id='',
        )
        if identity in repeat_by_source:
            updated.update(paper_label=repeat_by_source[identity]['paper_label'], alignment_reference_id='Repeat_regions')
        elif identity in trna_by_source:
            updated['alignment_reference_id'] = trna_by_source[identity]['alignment_reference_id']
        scoped_metadata.append(updated)

    selected_short = set(repeat_by_source) | set(trna_by_source)
    scoped_loci = []
    for row in locus_rows:
        identity = row['primary_rna_id']
        if identity not in selected_short:
            continue
        updated = dict(row)
        updated['source_sequence_sha256'] = row['sequence_sha256']
        if identity in repeat_by_source:
            member = repeat_by_source[identity]
            updated.update(
                branch='repeat', reference_id=identity, source_start=0,
                source_end=int(member['source_length']), target_offset=0,
                sequence_orientation='+', sequence_length=int(member['source_length']),
                sequence_sha256=member['source_sequence_sha256'], segment_order=member['segment_order'],
                paper_label=member['paper_label'], unified_reference_id=row['reference_id'],
                projection_source='paperlike_repeat_segment_direct_unified_annotation',
            )
        else:
            member = trna_by_source[identity]
            updated.update(
                branch='trna', reference_id=member['alignment_reference_id'], source_start=0,
                source_end=int(member['source_length']), target_offset=0, sequence_orientation='+',
                sequence_length=int(member['post_cca_length']),
                sequence_sha256=member['post_cca_sequence_sha256'], cca_added=member['cca_added'],
                unified_reference_id=row['reference_id'],
                projection_source='paperlike_trna_post_cca_direct_unified_annotation',
            )
        scoped_loci.append(updated)

    for identity in sorted(selected_short):
        if any(row['primary_rna_id'] == identity for row in scoped_loci):
            continue
        if identity in repeat_by_source:
            member = repeat_by_source[identity]
            scoped_loci.append(dict(
                reference_id=identity, branch='repeat', primary_rna_id=identity,
                source_start=0, source_end=int(member['source_length']), target_offset=0,
                sequence_orientation='+', sequence_length=int(member['source_length']),
                sequence_sha256=member['source_sequence_sha256'],
                source_sequence_sha256=member['source_sequence_sha256'],
                segment_order=member['segment_order'], paper_label=member['paper_label'],
                unified_reference_id=catalog_by_source[identity]['reference_id'],
                projection_eligible='False', projection_reason='no_direct_unified_genomic_annotation',
                projection_source='paperlike_repeat_segment_direct_unified_annotation',
            ))
        else:
            member = trna_by_source[identity]
            scoped_loci.append(dict(
                reference_id=member['alignment_reference_id'], branch='trna', primary_rna_id=identity,
                source_start=0, source_end=int(member['source_length']), target_offset=0,
                sequence_orientation='+', sequence_length=int(member['post_cca_length']),
                sequence_sha256=member['post_cca_sequence_sha256'],
                source_sequence_sha256=member['source_sequence_sha256'], cca_added=member['cca_added'],
                unified_reference_id=catalog_by_source[identity]['reference_id'],
                projection_eligible='False', projection_reason='no_direct_unified_genomic_annotation',
                projection_source='paperlike_trna_post_cca_direct_unified_annotation',
            ))

    trna_output = []
    for row in trna_rows:
        matching = [locus for locus in scoped_loci if locus['primary_rna_id'] == row['source_reference_id']]
        eligible = [locus for locus in matching if locus['projection_eligible'] == 'True']
        reasons = sorted({locus.get('projection_reason', '') for locus in matching if locus.get('projection_reason')})
        updated = dict(row)
        updated['direct_projection_windows'] = len(eligible)
        updated['projection_reason'] = '' if eligible else '; '.join(reasons) or 'no_direct_unified_genomic_annotation'
        trna_output.append(updated)

    annotation_ids = {row['annotation_record_id'] for row in scoped_metadata}
    scoped_rna = [(identity, sequence) for identity, sequence in sorted(rna_sequences.items())
                  if sequence_sha(sequence) in scoped_sha]
    eligibility = []
    scoped_by_source = {row['source_reference_id']: row for row in scoped_catalog}
    for identity, row in sorted(admission.items()):
        catalog = scoped_by_source.get(identity)
        eligibility.append(dict(
            source_provider=catalog['source_provider'] if catalog else '',
            source_reference_id=identity, rna_type=row['paper_rna_type'],
            branch=catalog['branch'] if catalog else '', included=str(catalog is not None),
            reason=row['admission_basis'], source_reason=row['scope_status'],
        ))

    root = common / 'cell21' / policy['revision'] / 'human'
    root.parent.mkdir(parents=True, exist_ok=True)
    identity = dict(
        pipeline_id='cell21', species='human', assembly=species['assembly'],
        reference_snapshot=builder.SNAPSHOT, reference_revision=policy['revision'],
        reference_schema=policy['schema'], policy=policy,
        source_library=dict(revision=base_policy['revision'], path=str(full),
                            manifest_sha256=sha(full / 'complete.json')),
        method_resources={path.name: sha(path) for path in fixed.values()},
    )
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root / 'complete.json').is_file():
            return root, builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete human Cell21 source publication requires inspection: ' + str(root))
        temporary = Path(tempfile.mkdtemp(prefix='human-', dir=root.parent))
        write_fasta(temporary / 'repeat.fa', [('Repeat_regions', repeat_sequence)])
        write_fasta(temporary / 'trna.fa', trna_records)
        write_fasta(temporary / 'rna.fa', scoped_rna)
        BASE.write_table(temporary / 'rna-catalog.tsv', scoped_catalog, fields(scoped_catalog, CATALOG_FIELDS))
        BASE.write_table(temporary / 'annotation-metadata.tsv', scoped_metadata, fields(scoped_metadata, METADATA_FIELDS))
        BASE.write_table(temporary / 'reference-loci.tsv', scoped_loci, LOCUS_FIELDS)
        BASE.write_table(temporary / 'source-eligibility.tsv', eligibility, ELIGIBILITY_FIELDS)
        BASE.write_table(temporary / 'repeat-segments.tsv', repeat_rows, fields(repeat_rows))
        BASE.write_table(temporary / 'trna-sequences.tsv', trna_output, fields(trna_output))
        BASE.write_table(temporary / 'annotation-scope-audit.tsv', admission_rows, fields(admission_rows))
        for name in ('annotation.bed',):
            count = 0
            with (full / name).open(encoding='utf-8') as source, (temporary / name).open('w', encoding='utf-8') as output:
                for line in source:
                    if line.split('\t', 4)[3] in annotation_ids:
                        output.write(line)
                        count += 1
            if count != len(scoped_metadata):
                raise ValueError('The official annotation BED does not cover the admitted annotation scope')
        (temporary / 'compatible_annotation.bed').write_bytes((temporary / 'annotation.bed').read_bytes())
        (temporary / 'reference-policy.json').write_text(json.dumps(
            json.loads(fixed['policy'].read_text()), indent=2) + '\n')
        report = dict(
            status='complete_source_library_not_indexed_or_fastq_accepted', identity=identity,
            counts=dict(
                admitted_annotation_ids=len(admission), catalog_records=len(scoped_catalog),
                annotation_records=len(scoped_metadata), repeat_members=len(repeat_rows),
                repeat_container_length=len(repeat_sequence), repeat_spacer_length=393,
                trna_records=len(trna_output),
                trna_cca_added=sum(row['cca_added'] == 'True' for row in trna_output),
                repeat_direct_projection_rows=sum(row['branch'] == 'repeat' and row['projection_eligible'] == 'True' for row in scoped_loci),
                trna_direct_projection_rows=sum(row['branch'] == 'trna' and row['projection_eligible'] == 'True' for row in scoped_loci),
            ),
            completed_at=datetime.now(timezone.utc).isoformat(), artifacts=builder.artifacts(temporary),
        )
        (temporary / 'complete.json').write_text(json.dumps(report, indent=2) + '\n')
        temporary.rename(root)
        return root, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species', action='append', required=True)
    args = parser.parse_args()
    species = {row['species']: row for row in json.loads((MAIN / 'config/species.json').read_text()) if row['core']}
    policy = json.loads((MAIN / 'config/cell21-human-reference-policy.json').read_text())
    for name in args.species:
        if name != 'human':
            parser.error('The human reference policy accepts only human')
        folder, report = prepare(species[name], Path(__file__).resolve().parents[1], policy)
        print(json.dumps(dict(species=name, path=str(folder), counts=report['counts'])), flush=True)


if __name__ == '__main__':
    main()
