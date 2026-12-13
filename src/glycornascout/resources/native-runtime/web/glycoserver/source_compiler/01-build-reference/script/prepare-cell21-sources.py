#!/usr/bin/env python3
# Purpose: Prepare complete Cell21 RNA references and direct exon projections from pinned unified source libraries
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Source preparation only; no historical whitelist, sample reads or genome alignment."""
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
import sqlite3
import sys
import tempfile

MAIN = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(MAIN/'src'))
from reference_model import Locus, direct_reason, normalize_sequence

SPEC = importlib.util.spec_from_file_location(
    'cell21_source_dependencies', Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(builder)
csv.field_size_limit(64*1024*1024)
CATALOG_FIELDS = ['source_provider', 'source_reference_id', 'rna_name', 'rna_type',
                  'sequence_length', 'sequence_sha256', 'branch', 'reference_id',
                  'primary_rna_id', 'canonical_rna_name', 'canonical_rna_type',
                  'valid_genomic_occurrences', 'projection_reason']
ANNOTATION_FIELDS = ['annotation_record_id', 'primary_rna_id', 'rna_name', 'chrom',
                     'start', 'end', 'strand', 'rna_type', 'source_rna_type', 'databases',
                     'description', 'block_sizes', 'block_starts', 'annotation_coordinate',
                     'genome_compatible', 'sequence_length', 'sequence_sha256',
                     'source_annotations']
LOCUS_FIELDS = ['reference_id', 'branch', 'primary_rna_id', 'chrom', 'start', 'end',
                'strand', 'block_sizes', 'block_starts', 'genome_compatible',
                'spliced_length', 'sequence_length', 'projection_eligible',
                'projection_reason', 'sequence_sha256', 'source_annotations']


def table(path):
    with Path(path).open(encoding='utf-8') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def write_table(path, rows, fields):
    with Path(path).open('w', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t',
                                lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def gtrnadb_members(path, taxids, species_taxid):
    """Use the frozen expert database, preserving explicit strain taxonomy."""
    members = set()
    with sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro', uri=True) as conn:
        placeholders = ','.join('?' for _ in taxids)
        for urs, in conn.execute(
                'SELECT DISTINCT urs FROM expert WHERE provider=? AND rna_type=? '
                f'AND taxid IN ({placeholders})', ['GTRNADB', 'tRNA', *taxids]):
            if not re.fullmatch(r'URS[0-9A-F]{10}', urs):
                raise ValueError('Invalid frozen GtRNAdb RNAcentral identity')
            members.add(urs+'_'+str(species_taxid))
    return members


def select(catalogs, gtrnadb, policy):
    """Classify every input source record; no candidate-dependent selection."""
    records = {}
    decisions = []
    seen = set()
    allowed = set(policy['allowed_rna_types'])
    repeat = set(policy['repeat_types'])
    for provider, catalog in catalogs:
        for row in catalog:
            uid = row['reference_id']
            key = (provider, uid)
            if key in seen:
                raise ValueError('Duplicate Cell21 source identity: '+str(key))
            seen.add(key)
            if provider == 'miRBase' and row['reference_role'] not in {'mature', 'hairpin'}:
                raise ValueError('Unknown Cell21 miRBase reference role')
            kind = (('miRNA' if row['reference_role'] == 'mature' else 'pre_miRNA')
                    if provider == 'miRBase' else row['rna_type'])
            branch = ('trna' if provider == 'RNAcentral' and uid in gtrnadb
                      else 'repeat' if kind in repeat else '')
            if branch == 'trna':
                kind = 'tRNA'
            reason = ('outside_native_rna_types' if kind not in allowed else
                      'source_sequence_not_alignment_eligible'
                      if row.get('alignment_eligible', 'True') != 'True' else '')
            decisions.append(dict(source_provider=provider, source_reference_id=uid,
                                  rna_type=kind, branch=branch, included=str(not reason),
                                  reason=reason, source_reason=row.get('reason', '')))
            if reason:
                continue
            checksum = row['sequence_sha256']
            if not re.fullmatch('[0-9a-f]{64}', checksum) or int(row['sequence_length']) < 1:
                raise ValueError('Invalid Cell21 source sequence identity: '+uid)
            records[key] = dict(source_provider=provider, source_reference_id=uid,
                                rna_name=row['rna_name'] or uid, rna_type=kind,
                                sequence_length=int(row['sequence_length']),
                                sequence_sha256=checksum, branch=branch,
                                source_reason=row.get('reason', ''))
    # One deterministic name for every exact full RNA sequence. Separate branch
    # sequence IDs retain the native cascade; aliases never add extra counts.
    groups = defaultdict(list)
    for row in records.values():
        groups[row['sequence_sha256']].append(row)
    for checksum, rows in groups.items():
        if len({r['sequence_length'] for r in rows}) != 1:
            raise ValueError('Cell21 exact sequence group has conflicting lengths')
        primary = min(rows, key=lambda r: (r['source_provider'] != 'RNAcentral', r['source_reference_id']))
        for row in rows:
            row.update(primary_rna_id=primary['source_reference_id'],
                       canonical_rna_name=primary['rna_name'], canonical_rna_type=primary['rna_type'],
                       reference_id=({'repeat': 'REP_', 'trna': 'TRNA_'}.get(row['branch'], 'RNA_')+checksum))
    return records, decisions


def sequences_by_sha(fastas, records):
    result = {}
    seen = set()
    for provider, path in fastas:
        for header, sequence in builder.ensembl.fasta(path):
            key = (provider, header.split()[0])
            row = records.get(key)
            if row is None:
                continue
            if key in seen:
                raise ValueError('Duplicate Cell21 selected FASTA record: '+str(key))
            seen.add(key)
            sequence = normalize_sequence(sequence)
            checksum = hashlib.sha256(sequence.encode('ascii')).hexdigest()
            if checksum != row['sequence_sha256'] or len(sequence) != row['sequence_length']:
                raise ValueError('Cell21 FASTA differs from full source catalog: '+str(key))
            if checksum in result and result[checksum] != sequence:
                raise ValueError('Cell21 full sequence digest collision')
            result[checksum] = sequence
    missing = set(records)-seen
    if missing:
        raise ValueError('Cell21 selected source sequence absent: '+str(sorted(missing)[:5]))
    return result


def direct_annotations(coordinates, records, assembly, lengths):
    """Join exact source IDs/SHA to whole RNA exons; reject silent geometry loss."""
    annotations = {}
    projections = {}
    reasons = defaultdict(set)
    for provider, rows in coordinates:
        for row in rows:
            key = (provider, row['reference_id'])
            record = records.get(key)
            if record is None:
                continue
            checksum = record['sequence_sha256']
            if row['reference_sha256'] != checksum or int(row['sequence_length']) != record['sequence_length']:
                raise ValueError('Cell21 direct coordinate sequence identity mismatch: '+str(key))
            if row['location_kind'] != 'genomic':
                reasons[key].add(row['reason'] or 'source_has_no_direct_genomic_annotation')
                continue
            blocks = json.loads(row['exon_blocks'])
            if not blocks or any(not isinstance(v, int) or isinstance(v, bool) for b in blocks for v in b):
                raise ValueError('Cell21 direct exons require integer genomic intervals')
            locus = Locus(row['chrom'], row['strand'], tuple(tuple(b) for b in blocks),
                          row['assembly'], row['source'])
            if locus.blocks[0][0] != int(row['start_0']) or locus.blocks[-1][1] != int(row['end_exclusive']):
                raise ValueError('Cell21 direct exon bounds differ from declared span')
            reason = direct_reason(locus, record['sequence_length'], assembly, lengths)
            if reason:
                reasons[key].add(reason)
                continue
            coordinate_key = (checksum, locus.chrom, locus.strand, locus.blocks)
            annotation = annotations.get(coordinate_key)
            source = dict(source_provider=provider, source_reference_id=record['source_reference_id'],
                          source_rna_type=record['rna_type'], source=row['source'],
                          direct_source_annotations=row.get('direct_source_annotations', ''))
            start, end = locus.blocks[0][0], locus.blocks[-1][1]
            if annotation is None:
                identity = hashlib.sha256(json.dumps(coordinate_key, sort_keys=True).encode()).hexdigest()
                annotation = dict(annotation_record_id='ANN_'+identity,
                    primary_rna_id=record['primary_rna_id'], rna_name=record['canonical_rna_name'],
                    chrom=locus.chrom, start=start, end=end, strand=locus.strand,
                    rna_type=record['canonical_rna_type'], source_rna_type=record['rna_type'],
                    description=record['canonical_rna_name'],
                    block_sizes=','.join(str(b-a) for a, b in locus.blocks),
                    block_starts=','.join(str(a-start) for a, b in locus.blocks),
                    annotation_coordinate=f'{locus.chrom}:{start}-{end}({locus.strand})',
                    genome_compatible=True, sequence_length=record['sequence_length'],
                    sequence_sha256=checksum, _sources={})
                annotations[coordinate_key] = annotation
            annotation['_sources'][json.dumps(source, sort_keys=True)] = source
            if record['branch']:
                pkey = (record['reference_id'], *coordinate_key[1:])
                projections[pkey] = dict(reference_id=record['reference_id'], branch=record['branch'],
                    primary_rna_id=record['primary_rna_id'], chrom=locus.chrom, start=start, end=end,
                    strand=locus.strand, block_sizes=annotation['block_sizes'], block_starts=annotation['block_starts'],
                    genome_compatible=True, spliced_length=locus.sequence_length,
                    sequence_length=record['sequence_length'], projection_eligible=True,
                    projection_reason='', sequence_sha256=checksum, _annotation_key=coordinate_key)
    # Identical full sequences may share direct loci, including a source alias
    # that had no locus of its own. A different or merely contained sequence cannot.
    by_sha = defaultdict(set)
    for key in annotations:
        by_sha[key[0]].add(key)
    for key, record in records.items():
        matches = by_sha[record['sequence_sha256']]
        if record['branch']:
            for akey in matches:
                annotation = annotations[akey]
                pkey = (record['reference_id'], *akey[1:])
                projections[pkey] = dict(reference_id=record['reference_id'], branch=record['branch'],
                    primary_rna_id=record['primary_rna_id'],
                    **{f: annotation[f] for f in ['chrom', 'start', 'end', 'strand', 'block_sizes',
                       'block_starts', 'genome_compatible', 'sequence_length', 'sequence_sha256']},
                    spliced_length=record['sequence_length'], projection_eligible=True,
                    projection_reason='', _annotation_key=akey)
            if not matches:
                reason = '; '.join(sorted(reasons[key])) or record['source_reason'] or 'source_has_no_direct_coordinate_rows'
                pkey = (record['reference_id'], '', '', ())
                if pkey not in projections:
                    projections[pkey] = dict(reference_id=record['reference_id'],
                        branch=record['branch'], primary_rna_id=record['primary_rna_id'],
                        sequence_length=record['sequence_length'], sequence_sha256=record['sequence_sha256'],
                        spliced_length='', genome_compatible=False, projection_eligible=False,
                        projection_reason='', source_annotations='[]', _reasons=set())
                projections[pkey]['_reasons'].add(reason)
        record['valid_genomic_occurrences'] = len(matches)
        record['projection_reason'] = ('' if matches else '; '.join(sorted(reasons[key]))
                                       or record['source_reason'] or 'source_has_no_direct_coordinate_rows')
    for row in annotations.values():
        sources = [row['_sources'][k] for k in sorted(row['_sources'])]
        row['source_annotations'] = json.dumps(sources, sort_keys=True)
        row['databases'] = ','.join(sorted({s['source_provider'] for s in sources}))
        del row['_sources']
    for row in projections.values():
        if '_annotation_key' in row:
            row['source_annotations'] = annotations[row.pop('_annotation_key')]['source_annotations']
        if '_reasons' in row:
            row['projection_reason'] = '; '.join(sorted(row.pop('_reasons')))
    return sorted(annotations.values(), key=lambda r: (r['chrom'], r['start'], r['end'], r['annotation_record_id'])), sorted(
        projections.values(), key=lambda r: (r['reference_id'], r.get('chrom', ''), r.get('start', -1))), reasons


def prepare(species, stage, policy):
    name = species['species']
    common = stage/'result/common'
    locations = dict(rnacentral=common/'rnacentral/direct-joined-v2'/name,
                     mirbase=common/'mirbase/direct-v1'/name,
                     ensembl=common/'ensembl'/builder.ensembl.PREPARATION_REVISION/name)
    inputs = {}; hashes = {}; reports = {}
    required = dict(rnacentral=['rna.fa', 'rna_catalog.tsv', 'rna_coordinates.tsv'],
                    mirbase=['mature.fa', 'hairpin.fa', 'rna_catalog.tsv', 'rna_coordinates.tsv'],
                    ensembl=['genome.fa.fai'])
    for provider, filenames in required.items():
        report = json.loads((locations[provider]/'complete.json').read_text())
        reports[provider] = report
        if report['species'] != name:
            raise ValueError('Cell21 source species mismatch')
        if provider != 'mirbase' and report.get('assembly') != species['assembly']:
            raise ValueError('Cell21 source assembly mismatch')
        for filename in filenames:
            path = locations[provider]/filename
            key = provider+'/'+filename
            hashes[key] = builder.ensembl.digest(path)
            if hashes[key] != report['artifacts'][filename]['sha256']:
                raise ValueError('Cell21 prepared source artifact changed: '+str(path))
            inputs[key] = path
    genome_sha = reports['ensembl']['artifacts']['genome.fa']['sha256']
    if reports['ensembl']['assembly_accession'] != species['assembly_accession']:
        raise ValueError('Cell21 selected genome accession mismatch')
    base_report = json.loads((common/'rnacentral/direct-v3'/name/'complete.json').read_text())
    if base_report['source_sha256']['genome'] != genome_sha:
        raise ValueError('Cell21 RNAcentral annotation uses a different genome sequence')
    if reports['mirbase']['source_sha256'].get('genome', genome_sha) != genome_sha:
        raise ValueError('Cell21 miRBase annotation uses a different genome sequence')
    if reports['rnacentral']['identity']['inputs']['ensembl/rna_coordinates.tsv'] != reports['ensembl']['artifacts']['rna_coordinates.tsv']['sha256']:
        raise ValueError('Cell21 direct source join uses a different Ensembl annotation')
    hashes['selected_genome_sequence'] = genome_sha
    providers = common/'rnacentral/direct-v3/providers'
    provider_report = json.loads((providers/'complete.json').read_text())
    hashes['providers.sqlite'] = builder.ensembl.digest(providers/'providers.sqlite')
    if hashes['providers.sqlite'] != provider_report['sqlite_sha256']:
        raise ValueError('Cell21 frozen provider database changed')
    if base_report['source_sha256']['providers'] != hashes['providers.sqlite']:
        raise ValueError('Cell21 source annotation and tRNA membership use different provider releases')
    identity = dict(species=name, assembly=species['assembly'],
                    reference_snapshot=builder.SNAPSHOT, policy=policy,
                    source_sha256=hashes, preparation_script_sha256=builder.ensembl.digest(Path(__file__)))
    root = common/'cell21'/policy['revision']/name
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return root, builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete Cell21 source publication requires inspection: '+str(root))
        temporary = Path(tempfile.mkdtemp(prefix=name+'-', dir=root.parent))
        gtrna = gtrnadb_members(providers/'providers.sqlite',
                               [species['taxid'], *species.get('annotation_taxids', [])], species['taxid'])
        records, decisions = select([
            ('RNAcentral', table(inputs['rnacentral/rna_catalog.tsv'])),
            ('miRBase', table(inputs['mirbase/rna_catalog.tsv']))], gtrna, policy)
        sequences = sequences_by_sha([
            ('RNAcentral', inputs['rnacentral/rna.fa']), ('miRBase', inputs['mirbase/mature.fa']),
            ('miRBase', inputs['mirbase/hairpin.fa'])], records)
        lengths = {row[0]: int(row[1]) for row in csv.reader(inputs['ensembl/genome.fa.fai'].open(), delimiter='\t')}
        annotations, projections, rejected = direct_annotations([
            ('RNAcentral', table(inputs['rnacentral/rna_coordinates.tsv'])),
            ('miRBase', table(inputs['mirbase/rna_coordinates.tsv']))], records, species['assembly'], lengths)
        if not annotations or not any(r['branch'] == 'repeat' for r in records.values()) or not any(
                r['branch'] == 'trna' for r in records.values()):
            raise ValueError('Cell21 sources require both native short-reference branches and genomic annotations')
        for branch, prefix in [('repeat', 'REP_'), ('trna', 'TRNA_'), ('rna', 'RNA_')]:
            selected = {r['sequence_sha256'] for r in records.values() if branch == 'rna' or r['branch'] == branch}
            with (temporary/(branch+'.fa')).open('w') as stream:
                for checksum in sorted(selected):
                    stream.write('>'+prefix+checksum+'\n'+sequences[checksum]+'\n')
        ordered = [records[k] for k in sorted(records)]
        write_table(temporary/'rna-catalog.tsv', ordered, CATALOG_FIELDS)
        write_table(temporary/'source-eligibility.tsv', decisions,
                    ['source_provider', 'source_reference_id', 'rna_type', 'branch', 'included', 'reason', 'source_reason'])
        write_table(temporary/'annotation-metadata.tsv', annotations, ANNOTATION_FIELDS)
        write_table(temporary/'reference-loci.tsv', projections, LOCUS_FIELDS)
        write_table(temporary/'rejected-coordinate-reasons.tsv',
                    [dict(source_provider=k[0], source_reference_id=k[1], reason=reason)
                     for k in sorted(rejected) for reason in sorted(rejected[k])],
                    ['source_provider', 'source_reference_id', 'reason'])
        with (temporary/'annotation.bed').open('w') as stream:
            for row in annotations:
                fields = [row['chrom'], row['start'], row['end'], row['annotation_record_id'], 0,
                          row['strand'], row['start'], row['end'], 0,
                          len(row['block_sizes'].split(',')), row['block_sizes'], row['block_starts']]
                stream.write('\t'.join(map(str, fields))+'\n')
        by_type = []
        for kind in policy['allowed_rna_types']:
            own = [r for r in ordered if r['rna_type'] == kind]
            ann = [r for r in annotations if r['rna_type'] == kind]
            by_type.append(dict(rna_type=kind, source_rna_ids=len(own),
                short_reference_source_ids=sum(bool(r['branch']) for r in own),
                short_reference_sequences=len({r['reference_id'] for r in own if r['branch']}),
                unique_rna_sequences=len({r['sequence_sha256'] for r in own}),
                annotation_stable_ids=len({r['primary_rna_id'] for r in ann}),
                annotation_entities=len({(r['primary_rna_id'], r['annotation_coordinate']) for r in ann}),
                annotation_exon_records=len(ann),
                rnas_without_direct_genomic_annotation=sum(not r['valid_genomic_occurrences'] for r in own)))
        write_table(temporary/'rna-type-counts.tsv', by_type, list(by_type[0]))
        counts = dict(source_records_evaluated=len(decisions), included_source_records=len(records),
                      exact_rna_sequences=len(sequences), annotation_exon_entities=len(annotations),
                      repeat_sequences=len({r['reference_id'] for r in ordered if r['branch']=='repeat'}),
                      trna_sequences=len({r['reference_id'] for r in ordered if r['branch']=='trna'}),
                      short_reference_projection_rows=sum(r['projection_eligible'] for r in projections),
                      short_references_without_direct_projection=sum(not r['projection_eligible'] for r in projections),
                      rnas_without_direct_genomic_annotation=sum(not r['valid_genomic_occurrences'] for r in ordered))
        report = dict(status='complete_source_library_not_indexed_or_fastq_accepted', identity=identity,
                      counts=counts, completed_at=datetime.now(timezone.utc).isoformat(),
                      artifacts=builder.artifacts(temporary))
        (temporary/'complete.json').write_text(json.dumps(report, indent=2)+'\n')
        temporary.rename(root)
        return root, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species', action='append', required=True)
    args = parser.parse_args()
    species = {r['species']: r for r in json.loads((MAIN/'config/species.json').read_text()) if r['core']}
    policy = json.loads((MAIN/'config/cell21-reference-policy.json').read_text())
    for name in args.species:
        if name not in species:
            parser.error('Unknown core species: '+name)
        folder, report = prepare(species[name], Path(__file__).resolve().parents[1], policy)
        print(json.dumps(dict(species=name, path=str(folder), counts=report['counts'])), flush=True)


if __name__ == '__main__':
    main()
