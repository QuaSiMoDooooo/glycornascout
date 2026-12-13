#!/usr/bin/env python3
# Purpose: Supplement whole RNAcentral libraries through official provider identities and sequence-verified Ensembl exon annotations
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Preserve original libraries and source rejection reasons; never align RNAs to genomes."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
import importlib.util
from itertools import groupby
import json
from pathlib import Path
import re
import sqlite3
import tempfile
from urllib.parse import unquote

MAIN = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('direct_join_bundle_tools', Path(__file__).with_name('build-ensembl-workflow-references.py'))
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)
PROVIDERS = ('ensembl', 'ensembl_gencode', 'ensembl_fungi', 'ensembl_metazoa', 'ensembl_plants', 'sgd', 'flybase', 'tair')
COORDINATE_PROVIDERS = {
    'human': ('ensembl', 'ensembl_gencode'),
    'mouse': ('ensembl', 'ensembl_gencode'),
    'rat': ('ensembl',),
    'zebrafish': ('ensembl',),
    'fruit-fly': ('flybase',),
    'yeast': ('sgd',),
    'arabidopsis': ('ensembl_plants', 'tair'),
}
REVISION = 'direct-joined-v2'


def table(path):
    with Path(path).open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def aliases(identity):
    """A source lacking a version can join the current ID only with exact sequence identity."""
    return {identity, re.sub(r'\.\d+$', '', identity)} - {''}


def explicit_source_aliases(path):
    """Read declared accession cross-references, including SGD's explicit Source/Acc field."""
    opener = gzip.open if str(path).endswith('.gz') else open
    result = defaultdict(set)
    with opener(path, 'rt') as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            values = line.rstrip('\r\n').split('\t')
            if len(values) != 9:
                raise ValueError('Direct source GFF3 requires nine columns')
            attrs = dict(piece.split('=', 1) for piece in values[8].split(';') if '=' in piece)
            if not attrs.get('ID', '').startswith('gene:'):
                continue
            gene = attrs.get('gene_id') or attrs['ID'].removeprefix('gene:')
            declared = re.findall(r'\[Source:([^;\]]+);Acc:([^\]]+)\]', unquote(attrs.get('description', '')))
            declared += [tuple(entry.split(':', 1)) for entry in unquote(attrs.get('Dbxref', '')).split(',') if ':' in entry]
            for provider, accession in declared:
                if provider.lower() in PROVIDERS:
                    result[gene].add((provider.upper(), accession))
    return result


def annotation_index(rows, assembly, source_aliases=None):
    index = defaultdict(list)
    for row in rows:
        if row['location_kind'] != 'genomic' or row['assembly'] != assembly:
            raise ValueError('Direct source join requires selected-assembly genomic annotations')
        for alias in aliases(row['reference_id']) | aliases(row.get('gene_id', '')):
            index[alias].append(row)
        for gene in aliases(row.get('gene_id', '')):
            for provider, accession in (source_aliases or {}).get(gene, ()):
                index[provider+'::'+accession].append(row)
    return index


def exact_matches(index, accession, sequence_sha256, provider=None):
    """A known but different accession version must never match through its basename."""
    candidates = [*index.get(accession, ()), *index.get(str(provider)+'::'+accession, ())]
    return [row for row in candidates if row['reference_sha256'] == sequence_sha256]


def coordinate_key(row):
    return row['chrom'], row['strand'], row['exon_blocks'], row['assembly']


def merged_coordinates(original, joined):
    """Keep all verified loci; RNA-reference fallbacks survive only without any genomic locus."""
    genomic = {}
    for row in [*original, *joined]:
        if row['location_kind'] == 'genomic':
            key=coordinate_key(row)
            if key not in genomic:
                genomic[key]=dict(row)
            else:
                # A pre-existing RNAcentral locus must not discard the direct
                # source transcript/gene evidence for that identical locus.
                previous=genomic[key]
                evidence=json.loads(previous.get('direct_source_annotations') or '[]')
                evidence+=json.loads(row.get('direct_source_annotations') or '[]')
                if evidence:
                    unique={json.dumps(item,sort_keys=True):item for item in evidence}
                    combined=[unique[name] for name in sorted(unique)]
                    previous['direct_source_annotations']=json.dumps(combined,sort_keys=True)
                    representative=min(combined,key=lambda item:(item['reference_id'],item['provider'],item['accession']))
                    previous.update(source_reference_id=representative['reference_id'],source_provider=representative['provider'],
                                    source_gene_id=representative['gene_id'],source_rna_name=representative['rna_name'],
                                    source_rna_type=representative['rna_type'])
    return list(genomic.values()) if genomic else original


def prepare(species, stage, sources):
    name = species['species']
    base = stage/'result/common/rnacentral/direct-v3'/name
    ensembl = stage/'result/common/ensembl'/builder.ensembl.PREPARATION_REVISION/name
    native_report = json.loads((base/'complete.json').read_text())
    direct_report = json.loads((ensembl/'complete.json').read_text())
    if native_report['assembly'] != species['assembly'] or direct_report['assembly'] != species['assembly']:
        raise ValueError('Prepared annotation assembly differs from selected species')
    paths = {}
    hashes = {}
    providers = tuple(p for p in COORDINATE_PROVIDERS[name] if 'rnacentral-mapping-'+p in sources)
    for provider in providers:
        paths[provider], hashes[provider] = builder.ensembl.validated_source('rnacentral-mapping-'+provider, stage, sources)
    for role in ('reference.sqlite', 'rna.fa', 'rna_catalog.tsv', 'rna_coordinates.tsv'):
        actual = builder.ensembl.digest(base/role)
        if actual != native_report['artifacts'][role]['sha256']:
            raise ValueError('RNAcentral base artifact changed: '+role)
        hashes['base/'+role] = actual
    actual = builder.ensembl.digest(ensembl/'rna_coordinates.tsv')
    if actual != direct_report['artifacts']['rna_coordinates.tsv']['sha256']:
        raise ValueError('Ensembl direct exon annotation changed')
    hashes['ensembl/rna_coordinates.tsv'] = actual
    source_gff = None
    if 'ensembl-'+name+'-gff3' in sources:
        source_gff, hashes['ensembl/source_gff3'] = builder.ensembl.validated_source('ensembl-'+name+'-gff3', stage, sources)
        if hashes['ensembl/source_gff3'] != direct_report['source_sha256']['gff3']:
            raise ValueError('Source accession cross-references must use the same prepared annotation GFF3')
    identity = dict(species=name, assembly=species['assembly'], taxids=sorted({species['taxid'], *species.get('annotation_taxids', ())}),
                    coordinate_providers=list(providers), inputs=hashes,
                    preparation_script_sha256=builder.ensembl.digest(Path(__file__)))
    output = stage/'result/common/rnacentral'/REVISION/name
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (output/'complete.json').is_file():
            return builder.verify(output, identity)
        if output.exists():
            raise ValueError('Incomplete source join requires inspection: '+str(output))
        temporary = Path(tempfile.mkdtemp(prefix=name+'-', dir=output.parent))
        annotations = annotation_index(table(ensembl/'rna_coordinates.tsv'), species['assembly'],
                                       explicit_source_aliases(source_gff) if source_gff else None)
        joins = defaultdict(dict)
        counts = Counter()
        audit_fields = ['reference_id', 'provider', 'source_accession', 'source_taxid', 'status', 'selected_annotation_ids']
        with sqlite3.connect('file:'+str(base/'reference.sqlite')+'?mode=ro', uri=True) as connection, (temporary/'source-join-audit.tsv').open('w') as audit_out:
            audit = csv.DictWriter(audit_out, fieldnames=audit_fields, delimiter='\t', lineterminator='\n')
            audit.writeheader()
            for provider, path in paths.items():
                with path.open() as stream:
                    for values in csv.reader(stream, delimiter='\t'):
                        if len(values) == 5:
                            values.append('')  # SGD omits the optional source name column.
                        if len(values) != 6:
                            raise ValueError('Official provider mapping requires five or six fields: '+provider)
                        urs, declared, accession, taxid, _, _ = values
                        if int(taxid) not in identity['taxids']:
                            continue
                        if not re.fullmatch('URS[0-9A-F]{10}', urs) or declared != provider.upper():
                            raise ValueError('Unexpected official provider identity: '+provider)
                        reference_id = urs+'_'+str(species['taxid'])
                        sequence = connection.execute('SELECT sequence_sha256,exclusion_reason FROM sequence WHERE reference_id=?', (reference_id,)).fetchone()
                        matched = []
                        if sequence is None:
                            status = 'provider_record_absent_from_species_fasta'
                        elif sequence[1]:
                            status = 'source_sequence_excluded_non_iupac'
                        elif accession not in annotations and declared+'::'+accession not in annotations:
                            status = 'source_accession_absent_from_selected_annotation'
                        else:
                            matched = exact_matches(annotations, accession, sequence[0], declared)
                            status = 'joined_exact_source_identity_and_sequence' if matched else 'source_identity_present_but_full_sequence_differs'
                        counts[status] += 1
                        audit.writerow(dict(reference_id=reference_id, provider=declared, source_accession=accession,
                                            source_taxid=taxid, status=status, selected_annotation_ids=json.dumps(sorted({r['reference_id'] for r in matched}))))
                        for row in matched:
                            key = coordinate_key(row)
                            record = dict(row)
                            record.update(reference_id=reference_id, reference_role='rnacentral', source_reference_id=row['reference_id'],
                                          source_provider=declared, source='RNAcentral 28.0 '+declared+' accession '+accession+'; '+row['source'],
                                          location_scope='Direct source identity and identical full RNA sequence', reason='')
                            record.update(source_gene_id=row.get('gene_id',''),source_rna_name=row['rna_name'],source_rna_type=row['rna_type'],
                                          direct_source_annotations=json.dumps([dict(provider=declared,accession=accession,
                                              reference_id=row['reference_id'],gene_id=row.get('gene_id',''),
                                              rna_name=row['rna_name'],rna_type=row['rna_type'],source=row['source'])],sort_keys=True))
                            joins[reference_id][key]=merged_coordinates([joins[reference_id][key]],[record])[0] if key in joins[reference_id] else record

        groups = iter(groupby(table(base/'rna_coordinates.tsv'), key=lambda row: row['reference_id']))
        current_id, current = next(groups, (None, ()))
        current = list(current)
        fields = next(table(base/'rna_coordinates.tsv')).keys()
        coord_fields = list(dict.fromkeys([*fields,'source_reference_id','source_provider','source_gene_id',
                                          'source_rna_name','source_rna_type','direct_source_annotations']))
        catalog_fields = list(next(table(base/'rna_catalog.tsv')).keys()) + ['original_rna_type', 'original_reason', 'direct_join_state']
        with (temporary/'rna_coordinates.tsv').open('w') as coord_out, (temporary/'rna_catalog.tsv').open('w') as cat_out:
            coords = csv.DictWriter(coord_out, fieldnames=coord_fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
            catalog = csv.DictWriter(cat_out, fieldnames=catalog_fields, delimiter='\t', lineterminator='\n')
            coords.writeheader(); catalog.writeheader()
            for record in table(base/'rna_catalog.tsv'):
                reference_id = record['reference_id']
                original = current if current_id == reference_id else []
                if original:
                    current_id, values = next(groups, (None, ()))
                    current = list(values)
                eligible = record['alignment_eligible'] == 'True'
                if eligible and not original:
                    raise ValueError('Eligible RNAcentral reference lacks base annotation: '+reference_id)
                joined = list(joins.get(reference_id, {}).values())
                merged = merged_coordinates(original, joined)
                original_genomic=[r for r in original if r['location_kind']=='genomic']
                original_loci={coordinate_key(r) for r in original_genomic}
                had_genomic = bool(original_loci)
                genomic = sum(r['location_kind'] == 'genomic' for r in merged)
                record['original_rna_type'] = record['rna_type']
                record['original_reason'] = record['reason']
                record['direct_join_state'] = 'supplemented' if joined else 'no_sequence_verified_source_join'
                if record['rna_type'] == 'unclassified_RNA' and joined:
                    types = {row['rna_type'] for row in joined}
                    if len(types) == 1:
                        record['rna_type'] = next(iter(types))
                        counts['unclassified_type_resolved_from_direct_source'] += 1
                    else:
                        counts['direct_source_type_conflict_retained_unclassified'] += 1
                record['valid_genomic_occurrences'] = str(genomic)
                if genomic:
                    record['reason'] = ''
                counts['source_sequences'] += 1
                counts['sequences_with_genomic_annotation'] += bool(genomic)
                counts['newly_genomic_sequences'] += bool(genomic and not had_genomic)
                counts['original_genomic_source_rows']+=len(original_genomic)
                counts['original_unique_genomic_loci']+=len(original_loci)
                counts['duplicate_genomic_source_rows_collapsed']+=len(original_genomic)-len(original_loci)
                counts['additional_genomic_occurrences'] += genomic-len(original_loci)
                catalog.writerow(record)
                for row in merged:
                    row = dict(row, rna_name=record['rna_name'], rna_type=record['rna_type'])
                    coords.writerow(row)
        if current_id is not None:
            raise ValueError('Source coordinates contain identities absent from the full catalog')
        builder.link_file(base/'rna.fa', temporary/'rna.fa')
        builder.link_file(base/'reference.sqlite', temporary/'reference.sqlite')
        # Exact duplicate positions share one display row, while every native
        # source occurrence and its provenance remain available byte for byte.
        builder.link_file(base/'rna_coordinates.tsv',temporary/'rna_coordinates.original.tsv')
        builder.link_file(base/'rna_catalog.tsv',temporary/'rna_catalog.original.tsv')
        report = dict(status='prepared', preparation_revision=REVISION, species=name, assembly=species['assembly'],
                      identity=identity, counts=dict(counts), completed_at=datetime.now(timezone.utc).isoformat(),
                      source_policy='Exact provider accession, selected taxonomy and identical complete sequence SHA; all direct exon loci retained; no genome alignment',
                      artifacts=builder.artifacts(temporary))
        (temporary/'complete.json').write_text(json.dumps(report, indent=2)+'\n')
        temporary.rename(output)
        print(json.dumps({k: v for k, v in report.items() if k not in {'identity', 'artifacts'}}), flush=True)
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species', action='append', required=True)
    args = parser.parse_args()
    species = {row['species']: row for row in json.loads((MAIN/'config/species.json').read_text())}
    sources = {row['id']: row for row in json.loads((MAIN/'config/sources.json').read_text())['sources']}
    for name in args.species:
        prepare(species[name], Path(__file__).resolve().parents[1], sources)


if __name__ == '__main__':
    main()
