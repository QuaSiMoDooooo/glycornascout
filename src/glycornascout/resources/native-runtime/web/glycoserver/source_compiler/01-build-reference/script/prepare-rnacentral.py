#!/usr/bin/env python3
# Purpose: Prepare complete RNAcentral libraries with verified direct genomic occurrences and provider identities
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Source preparation only; never use candidate/sample results or align sequences to a genome."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import sqlite3
import sys
import tempfile

import pysam

MAIN = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(MAIN / 'src'))
from reference_model import Locus, bed12_locus, direct_reason, normalize_sequence, sequence_digest
from genome_aliases import assembly_aliases

_spec = importlib.util.spec_from_file_location('unified_ensembl_preparation', Path(__file__).with_name('prepare-ensembl.py'))
ensembl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ensembl)
REVISION = 'direct-v3'
PROVIDER_ORDER = {'MIRBASE': 0, 'GTRNADB': 1, 'REFSEQ': 2, 'RFAM': 3}


def source_bed_blocks(fields, assembly):
    """Retain unusable source occurrences without manufacturing corrected exons."""
    reasons = {
        'Invalid or overlapping genomic exon blocks': 'invalid_source_bed12_overlapping_or_nonpositive_exons',
        'BED12 exon outside source span': 'invalid_source_bed12_exon_outside_declared_span',
        'BED12 exon count mismatch': 'invalid_source_bed12_exon_count_mismatch',
        'BED12 source bounds differ from exon bounds': 'invalid_source_bed12_bounds_differ_from_exons',
    }
    try:
        locus = bed12_locus(fields, assembly, 'RNAcentral 28.0 BED12')
    except ValueError as error:
        if str(error) not in reasons:
            raise
        return (), reasons[str(error)]
    return locus.blocks, ''


def database(path):
    connection = sqlite3.connect(path)
    connection.execute('PRAGMA journal_mode=DELETE')
    connection.execute('PRAGMA synchronous=FULL')
    return connection


def prepare_experts(stage, sources, taxids):
    root = stage / 'result/common/rnacentral' / REVISION / 'providers'
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        inputs, hashes = {}, {}
        for provider in ('mirbase', 'gtrnadb', 'refseq', 'rfam'):
            if 'rnacentral-mapping-' + provider not in sources:
                continue
            inputs[provider], hashes[provider] = ensembl.validated_source('rnacentral-mapping-' + provider, stage, sources)
        if (root / 'complete.json').is_file():
            report = json.loads((root / 'complete.json').read_text())
            if report['source_sha256'] != hashes or report['taxids'] != sorted(taxids):
                raise ValueError('RNAcentral provider selection changed; use a new revision')
            if ensembl.digest(root / 'providers.sqlite') != report['sqlite_sha256']:
                raise ValueError('RNAcentral provider database changed')
            return root / 'providers.sqlite', report
        if root.exists():
            raise ValueError('Incomplete provider preparation requires inspection: ' + str(root))
        temporary = Path(tempfile.mkdtemp(prefix='providers-', dir=root.parent))
        counts = Counter()
        with database(temporary / 'providers.sqlite') as conn:
            # Rfam may link the same URS/family through distinct source occurrences.
            # Preserve those records; accession alone is not a unique source identity.
            conn.execute('CREATE TABLE expert (urs TEXT, taxid INTEGER, provider TEXT, accession TEXT, rna_type TEXT, name TEXT, PRIMARY KEY (urs,taxid,provider,accession,rna_type,name)) WITHOUT ROWID')
            for provider, path in inputs.items():
                batch = []
                with path.open(encoding='utf-8') as stream:
                    for line in stream:
                        row = line.rstrip('\r\n').split('\t')
                        if len(row) != 6:
                            raise ValueError('RNAcentral provider map requires six fields: ' + provider)
                        taxid = int(row[3])
                        if taxid not in taxids:
                            continue
                        if row[1] != provider.upper() or not re.fullmatch(r'URS[0-9A-F]{10}', row[0]):
                            raise ValueError('Unexpected provider identity: ' + provider)
                        batch.append((row[0], taxid, row[1], row[2], row[4], row[5]))
                        counts[provider] += 1
                        if len(batch) >= 5000:
                            conn.executemany('INSERT INTO expert VALUES (?,?,?,?,?,?)', batch)
                            batch.clear()
                conn.executemany('INSERT INTO expert VALUES (?,?,?,?,?,?)', batch)
            conn.execute('CREATE INDEX accession_lookup ON expert(provider,accession,taxid)')
        report = dict(source_sha256=hashes, taxids=sorted(taxids), provider_counts=dict(counts),
                      sqlite_sha256=ensembl.digest(temporary / 'providers.sqlite'))
        (temporary / 'complete.json').write_text(json.dumps(report, indent=2) + '\n')
        temporary.rename(root)
        return root / 'providers.sqlite', report


def source_identity(value, taxid, annotation_taxids=()):
    match = re.fullmatch(r'(URS[0-9A-F]{10})_(\d+)', value)
    if match is None or int(match[2]) not in {taxid,*annotation_taxids}:
        raise ValueError('RNAcentral reference taxonomy/identity mismatch: ' + value)
    return match[1]


def compatible_assembly(source, selected):
    # GRCh38 patch releases share the reference chromosome coordinate system.
    # Every occurrence must still match the actual selected genome sequence.
    return source == selected or (source == 'GRCh38' and selected == 'GRCh38.p14')


def prepare_species(spec, stage, sources, providers, provider_report, ensembl_root):
    species, taxid = spec['species'], int(spec['taxid'])
    root = stage / 'result/common/rnacentral' / REVISION / species
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        inputs, hashes = {}, {}
        for role in ('sequences', 'bed'):
            inputs[role], hashes[role] = ensembl.validated_source('rnacentral-' + species + '-' + role, stage, sources)
        inputs['assembly_report'], hashes['assembly_report'] = ensembl.validated_source('ncbi-' + species + '-assembly-report', stage, sources)
        genome_report = json.loads((ensembl_root / 'complete.json').read_text())
        if genome_report['assembly_accession'] != spec['assembly_accession']:
            raise ValueError('Prepared genome has the wrong assembly accession')
        hashes['genome'] = genome_report['artifacts']['genome.fa']['sha256']
        if ensembl.digest(ensembl_root/'genome.fa')!=hashes['genome']:
            raise ValueError('Prepared genome content changed')
        hashes['providers'] = provider_report['sqlite_sha256']
        if (root / 'complete.json').is_file():
            report = json.loads((root / 'complete.json').read_text())
            if report['source_sha256'] != hashes:
                raise ValueError('RNAcentral source revision changed')
            for entry in report['artifacts'].values():
                if ensembl.digest(root / entry['path']) != entry['sha256']:
                    raise ValueError('Prepared RNAcentral artifact changed: ' + entry['path'])
            return report
        if root.exists():
            raise ValueError('Incomplete RNAcentral preparation requires inspection: ' + str(root))
        temporary = Path(tempfile.mkdtemp(prefix=species + '-', dir=root.parent))
        counts, types, reasons = Counter(), Counter(), Counter()
        with database(temporary / 'reference.sqlite') as conn, pysam.FastaFile(str(ensembl_root / 'genome.fa')) as genome:
            conn.execute('CREATE TABLE sequence (reference_id TEXT PRIMARY KEY, urs TEXT, sequence TEXT, sequence_sha256 TEXT, description TEXT, exclusion_reason TEXT) WITHOUT ROWID')
            conn.execute('CREATE TABLE occurrence (reference_id TEXT, source_chrom TEXT, source_start INTEGER, source_end INTEGER, strand TEXT, blocks TEXT, rna_type TEXT, provider TEXT, reason TEXT, source_reference_id TEXT)')
            conn.execute('ATTACH DATABASE ? AS providers', (str(providers),))
            lengths = dict(zip(genome.references, genome.lengths))
            aliases = assembly_aliases(inputs['assembly_report'], lengths, spec['assembly_accession'])
            for header, sequence in ensembl.fasta(inputs['sequences'],strict=False):
                identity = header.split()[0]
                urs = source_identity(identity, taxid)
                invalid=''.join(sorted(set(re.sub('[ACGTNRYKMSWBDHV]','',sequence))))
                excluded='source_sequence_contains_non_iupac_residues:'+invalid if invalid else 'source_sequence_is_empty' if not sequence else ''
                conn.execute('INSERT INTO sequence VALUES (?,?,?,?,?,?)', (identity, urs, sequence, hashlib.sha256(sequence.encode('ascii')).hexdigest(), header.partition(' ')[2], excluded))
                counts['source_sequences'] += 1
                counts['reference_sequences'] += not bool(excluded)
                counts['excluded_non_alignable_source_sequences'] += bool(excluded)
                if counts['source_sequences'] % 100000 == 0:
                    conn.commit()
            source_assembly = sources['rnacentral-' + species + '-bed']['assembly']
            with gzip.open(inputs['bed'], 'rt') as stream, (temporary/'invalid_source_annotations.tsv').open('w') as invalid_out:
                invalid = csv.DictWriter(invalid_out, fieldnames=['source_line','source_reference_id','reason','raw_bed_fields_json'], delimiter='\t', lineterminator='\n')
                invalid.writeheader()
                batch = []
                for source_line, line in enumerate(stream, 1):
                    values = line.rstrip('\r\n').split('\t')
                    if len(values) < 15:
                        raise ValueError('RNAcentral BED must retain the RNA type and provider fields')
                    urs=source_identity(values[3], taxid, spec.get('annotation_taxids',()))
                    identity=urs+'_'+str(taxid)
                    blocks, reason = source_bed_blocks(values, source_assembly)
                    if reason:
                        invalid.writerow(dict(source_line=source_line,source_reference_id=values[3],reason=reason,raw_bed_fields_json=json.dumps(values)))
                        counts['invalid_source_annotation_occurrences'] += 1
                    elif not compatible_assembly(source_assembly, spec['assembly']):
                        reason = 'source_assembly_differs_from_selected_genome'
                    elif values[0] not in aliases:
                        reason = 'source_contig_absent_from_selected_genome'
                    batch.append((identity, values[0], int(values[1]), int(values[2]), values[5],
                                  json.dumps(blocks), values[13], values[14], reason,values[3]))
                    counts['source_occurrences'] += 1
                    if len(batch) >= 5000:
                        conn.executemany('INSERT INTO occurrence VALUES (?,?,?,?,?,?,?,?,?,?)', batch)
                        batch.clear()
                conn.executemany('INSERT INTO occurrence VALUES (?,?,?,?,?,?,?,?,?,?)', batch)
            conn.execute('CREATE INDEX occurrence_identity ON occurrence(reference_id)')
            counts['occurrences_without_fasta'] = conn.execute('SELECT COUNT(*) FROM occurrence LEFT JOIN sequence USING(reference_id) WHERE sequence.reference_id IS NULL').fetchone()[0]
            with (temporary / 'rna.fa').open('w') as fasta_out, (temporary / 'rna_coordinates.tsv').open('w') as coord_out, \
                 (temporary / 'rna_catalog.tsv').open('w') as catalog_out, (temporary / 'source_occurrences.tsv').open('w') as source_out, \
                 (temporary / 'chromosome_aliases.tsv').open('w') as alias_out:
                coord_fields = ['reference_id','reference_role','reference_sha256','rna_name','rna_type','sequence_length','chrom','start_0','end_exclusive','strand','assembly','location_kind','location_scope','exon_blocks','source','reason']
                coordinates = csv.DictWriter(coord_out, fieldnames=coord_fields, delimiter='\t', lineterminator='\n'); coordinates.writeheader()
                catalog = csv.DictWriter(catalog_out, fieldnames=['reference_id','sequence_sha256','sequence_length','rna_name','rna_type','all_rna_types','provider_records','valid_genomic_occurrences','alignment_eligible','reason'], delimiter='\t',lineterminator='\n'); catalog.writeheader()
                occurrences = csv.DictWriter(source_out, fieldnames=['reference_id','source_reference_id','source_chrom','start_0','end_exclusive','strand','source_assembly','exon_blocks','rna_type','provider','reason'],delimiter='\t',lineterminator='\n'); occurrences.writeheader()
                alias_out.write('source_name\tgenome_contig\n')
                for alias, canonical in sorted(aliases.items()):alias_out.write(alias+'\t'+canonical+'\n')
                for identity, urs, sequence, sequence_sha, description, excluded in conn.execute('SELECT * FROM sequence ORDER BY reference_id'):
                    allowed_taxids=[taxid,*spec.get('annotation_taxids',())]
                    expert_rows = list(conn.execute('SELECT provider,accession,rna_type,name FROM providers.expert WHERE urs=? AND taxid IN ('+','.join('?' for _ in allowed_taxids)+')',(urs,*allowed_taxids)))
                    expert_rows.sort(key=lambda x:(PROVIDER_ORDER[x[0]],x[1],x[2],x[3]))
                    native = list(conn.execute('SELECT * FROM occurrence WHERE reference_id=? ORDER BY source_chrom,source_start,source_end,strand',(identity,)))
                    declared_types = {x[2] for x in expert_rows if x[2]} | {x[6] for x in native if x[6]}
                    primary_type = next((x[2] for x in expert_rows if x[2]), min(declared_types) if declared_types else 'unclassified_RNA')
                    name = next((x[3] or x[1] for x in expert_rows if x[3] or x[1]), description or identity)
                    types[primary_type] += 1
                    valid, rejected = [], set()
                    for _, chrom, first, last, strand, encoded, kind, provider, reason,source_reference in native:
                        reason=excluded or reason
                        blocks = tuple(tuple(x) for x in json.loads(encoded))
                        if not reason:
                            locus = Locus(aliases[chrom], strand, blocks, spec['assembly'], 'RNAcentral 28.0 BED12')
                            reason = direct_reason(locus,len(sequence),spec['assembly'],lengths)
                            if not reason and normalize_sequence(locus.sequence(genome)) != sequence:
                                reason = 'source_rna_sequence_differs_from_direct_spliced_genome'
                            if not reason:valid.append(locus)
                        occurrences.writerow(dict(reference_id=identity,source_reference_id=source_reference,source_chrom=chrom,start_0=first,end_exclusive=last,strand=strand,source_assembly=source_assembly,
                                                  exon_blocks=encoded,rna_type=kind,provider=provider,reason=reason))
                        if reason:rejected.add(reason); counts['rejected_occurrences'] += 1
                    reason = excluded or ('' if valid else ';'.join(sorted(rejected)) if rejected else 'no_direct_genomic_annotation_in_rnacentral_release_for_species')
                    if not valid:reasons[reason] += 1
                    counts['sequences_with_valid_genomic_coordinates'] += bool(valid)
                    counts['valid_genomic_occurrences'] += len(valid)
                    if not excluded:fasta_out.write('>'+identity+'\n'+sequence+'\n')
                    catalog.writerow(dict(reference_id=identity,sequence_sha256=sequence_sha,sequence_length=len(sequence),rna_name=name,rna_type=primary_type,
                                          all_rna_types=json.dumps(sorted(declared_types)),provider_records=json.dumps(expert_rows,ensure_ascii=False),valid_genomic_occurrences=len(valid),alignment_eligible=not bool(excluded),reason=reason))
                    if excluded:continue
                    for locus in valid or [None]:
                        coordinates.writerow(dict(reference_id=identity,reference_role='rnacentral',reference_sha256=sequence_sha,rna_name=name,rna_type=primary_type,sequence_length=len(sequence),
                                                  chrom=locus.chrom if locus else identity,start_0=locus.blocks[0][0] if locus else 0,end_exclusive=locus.blocks[-1][1] if locus else len(sequence),
                                                  strand=locus.strand if locus else '+',assembly=spec['assembly'] if locus else 'RNAcentral 28.0 RNA',location_kind='genomic' if locus else 'rna_reference',
                                                  location_scope='Direct spliced RNAcentral occurrence' if locus else 'Full RNA reference sequence',exon_blocks=json.dumps(locus.blocks) if locus else '',
                                                  source='RNAcentral 28.0 BED12' if locus else 'RNAcentral 28.0 species FASTA',reason=reason))
        report = dict(status='prepared',preparation_revision=REVISION,species=species,assembly=spec['assembly'],source_sha256=hashes,counts=dict(counts),type_counts=dict(types),
                      unresolved_reasons=dict(reasons),completed_at=datetime.now(timezone.utc).isoformat(),artifacts={})
        for path in sorted(temporary.iterdir()):
            if path.is_file():report['artifacts'][path.name]=dict(path=path.name,bytes=path.stat().st_size,sha256=ensembl.digest(path))
        (temporary/'complete.json').write_text(json.dumps(report,indent=2)+'\n')
        temporary.rename(root)
        print(json.dumps({k:v for k,v in report.items() if k!='artifacts'}),flush=True)
        return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species',action='append',required=True)
    args=parser.parse_args()
    stage=Path(__file__).resolve().parents[1]
    sources={row['id']:row for row in json.loads((MAIN/'config/sources.json').read_text())['sources']}
    species={row['species']:row for row in json.loads((MAIN/'config/species.json').read_text())}
    providers,report=prepare_experts(stage,sources,{taxid for x in species.values() if x['core'] for taxid in [int(x['taxid']),*x.get('annotation_taxids',())]})
    for name in args.species:
        if not species[name]['core']:parser.error('RNAcentral preparation currently covers the seven core species')
        prepare_species(species[name],stage,sources,providers,report,stage/'result/common/ensembl'/ensembl.PREPARATION_REVISION/name)


if __name__=='__main__':
    main()
