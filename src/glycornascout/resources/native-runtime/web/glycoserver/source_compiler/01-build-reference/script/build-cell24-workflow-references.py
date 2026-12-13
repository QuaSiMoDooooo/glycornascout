#!/usr/bin/env python3
# Purpose: Build complete Cell24 span-plus-50 references with stable source identities and current precursor rRNA records
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-30
"""Preserve native flanked genomic targets; never inspect sample candidates."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import pysam

spec = importlib.util.spec_from_file_location('cell24_reference_dependencies', Path(__file__).with_name('build-ev-workflow-references.py'))
ev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ev)
builder = ev.builder
spec = importlib.util.spec_from_file_location('cell24_direct_source_joins', Path(__file__).with_name('join-direct-source-annotations.py'))
direct = importlib.util.module_from_spec(spec)
spec.loader.exec_module(direct)
REVISION = 'span50-v1'
EXCLUDED = {'lncrna', 'pirna', 'misc', 'misc_rna'}
FIELDS = ['reference_id', 'RNAname', 'type', 'rna_name', 'chrom', 'start_0', 'end_exclusive',
          'strand', 'length', 'sequence_sha256', 'assembly', 'location_kind', 'location_scope',
          'source_id', 'source_rna_sha256', 'extraction_rule', 'source_annotations',
          'exon_blocks', 'reference_rank', 'canonical_reference_id', 'canonical_rna_name', 'alternate_reference_ids', 'reason']


def precursors(path, expected_accessions, species):
    """Read explicit RefSeq versions; a chromosome label is not a genomic interval."""
    from Bio import SeqIO
    result = []; seen = set()
    for record in SeqIO.parse(path, 'genbank'):
        if record.id in seen or record.id not in expected_accessions:
            raise ValueError('Unexpected or duplicate precursor accession: '+record.id)
        seen.add(record.id)
        source = [f for f in record.features if f.type == 'source']
        taxids = {int(x.partition(':')[2]) for f in source for x in f.qualifiers.get('db_xref', []) if x.startswith('taxon:')}
        if len(taxids) != 1:
            raise ValueError('Precursor requires one explicit NCBI source taxonomy: '+record.id)
        if not any(f.type in {'rRNA', 'misc_RNA', 'precursor_RNA', 'ncRNA'} for f in record.features):
            raise ValueError('Precursor lacks an RNA feature: '+record.id)
        if not re.search(r'pre[- ]ribosomal|pre[- ]rRNA', record.description, re.I):
            raise ValueError('Selected RefSeq is not a declared precursor rRNA: '+record.id)
        if not (taxids & {species['taxid'], *species.get('annotation_taxids', [])}):
            continue
        sequence = builder.ensembl.normalize_sequence(str(record.seq))
        if any(f.type == 'source' and (int(f.location.start) != 0 or int(f.location.end) != len(sequence)) for f in source):
            raise ValueError('Precursor source does not cover the complete record: '+record.id)
        genes = sorted({g for f in record.features for g in f.qualifiers.get('gene', [])})
        accessions = sorted({tuple(x.split(':', 1)) for f in record.features for x in f.qualifiers.get('db_xref', [])
                             if ':' in x and x.split(':', 1)[0].lower() in direct.PROVIDERS})
        result.append(dict(accession=record.id, sequence=sequence, rna_name=genes[0] if genes else record.id,
                           description=record.description, taxid=next(iter(taxids)),
                           source_qualifiers=[f.qualifiers for f in source], source_accessions=accessions,
                           ncbi_comment=record.annotations.get('comment', ''),
                           reason='NCBI RNA record has no exact same-assembly genomic interval in the selected direct annotation sources'))
    if seen != set(expected_accessions):
        raise ValueError('Precursor download does not cover all pinned versions')
    return result


def join_precursors(records, annotations, assembly, aliases=None):
    """Use declared FlyBase/SGD accessions plus full sequence identity, never names."""
    rows = [row for row in annotations if row['location_kind'] == 'genomic' and row['assembly'] == assembly]
    index = direct.annotation_index(rows, assembly, aliases)
    result = []
    for record in records:
        sequence_sha = builder.ensembl.sequence_digest(record['sequence'])
        matches = {}; known = False
        for provider, accession in record.get('source_accessions', []):
            known |= bool(index.get(accession) or index.get(provider.upper()+'::'+accession))
            for row in direct.exact_matches(index, accession, sequence_sha, provider.upper()):
                if int(row['sequence_length']) != len(record['sequence']):
                    raise ValueError('Precursor direct source hash/length disagree')
                matches[direct.coordinate_key(row)] = row
        reason = '' if matches else 'declared_source_accession_has_no_full_sequence_match_in_selected_annotation' if known else record['reason']
        result.append(dict(record, genomic_occurrences=[matches[k] for k in sorted(matches)], reason=reason))
    return result


def target_records(catalog, coordinates, genome, assembly, extra=()):
    """Use continuous spans, not spliced mature sequence, exactly as Cell24 does."""
    lengths = dict(zip(genome.references, genome.lengths))
    selected = {}; decisions = {}; counts = Counter()
    for row in catalog:
        identity = row['reference_id']
        if identity in decisions:
            raise ValueError('Duplicate whole-library Cell24 source identity: '+identity)
        excluded = row['rna_type'].lower() in EXCLUDED
        reason = 'outside_native_cell24_rna_types' if excluded else row.get('reason', '')
        decisions[identity] = dict(reference_id=identity, rna_type=row['rna_type'], rna_name=row['rna_name'],
                                   included='False', reason=reason, rejected_occurrence_reasons='[]')
        counts['whole_source_rnas'] += 1
        if not excluded:
            selected[identity] = row
    targets = {}; rejected = defaultdict(set); admitted = set()
    for coordinate in coordinates:
        identity = coordinate['reference_id']; original = selected.get(identity)
        if original is None:
            continue
        if coordinate['reference_sha256'] != original['sequence_sha256'] or int(coordinate['sequence_length']) != int(original['sequence_length']):
            raise ValueError('Cell24 source coordinate identity differs from the full catalog: '+identity)
        if coordinate['location_kind'] != 'genomic':
            rejected[identity].add(coordinate.get('reason') or 'no_direct_genomic_annotation')
            continue
        if coordinate['assembly'] != assembly:
            rejected[identity].add('source_assembly_differs_from_selected_genome')
            continue
        chrom = coordinate['chrom']; strand = coordinate['strand']
        if chrom not in lengths:
            raise ValueError('Verified Cell24 source contig absent from selected genome: '+identity)
        start, end = int(coordinate['start_0']), int(coordinate['end_exclusive'])
        if not 0 <= start < end <= lengths[chrom] or strand not in {'+', '-'}:
            raise ValueError('Invalid direct Cell24 source coordinate: '+identity)
        # The mature source exons remain evidence, but the alignment target is
        # the continuous genomic span plus 50 nt on each side, including introns.
        blocks = tuple(tuple(p) for p in json.loads(coordinate['exon_blocks']))
        locus = ev.builder.ensembl.Locus(chrom, strand, blocks, assembly, coordinate['source'])
        if locus.blocks[0][0] != start or locus.blocks[-1][1] != end:
            raise ValueError('Cell24 direct exon blocks do not span the source interval: '+identity)
        if locus.sequence_length != int(original['sequence_length']) or builder.ensembl.sequence_digest(locus.sequence(genome)) != original['sequence_sha256']:
            raise ValueError('Cell24 direct source sequence does not match the selected genome: '+identity)
        left, right = max(0, start-50), min(lengths[chrom], end+50)
        target = builder.ensembl.Locus(chrom, strand, ((left, right),), assembly, coordinate['source'])
        sequence = target.sequence(genome)
        key = (identity, chrom, left, right, strand)
        source = {k: coordinate.get(k, '') for k in ('source', 'source_reference_id', 'source_provider', 'source_gene_id', 'source_rna_name', 'direct_source_annotations', 'exon_blocks')}
        if key in targets:
            targets[key]['source_annotations'].append(source)
            counts['duplicate_native_spans_collapsed'] += 1
            continue
        token = hashlib.sha256(json.dumps(key, separators=(',', ':')).encode()).hexdigest()[:24]
        rid = original['rna_type']+'__'+identity+'__span_'+token
        targets[key] = dict(reference_id=rid, RNAname=rid, type=original['rna_type'], rna_name=original['rna_name'],
            chrom=chrom, start_0=left, end_exclusive=right, strand=strand, length=len(sequence),
            sequence=sequence, sequence_sha256=builder.ensembl.sequence_digest(sequence), assembly=assembly,
            location_kind='genomic', location_scope='Direct genomic RNA span plus 50 nt flanks; introns retained',
            source_id=identity, source_rna_sha256=original['sequence_sha256'],
            extraction_rule='RNAcentral28_verified_span_plus50', source_annotations=[source], exon_blocks=json.dumps([[left, right]]), reason='')
        admitted.add(identity)
    for identity, original in selected.items():
        own = decisions[identity]
        own['included'] = str(identity in admitted)
        own['rejected_occurrence_reasons'] = json.dumps(sorted(rejected[identity]))
        own['reason'] = '' if identity in admitted else '; '.join(sorted(rejected[identity])) or own['reason'] or 'source_catalog_has_no_direct_coordinate_rows'
    records = list(targets.values())
    for record in extra:
        identity = record['accession']; sequence = record['sequence']
        rid = 'rRNA__pre_rRNA_'+identity
        occurrences = record.get('genomic_occurrences') or [None]
        for coordinate in occurrences:
            own_id = rid
            if coordinate is not None:
                token = hashlib.sha256(json.dumps(direct.coordinate_key(coordinate)).encode()).hexdigest()[:24]
                own_id += '__source_'+token
                locus = builder.ensembl.Locus(coordinate['chrom'], coordinate['strand'], tuple(tuple(x) for x in json.loads(coordinate['exon_blocks'])), assembly, coordinate['source'])
                if locus.sequence(genome) != sequence:
                    raise ValueError('Precursor direct genomic sequence verification failed: '+identity)
            records.append(dict(reference_id=own_id, RNAname=own_id, type='rRNA', rna_name=record['rna_name'],
            chrom=identity, start_0=0, end_exclusive=len(sequence), strand='+', length=len(sequence),
            sequence=sequence, sequence_sha256=builder.ensembl.sequence_digest(sequence), assembly='',
            location_kind='rna_reference', location_scope='Complete versioned NCBI RefSeq precursor RNA record',
            source_id=identity, source_rna_sha256=builder.ensembl.sequence_digest(sequence),
            extraction_rule='NCBI_RefSeq_full_record_no_genomic_flank', source_annotations=[record], exon_blocks='', reason=record['reason']))
            if coordinate is not None:
                records[-1].update(chrom=locus.chrom, start_0=locus.blocks[0][0], end_exclusive=locus.blocks[-1][1],
                    strand=locus.strand, assembly=assembly, location_kind='genomic', exon_blocks=json.dumps(locus.blocks),
                    location_scope='Complete RefSeq precursor; exact declared source accession and same-release genomic exons', reason='')
    ordered = sorted(records, key=lambda row: (row['extraction_rule'].startswith('NCBI'), row['source_id'], row['chrom'], row['start_0'], row['end_exclusive'], row['strand'], row['reference_id']))
    if len({r['reference_id'] for r in ordered}) != len(ordered):
        raise ValueError('Cell24 target identity collision')
    by_sequence = defaultdict(list)
    for rank, record in enumerate(ordered):
        record['reference_rank'] = rank
        by_sequence[record['sequence_sha256']].append(record)
    for group in by_sequence.values():
        if len({r['sequence'] for r in group}) != 1:
            raise ValueError('Cell24 full target sequence hash collision')
        primary = group[0]
        for record in group:
            record['canonical_reference_id'] = primary['reference_id']
            record['canonical_rna_name'] = primary['rna_name']
            record['alternate_reference_ids'] = json.dumps([r['reference_id'] for r in group if r is not primary])
            evidence = {json.dumps(value, sort_keys=True): value for value in record['source_annotations']}
            record['source_annotations'] = json.dumps([evidence[key] for key in sorted(evidence)], sort_keys=True)
            counts['target_records_'+record['type']] += 1
    counts.update(native_target_records=len(ordered), unique_target_sequences=len(by_sequence),
                  direct_source_rnas_included=len(admitted), precursor_records=len(extra),
                  precursor_genomic_records=sum(bool(r.get('genomic_occurrences')) for r in extra))
    return ordered, list(decisions.values()), dict(counts)


def source_library(species, stage, sources):
    name = species['species']; common = stage/'result/common'
    rna = common/'rnacentral/direct-joined-v2'/name
    ensembl = common/'ensembl'/builder.ensembl.PREPARATION_REVISION/name
    files = {}; hashes = {}
    for folder, names in [(rna, ('rna_catalog.tsv', 'rna_coordinates.tsv')), (ensembl, ('genome.fa', 'genome.fa.fai', 'annotation.gtf', 'rna_coordinates.tsv'))]:
        report = json.loads((folder/'complete.json').read_text())
        for filename in names:
            path = folder/filename; key = folder.parent.name+'/'+filename
            checksum = builder.ensembl.digest(path)
            if checksum != report['artifacts'][filename]['sha256']:
                raise ValueError('Prepared Cell24 source changed: '+str(path))
            files[folder.parent.name+'/'+filename] = path; hashes[key] = checksum
    precursor_path, hashes['precursor_records'] = builder.ensembl.validated_source('ncbi-cell24-precursor-records', stage, sources)
    source_gff = None
    genome_report = json.loads((ensembl/'complete.json').read_text())
    if 'ensembl-'+name+'-gff3' in sources:
        source_gff, hashes['source_gff3'] = builder.ensembl.validated_source('ensembl-'+name+'-gff3', stage, sources)
        if hashes['source_gff3'] != genome_report['source_sha256']['gff3']:
            raise ValueError('Precursor source alias GFF3 differs from the selected annotation release')
    reagent = stage.parent/'config/cell24-adapters.fa'
    if not reagent.is_file():
        raise FileNotFoundError('Cell24 method adapter FASTA absent: '+str(reagent))
    hashes['method_adapters'] = builder.ensembl.digest(reagent)
    expected = sources['ncbi-cell24-precursor-records']['accessions']
    identity = dict(species=name, assembly=species['assembly'], reference_snapshot=builder.SNAPSHOT,
                    source_sha256=hashes, script_sha256=builder.ensembl.digest(Path(__file__)),
                    policy=dict(flank_nt=50, extraction='continuous genomic span; introns retained; clipped at contig ends',
                                excluded_types=sorted(EXCLUDED), target_deduplication=False,
                                representative='stable whole-reference rank; full-target exact-sequence aliases retained'))
    root = common/'cell24'/REVISION/name; root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return root, builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete Cell24 source library requires inspection: '+str(root))
        temp = Path(tempfile.mkdtemp(prefix=name+'-', dir=root.parent))
        extra = precursors(precursor_path, expected, species)
        extra = join_precursors(extra, ev.table(files[builder.ensembl.PREPARATION_REVISION+'/rna_coordinates.tsv']),
                                species['assembly'], direct.explicit_source_aliases(source_gff) if source_gff else {})
        with pysam.FastaFile(str(files[builder.ensembl.PREPARATION_REVISION+'/genome.fa'])) as genome:
            records, decisions, counts = target_records(ev.table(files['direct-joined-v2/rna_catalog.tsv']),
                ev.table(files['direct-joined-v2/rna_coordinates.tsv']), genome, species['assembly'], extra)
        if not records:
            raise ValueError('Cell24 has no alignment targets from the selected full sources')
        with (temp/'ncrna.fa').open('w') as out:
            for row in records:
                out.write('>'+row['reference_id']+'\n'+row['sequence']+'\n')
        ev.write_table(temp/'ncrna-metadata.tsv', records, FIELDS)
        ev.write_table(temp/'source-eligibility.tsv', decisions, ['reference_id', 'rna_type', 'rna_name', 'included', 'reason', 'rejected_occurrence_reasons'])
        # Preserve the method reagent, not any historical biological reference.
        builder.link_file(reagent, temp/'adapters.fa')
        report = dict(status='cell24_sources_prepared_not_execution_accepted', identity=identity, counts=counts,
                      method_adapter_sha256=builder.ensembl.digest(reagent), artifacts=builder.artifacts(temp),
                      completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(report, indent=2)+'\n'); temp.rename(root)
        return root, report


def native_index(species, stage, item, library, report, role, threads):
    config = item['legacy_config']; bowtie1 = role == 'adapters'
    binary = Path(config['environment_prefix'])/'bin'/('bowtie-build' if bowtie1 else 'bowtie2-build')
    identities = {n: builder.ensembl.digest(binary.with_name(n).resolve()) for n in
                  (('bowtie-build-s', 'bowtie-build-l') if bowtie1 else ('bowtie2-build-s', 'bowtie2-build-l'))}
    identity = dict(species=species['species'] if not bowtie1 else 'method-common', role=role,
                    source_sha256=report['artifacts'][role+'.fa']['sha256'], tool=str(binary),
                    tool_sha256=builder.ensembl.digest(binary.resolve()), binaries=identities,
                    version=subprocess.check_output([str(binary), '--version'], text=True).splitlines()[0])
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:16]
    root = stage/'result/common/indexes'/identity['species']/('cell24-'+role+'-'+key)
    root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return root, builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete Cell24 index requires inspection: '+str(root))
        if builder.ensembl.digest(library/(role+'.fa')) != identity['source_sha256']:
            raise ValueError('Cell24 index input changed: '+role)
        temp = Path(tempfile.mkdtemp(prefix=role+'-', dir=root.parent))
        command = [str(binary), '--threads', str(threads), str(library/(role+'.fa')), str(temp/role)]
        env = dict(os.environ, PATH=config['environment_prefix']+'/bin:'+os.environ.get('PATH', ''))
        with (temp/'build.log').open('w') as log:
            subprocess.run(command, check=True, env=env, stdout=log, stderr=log)
        extensions = ('.ebwt', '.ebwtl') if bowtie1 else ('.bt2', '.bt2l')
        for part in ('1', '2', '3', '4', 'rev.1', 'rev.2'):
            if not any((p := temp/(role+'.'+part+ext)).is_file() and p.stat().st_size for ext in extensions):
                raise ValueError('Cell24 native index is missing a nonempty component')
        result = dict(identity=identity, status='index_built', command=command, artifacts=builder.artifacts(temp),
                      completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(result, indent=2)+'\n'); temp.rename(root)
        return root, result


def build(species, stage, sources, item, threads):
    library, report = source_library(species, stage, sources)
    indexes = {role: native_index(species, stage, item, library, report, role, threads) for role in ('adapters', 'ncrna')}
    indexes['genome'] = ev.genome_index(species, stage, item, threads)
    common = stage/'result/common/ensembl'/builder.ensembl.PREPARATION_REVISION/species['species']
    inputs = dict(ncrna_fasta=library/'ncrna.fa', ncrna_metadata=library/'ncrna-metadata.tsv',
                  adapters_fasta=library/'adapters.fa', genome_fasta=common/'genome.fa', gtf=common/'annotation.gtf')
    identity = dict(pipeline_id='cell24', species=species['species'], reference_snapshot=builder.SNAPSHOT,
                    source_library=report['identity'], method_adapter_sha256=report['method_adapter_sha256'],
                    sources={k: builder.ensembl.digest(p) for k, p in inputs.items()},
                    indexes={k: r['identity'] for k, (_, r) in indexes.items()})
    root = stage/'result/workflows/cell24'/species['species']; root.parent.mkdir(parents=True, exist_ok=True)
    with root.with_suffix('.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (root/'complete.json').is_file():
            return builder.verify(root, identity)
        if root.exists():
            raise ValueError('Incomplete Cell24 workflow bundle requires inspection')
        temp = Path(tempfile.mkdtemp(prefix=species['species']+'-', dir=root.parent))
        roles = {role: 'sources/'+role+path.suffix for role, path in inputs.items()}
        for role, path in inputs.items():
            builder.link_file(path, temp/roles[role])
        builder.link_file(common/'genome.fa.fai', temp/(roles['genome_fasta']+'.fai'))
        for role, (folder, index) in indexes.items():
            for name in index['artifacts']:
                builder.link_file(folder/name, temp/'indexes'/role/name)
        builder.link_file(library/'source-eligibility.tsv', temp/'annotation/source-eligibility.tsv')
        assets = dict(roles, **{role: 'indexes/'+role+'/'+role for role in indexes})
        (temp/'web-assets.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT, pipeline_id='cell24', species=species['species'], assets=assets), indent=2)+'\n')
        (temp/'reference-sources.json').write_text(json.dumps(dict(reference_snapshot=builder.SNAPSHOT, pipeline_id='cell24', species=species['species'], files=[dict(role=k, path=p, sha256=identity['sources'][k]) for k, p in roles.items()]), indent=2)+'\n')
        result = dict(status='reference_built_not_workflow_execution_accepted', identity=identity, counts=report['counts'], artifacts=builder.artifacts(temp), completed_at=datetime.now(timezone.utc).isoformat())
        (temp/'complete.json').write_text(json.dumps(result, indent=2)+'\n'); temp.rename(root)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species', action='append', required=True)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--sources-only', action='store_true')
    args = parser.parse_args()
    if args.threads < 1:
        parser.error('--threads must be positive')
    stage = Path(__file__).resolve().parents[1]; main = stage.parent
    species = {r['species']: r for r in json.loads((main/'config/species.json').read_text())}
    sources = {r['id']: r for manifest in ['sources.json', 'cell24-precursor-sources.json']
               for r in json.loads((main/'config'/manifest).read_text())['sources']}
    item = next(r for r in json.loads((main.parents[1]/'03-workflow-templates/main/config/workflows.json').read_text())['workflows'] if r['pipeline_id'] == 'cell24')
    for name in args.species:
        if name not in species or not species[name]['core']:
            parser.error('Unknown core species: '+name)
        if args.sources_only:
            folder, report = source_library(species[name], stage, sources)
        else:
            report = build(species[name], stage, sources, item, args.threads)
            folder = stage/'result/workflows/cell24'/name
        print(json.dumps(dict(species=name, path=str(folder), status=report['status'], counts=report['counts'])), flush=True)


if __name__ == '__main__':
    main()
