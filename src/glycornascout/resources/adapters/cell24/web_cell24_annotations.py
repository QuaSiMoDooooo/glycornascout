#!/usr/bin/env python3
# Purpose: Preserve native Cell24 sequence counts while making reported representative annotations independent of sample labels and abundances
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-12-10
"""Use sequence-derived query IDs and immutable full-reference ranks."""
from __future__ import annotations

import csv
import hashlib
import re
from pathlib import Path

import pysam

POLICY = 'cell24-sequence-query-and-reference-rank-v1'
DESCRIPTION = ('One representative per original sequence: sequence-derived query identity and fixed aligner seed; '
               'best score among native bounded reported hits, then whole-reference rank and interval; original sequence counts retained')
SEED = 104729


def representatives(native, samples, sequences, preferred=None):
    """Refuse sample-dependent source records instead of silently taking the first."""
    wanted = set(sequences); selected = {}; preferred = preferred or {}
    fields = ('RNAname', 'stage', 'start', 'end', 'strand')
    for sample in samples:
        with (Path(native)/'samples'/sample/'sequence-annotations.tsv').open() as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                sequence = row['sequence']
                if sequence not in wanted:
                    continue
                if row['stage'] not in {'ncrna', 'genome'} or (row['stage']=='ncrna' and '__' not in row['RNAname']):
                    raise ValueError('Invalid stable Cell24 representative record')
                if sequence in preferred and (row['RNAname'], row['stage']) != preferred[sequence]:
                    raise ValueError('Cell24 saved representative differs from current source record')
                previous = selected.get(sequence)
                if previous is not None and any(previous[field] != row[field] for field in fields):
                    raise ValueError('Cell24 representative changed across samples for the same sequence')
                if previous is None:
                    selected[sequence] = dict(row, source_sample=sample,
                        RNAtype=row['RNAname'].split('__', 1)[0] if row['stage']=='ncrna' else 'Genome')
    if wanted != set(selected):
        raise ValueError('Stable Cell24 representatives do not cover all requested sequences')
    return selected


def stable_queries(source, destination):
    """Separate original abundance from the name used by the aligner's PRNG."""
    queries = {}; sequences = set()
    with pysam.FastxFile(str(source)) as stream:
        for record in stream:
            match = re.search(r'_x([1-9][0-9]*)$', record.name)
            sequence = record.sequence.upper().replace('U', 'T')
            if not match or not sequence or re.search('[^ACGTNRYKMSWBDHV]', sequence):
                raise ValueError('Cell24 collapsed FASTA requires a sequence and a positive _xCOUNT suffix')
            if sequence in sequences:
                raise ValueError('Cell24 collapsed FASTA contains a repeated original sequence')
            key = 'seq_'+hashlib.sha256(sequence.encode('ascii')).hexdigest()
            if key in queries:
                raise ValueError('Cell24 query sequence hash collision')
            queries[key] = (sequence, int(match[1])); sequences.add(sequence)
    with Path(destination).open('w') as out:
        for key in sorted(queries):
            out.write('>'+key+'\n'+queries[key][0]+'\n')
    return queries


def reference_records(path):
    # Full-reference alias evidence can exceed csv's 128 KiB default. Retain
    # only runtime fields so whole-library source evidence is not duplicated.
    csv.field_size_limit(64*1024*1024)
    fields = ('reference_id', 'canonical_reference_id', 'reference_rank', 'sequence_sha256', 'length')
    with Path(path).open() as stream:
        rows = [{key: row[key] for key in fields} for row in csv.DictReader(stream, delimiter='\t')]
    result = {row['reference_id']: row for row in rows}
    if not rows or len(result) != len(rows):
        raise ValueError('Cell24 requires unique whole-reference annotation IDs')
    ranks = [int(row['reference_rank']) for row in rows]
    if sorted(ranks) != list(range(len(rows))):
        raise ValueError('Cell24 whole-reference ranks are incomplete or duplicated')
    for row in rows:
        canonical = result.get(row['canonical_reference_id'])
        if canonical is None or row['sequence_sha256'] != canonical['sequence_sha256'] or int(row['length']) != int(canonical['length']):
            raise ValueError('Cell24 representative alias differs from its full target sequence')
        if int(canonical['reference_rank']) > int(row['reference_rank']) or canonical['canonical_reference_id'] != canonical['reference_id']:
            raise ValueError('Cell24 representative is not the stable primary reference')
    return result


def assignments(sam, queries, stage, references=None, genome_ranks=None):
    """Keep one best-scoring reported hit, then the stable reference and interval.

    The native -k3/-k10 search remains bounded. This does not claim exhaustive
    enumeration of every genomic locus or sum secondary alignments as counts.
    """
    selected = {}
    with pysam.AlignmentFile(str(sam), 'r', check_sq=False) as stream:
        for record in stream.fetch(until_eof=True):
            if record.is_unmapped:
                continue
            if record.query_name not in queries or not record.has_tag('AS'):
                raise ValueError('Cell24 alignment lacks its stable query identity or score')
            sequence, count = queries[record.query_name]
            identifier = record.reference_name
            if stage == 'ncrna':
                if identifier not in references:
                    raise ValueError('Cell24 aligned RNA lacks whole-reference metadata: '+identifier)
                source = references[identifier]
                primary = references[source['canonical_reference_id']]
                if stream.get_reference_length(identifier) != int(source['length']):
                    raise ValueError('Cell24 ncRNA index length differs from metadata')
                identifier = primary['reference_id']; rank = int(primary['reference_rank'])
            else:
                if identifier not in genome_ranks:
                    raise ValueError('Cell24 aligned genome contig is absent from the selected bundle')
                rank = genome_ranks[identifier]
            key = (-record.get_tag('AS'), rank, record.reference_start, record.reference_end, record.is_reverse, identifier)
            row = dict(sequence=sequence, count=count, stage=stage, RNAname=identifier,
                       start=record.reference_start, end=record.reference_end, strand='-' if record.is_reverse else '+')
            previous = selected.get(sequence)
            if previous is None or key < previous[0]:
                selected[sequence] = (key, row)
    return {sequence: value[1] for sequence, value in selected.items()}


def quantify(runner, files):
    if runner.row['assay'] != 'cell24-small':
        raise ValueError('Cell24 requires captured small-RNA libraries')
    base = runner.work/'cell24'
    stable = Path(str(base)+'.stable-query.fa')
    queries = stable_queries(files[0], stable)
    references = reference_records(runner.assets['ncrna_metadata'])
    with pysam.FastaFile(str(runner.assets['genome_fasta'])) as genome:
        genome_ranks = {name: rank for rank, name in enumerate(genome.references)}
    un1 = Path(str(base)+'.adapter-unmapped.fa'); un2 = Path(str(base)+'.ncrna-unmapped.fa')
    runner.execute(['bowtie', '-f', '-p', str(runner.threads), '-v', '1', '-k', '3', '--best', '--norc',
                    '--seed', str(SEED), '--un', un1, '-x', runner.assets['adapters'], stable, str(base)+'.adapters.bwt'])
    parameters = runner.config.get('adapter_parameters')
    if not isinstance(parameters, dict):
        raise ValueError('Cell24 adapter parameters are missing')
    common = ['-f', '-p', str(runner.threads), '--seed', str(SEED), '--reorder', '-D', '20', '-R', '3',
              '-N', str(parameters.get('seed_mismatches', 0)), '-L', str(parameters.get('seed_length', 18)),
              '-i', 'S,1,0.50', '--score-min', 'L,0,-0.6']
    selected = {}
    for stage, index, source, unaligned, k, extra in [
        ('ncrna', runner.assets['ncrna'], un1, un2, '3', ['--norc']),
        ('genome', runner.assets['genome'], un2, Path(str(base)+'.unmapped.fa'), '10', [])]:
        sam = Path(str(base)+'.'+stage+'.sam')
        runner.execute(['bowtie2', *common, '-k', k, *extra, '--un', unaligned, '-x', index, '-U', source, '-S', sam])
        found = assignments(sam, queries, stage, references, genome_ranks)
        if set(found) & set(selected):
            raise ValueError('Cell24 ncRNA and fallback genome stages counted the same original sequence')
        selected.update(found)
    path = runner.result/'sequence-annotations.tsv'
    fields = ['sequence', 'count', 'stage', 'RNAname', 'start', 'end', 'strand']
    with path.open('w') as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(selected[key] for key in sorted(selected))
    counts = {sequence: row['count'] for sequence, row in selected.items()}
    return counts, dict(mapped_weighted_reads=sum(counts.values()), sequence_count_sum=sum(counts.values()),
                        sequence_duplicate_policy='one original count per sequence; secondary alignments not summed',
                        annotation_policy=POLICY, bowtie_seed=SEED,
                        representative_scope='best score among native bounded reported hits, then immutable reference rank and interval')
