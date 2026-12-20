# Purpose: Audit every Cell21 source RNA, alias and supplied genomic projection before upload indexing
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-12-15
"""Promote the independently validated full Cell21 source contract into the Web package.

Origin: unified Pipeline 04-validation/main/src/cell21_source_contract.py.
Validate declared direct coordinates; never search a genome for new locations.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

REQUIRED = {'repeat_fasta', 'trna_fasta', 'genome', 'annotation', 'compatible_annotation',
            'metadata', 'reference_loci', 'reference_catalog', 'rna_fasta'}
OPTIONAL = {'projection_repeat', 'projection_trna', 'projection_loci'}
PAPERLIKE_REVISION = 'paperlike-unified-sources-v3'
PAPERLIKE_SCHEMA = 'cell21-paperlike-repeat-trna-v1'
PAPERLIKE_REQUIRED = REQUIRED | {'repeat_segments', 'trna_sequences'}
COMPLEMENT = str.maketrans(dict(zip('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')))


def table(path):
    csv.field_size_limit(64*1024*1024)
    with Path(path).open(encoding='utf-8', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def boolean(value):
    if str(value) not in {'True', 'False'}:
        raise ValueError('Cell21 source eligibility must be explicitly True/False')
    return str(value) == 'True'


def integer(value, *, positive=False):
    if not re.fullmatch('[0-9]+', str(value)) or positive and int(value) == 0:
        raise ValueError('Cell21 source length/occurrence must be a nonnegative integer')
    return int(value)


def fasta(path):
    result = {}; identity = None; parts = []
    def emit():
        sequence = ''.join(parts).upper().replace('U', 'T')
        if not sequence or re.search('[^ACGTRYSWKMBDHVN]', sequence):
            raise ValueError('Cell21 source FASTA has empty/invalid sequence: '+str(identity))
        result[identity] = (len(sequence), hashlib.sha256(sequence.encode('ascii')).hexdigest())
    with (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            if line.startswith('>'):
                if identity is not None:
                    emit()
                words = line[1:].split(); identity = words[0] if words else ''
                if not identity or identity in result:
                    raise ValueError('Cell21 source FASTA contains duplicate/empty ID')
                parts = []
            elif line.strip():
                if identity is None:
                    raise ValueError('Cell21 source FASTA sequence precedes its ID')
                parts.append(''.join(line.split()))
        if identity is not None:
            emit()
    if not result:
        raise ValueError('Cell21 source FASTA is empty')
    return result


def fasta_sequences(path):
    result = {}; identity = None; parts = []
    def emit():
        sequence = ''.join(parts).upper().replace('U', 'T')
        if not sequence or re.search('[^ACGTRYSWKMBDHVN]', sequence):
            raise ValueError('Cell21 source FASTA has empty/invalid sequence: '+str(identity))
        result[identity] = sequence
    with (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8') as stream:
        for line in stream:
            if line.startswith('>'):
                if identity is not None:
                    emit()
                words = line[1:].split(); identity = words[0] if words else ''
                if not identity or identity in result:
                    raise ValueError('Cell21 source FASTA contains duplicate/empty ID')
                parts = []
            elif line.strip():
                if identity is None:
                    raise ValueError('Cell21 source FASTA sequence precedes its ID')
                parts.append(''.join(line.split()))
        if identity is not None:
            emit()
    if not result:
        raise ValueError('Cell21 source FASTA is empty')
    return result


def audit_paperlike(sources, species, genome_lengths, fetch):
    """Audit the fixed Repeat container and post-CCA tRNA identities without changing them."""
    def accepted_provenance(value, checksum):
        rows = json.loads(value)
        if not isinstance(rows, list) or not rows:
            raise ValueError('Selected human Cell21 reference direct coordinates lack source annotation provenance')
        for item in rows:
            alias = aliases.get((item.get('source_provider'), item.get('source_reference_id')))
            if not item.get('source') or alias is not None and alias['sequence_sha256'] != checksum:
                raise ValueError('Selected human Cell21 reference direct source annotation belongs to another sequence/source')
        return json.dumps(rows, sort_keys=True)

    required = PAPERLIKE_REQUIRED | ({role+'_fasta' for role in ('DV', 'ZV', 'HCV_JFH1', 'retroviral')}
                                    | {'retroviral_metadata'} if species == 'human' else set())
    if species != 'human' or set(sources) != required:
        raise ValueError('Selected human Cell21 reference source contract is available only for the selected human schema')
    sequences = fasta_sequences(sources['rna_fasta'])
    sequence_digests = {key: hashlib.sha256(value.encode('ascii')).hexdigest() for key, value in sequences.items()}
    if set(sequences) != {'RNA_'+digest for digest in sequence_digests.values()}:
        raise ValueError('Cell21 full RNA FASTA requires stable full-sequence identities')
    aliases, groups = {}, defaultdict(list)
    for row in table(sources['reference_catalog']):
        key = row['source_provider'], row['source_reference_id']; checksum = row['sequence_sha256']
        if not all(key) or key in aliases or not re.fullmatch('[a-f0-9]{64}', checksum):
            raise ValueError('Selected human Cell21 reference catalog has an invalid or duplicate source alias')
        if (sequences.get('RNA_'+checksum) is None or len(sequences['RNA_'+checksum]) != integer(row['sequence_length'], positive=True)
                or not all(row.get(k) for k in ('rna_name', 'rna_type', 'primary_rna_id', 'canonical_rna_name', 'canonical_rna_type'))):
            raise ValueError('Selected human Cell21 reference catalog differs from its full RNA FASTA or identity')
        if row['branch'] not in {'', 'repeat', 'trna'}:
            raise ValueError('Selected human Cell21 reference catalog has an unknown branch')
        allowed = {'': {'RNA_'+checksum, 'REP_'+checksum, 'TRNA_'+checksum},
                   'repeat': {'RNA_'+checksum, 'REP_'+checksum}, 'trna': {'TRNA_'+checksum}}
        if row['reference_id'] not in allowed[row['branch']]:
            raise ValueError('Selected human Cell21 reference catalog changes its native branch/sequence identity')
        if row['branch'] == 'repeat' and row['reference_id'] not in {'RNA_'+checksum, 'REP_'+checksum}:
            raise ValueError('Selected human Cell21 reference Repeat catalog changes its source sequence identity')
        if row.get('alignment_reference_id') != {'': '', 'repeat': 'Repeat_regions', 'trna': row.get('alignment_reference_id')}[row['branch']]:
            raise ValueError('Selected human Cell21 reference catalog has an invalid alignment target')
        if row['branch'] == 'trna' and row['alignment_reference_id'] != row['reference_id']:
            if not row['alignment_reference_id'].startswith('TRNA_'):
                raise ValueError('Cell21 post-CCA tRNA requires a stable alignment identity')
        aliases[key] = row; groups[checksum].append(row)
    if set(sequences) != {'RNA_'+checksum for checksum in groups}:
        raise ValueError('Selected human Cell21 reference catalog does not cover every full RNA')
    canonical = {}
    for checksum, rows in groups.items():
        primary = min(rows, key=lambda r:(r['source_provider'] != 'RNAcentral', r['source_reference_id']))
        expected = primary['source_reference_id'], primary['rna_name'], primary['rna_type']
        if any((r['primary_rna_id'], r['canonical_rna_name'], r['canonical_rna_type']) != expected for r in rows):
            raise ValueError('Cell21 exact-sequence aliases disagree on their representative identity')
        canonical[checksum] = expected
    repeat_sequences = fasta_sequences(sources['repeat_fasta'])
    if set(repeat_sequences) != {'Repeat_regions'}:
        raise ValueError('Selected human Cell21 reference Repeat reference must contain one Repeat_regions container')
    container = repeat_sequences['Repeat_regions']; segments = list(table(sources['repeat_segments']))
    if len(segments) != 19 or [integer(r['segment_order']) for r in segments] != list(range(1, 20)):
        raise ValueError('Selected human Cell21 reference Repeat requires the fixed ordered 19-member panel')
    repeat_members = {}; offset = 0; spacer_lengths = []
    for row in segments:
        checksum = row['source_sequence_sha256']; length = integer(row['source_length'], positive=True)
        if checksum not in groups or row['primary_rna_id'] != canonical[checksum][0]:
            raise ValueError('Selected human Cell21 reference Repeat member is outside the admitted source library')
        source = sequences['RNA_'+checksum]
        if row['rna_name'] != canonical[checksum][1] or len(source) != length:
            raise ValueError('Selected human Cell21 reference Repeat member name or length differs from its source')
        member = row['source_reference_id']
        catalog = [r for r in groups[checksum] if r['branch'] == 'repeat']
        if (not catalog or any(r['source_reference_id'] != member for r in catalog)
                or not any(r['source_provider'] == 'RNAcentral' for r in catalog)):
            raise ValueError('Selected human Cell21 reference Repeat member is not its admitted RNAcentral identity')
        spacer = row['spacer_before_sequence']
        if len(spacer) != integer(row['spacer_before_length']) or container[offset:offset+len(spacer)] != spacer:
            raise ValueError('Selected human Cell21 reference Repeat spacer/layout differs from its declared container')
        start = offset+len(spacer); end = start+length
        if integer(row['segment_start_0']) != start or integer(row['segment_end_0']) != end or container[start:end] != source:
            raise ValueError('Selected human Cell21 reference Repeat container differs from its segment mapping')
        if member in repeat_members or len(catalog) != 1 or catalog[0]['alignment_reference_id'] != 'Repeat_regions':
            raise ValueError('Selected human Cell21 reference Repeat member lacks a unique admitted catalog identity')
        repeat_members[member] = row
        spacer_lengths.append(len(spacer)); offset = end
    if offset != len(container) or sum(spacer_lengths) != 393:
        raise ValueError('Selected human Cell21 reference Repeat container length or historical spacer total differs')
    trna_sequences = fasta_sequences(sources['trna_fasta']); trna_rows = list(table(sources['trna_sequences']))
    if len(trna_rows) != 354 or {r['alignment_reference_id'] for r in trna_rows} != set(trna_sequences):
        raise ValueError('Selected human Cell21 reference tRNA sidecar and alignment FASTA differ')
    trna_members = {}
    for row in trna_rows:
        identity = row['alignment_reference_id']; source_checksum = row['source_sequence_sha256']
        post_checksum = row['post_cca_sequence_sha256']; source_length = integer(row['source_length'], positive=True)
        post_length = integer(row['post_cca_length'], positive=True); added = boolean(row['cca_added'])
        catalog = [r for r in groups[source_checksum] if r['branch'] == 'trna']
        if (not catalog or any(r['source_reference_id'] != row['source_reference_id'] for r in catalog)
                or row['primary_rna_id'] != canonical[source_checksum][0]
                or row['rna_name'] != canonical[source_checksum][1]
                or not any(r['source_provider'] == 'RNAcentral' for r in catalog)):
            raise ValueError('Selected human Cell21 reference tRNA sidecar differs from its admitted source identity')
        if source_checksum not in groups or post_length != len(trna_sequences[identity]):
            raise ValueError('Selected human Cell21 reference tRNA has an invalid source or post-CCA length')
        if identity != 'TRNA_'+post_checksum or hashlib.sha256(trna_sequences[identity].encode()).hexdigest() != post_checksum:
            raise ValueError('Selected human Cell21 reference tRNA alignment identity differs from its post-CCA sequence')
        source = sequences['RNA_'+source_checksum]; expected = source if not added else source+'CCA'
        if len(source) != source_length or trna_sequences[identity] != expected or post_length != len(expected):
            raise ValueError('Selected human Cell21 reference tRNA CCA supplementation differs from its source sequence')
        if added == source.endswith('CCA'):
            raise ValueError('Selected human Cell21 reference tRNA CCA status contradicts its source sequence')
        if identity in trna_members or len(catalog) != 1 or catalog[0]['alignment_reference_id'] != identity:
            raise ValueError('Selected human Cell21 reference tRNA lacks a unique admitted catalog identity')
        trna_members[identity] = row
    if set(trna_sequences) != {'TRNA_'+hashlib.sha256(value.encode()).hexdigest() for value in trna_sequences.values()}:
        raise ValueError('Selected human Cell21 reference tRNA post-CCA identities are inconsistent')
    filters = {role: len(fasta(sources[role])) for role in required if role.endswith('_fasta')
               and role not in {'rna_fasta', 'repeat_fasta', 'trna_fasta'}}
    if species == 'human':
        consensus = fasta(sources['retroviral_fasta']); seen = set()
        for row in table(sources['retroviral_metadata']):
            identity = row['reference_id']
            if (identity not in consensus or identity in seen or not boolean(row['included'])
                    or consensus[identity] != (integer(row['sequence_length'], positive=True), row['sequence_sha256'])
                    or not row.get('family_name') or not row.get('family_name_basis')
                    or row.get('location_kind') != 'sequence_reference' or not row.get('location_reason', '').strip()):
                raise ValueError('Cell21 repeat-filter consensus lacks matching identity or coordinate provenance')
            seen.add(identity)
        if seen != set(consensus):
            raise ValueError('Cell21 repeat-filter metadata does not cover the full consensus library')
    annotations, by_sequence, annotation_signatures = {}, defaultdict(set), {}
    for row in table(sources['metadata']):
        identity = row['annotation_record_id']; checksum = row['sequence_sha256']
        canonical_row = next((item for item in groups[checksum]
                              if item['source_reference_id'] == row['primary_rna_id']), None)
        if canonical_row is None:
            raise ValueError('Selected human Cell21 reference annotation primary RNA is not admitted for this sequence')
        if not identity or identity in annotations or checksum not in canonical:
            raise ValueError('Selected human Cell21 reference annotation has a duplicate ID or unknown source sequence')
        if (row['primary_rna_id'], row['rna_name']) != canonical[checksum][:2]:
            raise ValueError('Selected human Cell21 reference annotation changes its admitted representative')
        if row['rna_type'] != canonical[checksum][2] and row.get('unified_rna_type') != canonical[checksum][2]:
            raise ValueError('Selected human Cell21 reference annotation changes its retained/source RNA taxonomy')
        repeat = [item for item in groups[checksum] if item['branch'] == 'repeat']
        trna = [item for item in groups[checksum] if item['branch'] == 'trna']
        if repeat:
            if (len(repeat) != 1 or row.get('alignment_reference_id') != 'Repeat_regions'
                    or row.get('paper_label') != repeat_members[repeat[0]['source_reference_id']]['paper_label']):
                raise ValueError('Selected human Cell21 reference annotation changes its Repeat container/member identity')
        if trna:
            if (len(trna) != 1 or row.get('alignment_reference_id') != trna[0]['alignment_reference_id']
                    or row.get('paper_label')):
                raise ValueError('Selected human Cell21 reference annotation changes its post-CCA tRNA identity')
        chrom, strand, blocks = geometry(row, genome_lengths); length = integer(row['sequence_length'], positive=True)
        if (not boolean(row['genome_compatible']) or length != len(sequences['RNA_'+checksum])
                or sum(right-left for left, right in blocks) != length
                or row['annotation_coordinate'] != f"{chrom}:{row['start']}-{row['end']}({strand})"):
            raise ValueError('Selected human Cell21 reference annotation length/coordinate convention differs')
        sequence = ''.join(fetch(chrom, left, right).upper().replace('U', 'T') for left, right in blocks)
        if strand == '-':
            sequence = sequence.translate(COMPLEMENT)[::-1]
        if len(sequence) != length or hashlib.sha256(sequence.encode()).hexdigest() != checksum:
            raise ValueError('Selected human Cell21 reference source exons do not encode their full RNA sequence')
        sources_json = accepted_provenance(row['source_annotations'], checksum); locus = chrom, strand, blocks
        if locus in by_sequence[checksum]:
            raise ValueError('Selected human Cell21 reference annotation duplicates an exact genomic occurrence')
        by_sequence[checksum].add(locus); annotations[identity] = row
        annotation_signatures[checksum, locus] = sources_json
    if not annotations:
        raise ValueError('Selected human Cell21 reference lacks genomic RNA annotations')
    for role in ('annotation', 'compatible_annotation'):
        seen = set()
        with Path(sources[role]).open(encoding='utf-8') as stream:
            for fields in csv.reader(stream, delimiter='\t'):
                if len(fields) != 12 or fields[3] not in annotations or fields[3] in seen:
                    raise ValueError('Selected human Cell21 reference BED12 has missing/duplicate/unknown annotations')
                row = annotations[fields[3]]; seen.add(fields[3])
                actual = fields[0], int(fields[1]), int(fields[2]), fields[5], fields[10].rstrip(','), fields[11].rstrip(',')
                expected = row['chrom'], int(row['start']), int(row['end']), row['strand'], row['block_sizes'].rstrip(','), row['block_starts'].rstrip(',')
                if actual != expected or int(fields[9]) != len(row['block_sizes'].rstrip(',').split(',')):
                    raise ValueError('Selected human Cell21 reference BED12 and direct metadata disagree')
        if seen != set(annotations):
            raise ValueError('Selected human Cell21 reference BED12 omits admitted annotations')
    unresolved = {}
    for checksum, rows in groups.items():
        occurrences = len(by_sequence[checksum])
        for row in rows:
            if integer(row['valid_genomic_occurrences']) != occurrences:
                raise ValueError('Selected human Cell21 reference catalog occurrence count differs from direct annotations')
            if not occurrences and not row['projection_reason'].strip():
                raise ValueError('Selected human Cell21 reference unlocated source lacks its specific reason')
        if not occurrences:
            unresolved['RNA_'+checksum] = '; '.join(sorted({r['projection_reason'] for r in rows}))
    expected_projections = set(); seen_projections = set(); unlocated = set(); repeat_loci = set()
    for row in table(sources['reference_loci']):
        identity = row['reference_id']; branch = row['branch']
        if branch == 'repeat':
            member = repeat_members.get(identity)
            if member is None:
                raise ValueError('Selected human Cell21 reference Repeat projection has an unknown member')
            checksum = member['source_sequence_sha256']; source_length = len(sequences['RNA_'+checksum])
            post_length = source_length
        elif branch == 'trna':
            member = trna_members.get(identity)
            if member is None:
                raise ValueError('Selected human Cell21 reference tRNA projection has an unknown alignment identity')
            checksum = member['source_sequence_sha256']; source_length = len(sequences['RNA_'+checksum])
            post_length = len(trna_sequences[identity])
        else:
            raise ValueError('Selected human Cell21 reference projection has an unknown branch')
        expected_sequence_checksum = (hashlib.sha256(trna_sequences[identity].encode()).hexdigest()
                                      if branch == 'trna' else checksum)
        if (row['primary_rna_id'] != canonical[checksum][0] or row['source_sequence_sha256'] != checksum
                or row['sequence_sha256'] != expected_sequence_checksum
                or integer(row['sequence_length'], positive=True) != post_length
                or integer(row['source_start']) != 0 or integer(row['source_end']) != source_length
                or integer(row['target_offset']) != 0
                or row['sequence_orientation'] != '+'):
            raise ValueError('Selected human Cell21 reference projection changes its source/alignment coordinates')
        if branch == 'repeat':
            repeat_loci.add(identity)
            if (integer(row['segment_order']) != integer(member['segment_order']) or row['paper_label'] != member['paper_label']
                    or row['unified_reference_id'] != next(r['reference_id'] for r in groups[checksum] if r['branch'] == 'repeat')):
                raise ValueError('Selected human Cell21 reference Repeat projection differs from its segment mapping')
        else:
            added = boolean(row['cca_added'])
            if added != boolean(member['cca_added']) or row['segment_order'] or row['paper_label']:
                raise ValueError('Selected human Cell21 reference tRNA projection has inconsistent CCA or Repeat metadata')
        if boolean(row['projection_eligible']):
            locus = geometry(row, genome_lengths)
            if (not boolean(row['genome_compatible']) or integer(row['spliced_length'], positive=True) != source_length
                    or (checksum, locus) not in annotation_signatures
                    or accepted_provenance(row['source_annotations'], checksum)
                    != annotation_signatures[checksum, locus]):
                raise ValueError('Selected human Cell21 reference projection differs from its direct source annotation')
            key = identity, locus
            if key in seen_projections:
                raise ValueError('Selected human Cell21 reference projection duplicates a genomic occurrence')
            expected_projections.add(key); seen_projections.add(key)
        else:
            if identity in unlocated or not row['projection_reason'].strip() or row['genome_compatible'] not in {'', 'False'}:
                raise ValueError('Selected human Cell21 reference unlocated projection has duplicate state or missing reason')
            if any(row.get(k) for k in ('chrom', 'start', 'end', 'strand', 'block_sizes', 'block_starts', 'spliced_length')):
                raise ValueError('Selected human Cell21 reference unlocated projection contains fabricated coordinates')
            unlocated.add(identity)
    expected_trna = {(identity, locus) for identity, row in trna_members.items()
                     for locus in by_sequence[row['source_sequence_sha256']]}
    if repeat_loci != set(repeat_members) or seen_projections != expected_projections | expected_trna:
        raise ValueError('Selected human Cell21 reference member/projection coverage differs')
    return dict(status='complete_cell21_paperlike_source_contract_verified', scope='complete_selected_reference_library',
        schema=PAPERLIKE_SCHEMA, revision=PAPERLIKE_REVISION, species=species,
        full_rna_sequences=len(sequences), source_alias_rows=len(aliases),
        records_with_alternate_sources=sum(len(rows)>1 for rows in groups.values()),
        canonical_rna_types=dict(Counter(row[2] for row in canonical.values())),
        short_reference_sequences={'repeat': 1, 'trna': len(trna_members)},
        repeat_members=len(repeat_members), repeat_container_length=len(container), repeat_spacer_length=sum(spacer_lengths),
        annotation_records=len(annotations), direct_short_projection_rows=len(seen_projections),
        with_direct_genomic_annotation=len(groups)-len(unresolved), without_direct_genomic_annotation=len(unresolved),
        unresolved_reasons=dict(sorted(unresolved.items())), reason_counts=dict(Counter(unresolved.values())),
        filter_sequences=filters, unlocated_short_references=sorted(unlocated),
        coordinate_policy='supplied same-assembly exons and accepted selected Repeat/tRNA mappings only; no remapping')


def geometry(row, genome_lengths):
    chrom, strand = row['chrom'], row['strand']
    start, end = integer(row['start']), integer(row['end'])
    sizes = [integer(v, positive=True) for v in row['block_sizes'].rstrip(',').split(',')]
    offsets = [integer(v) for v in row['block_starts'].rstrip(',').split(',')]
    if (strand not in {'+', '-'} or chrom not in genome_lengths or end <= start
            or end > genome_lengths[chrom] or len(sizes) != len(offsets) or not sizes):
        raise ValueError('Cell21 direct source coordinates are incompatible with the supplied genome')
    blocks = tuple((start+offset, start+offset+size) for offset, size in zip(offsets, sizes))
    if (blocks[0][0] != start or blocks[-1][1] != end
            or any(left < start or right > end for left, right in blocks)
            or any(a[1] > b[0] for a, b in zip(blocks, blocks[1:]))):
        raise ValueError('Cell21 direct source exon geometry is invalid')
    return chrom, strand, blocks


def provenance(value, aliases, checksum):
    rows = json.loads(value)
    if not isinstance(rows, list) or not rows:
        raise ValueError('Cell21 direct coordinates lack source annotation provenance')
    for row in rows:
        alias = aliases.get((row.get('source_provider'), row.get('source_reference_id')))
        if alias is None or alias['sequence_sha256'] != checksum or not row.get('source'):
            raise ValueError('Cell21 direct source annotation belongs to another sequence/source')
    return json.dumps(rows, sort_keys=True)


def audit(sources, species, genome_lengths, fetch):
    """Inspect complete source files; fetch only explicitly supplied exon intervals."""
    required = REQUIRED | ({role+'_fasta' for role in ('DV', 'ZV', 'HCV_JFH1', 'retroviral')} | {'retroviral_metadata'}
                           if species == 'human' else set())
    allowed = required | (OPTIONAL if species == 'human' else set())
    if not required <= set(sources) <= allowed:
        raise ValueError('Cell21 unified source roles differ: '+str(sorted(set(sources) ^ required)))
    sequences = fasta(sources['rna_fasta'])
    if any(identity != 'RNA_'+checksum for identity, (_, checksum) in sequences.items()):
        raise ValueError('Cell21 full RNA FASTA requires its stable full-sequence identities')
    aliases, groups, branches = {}, defaultdict(list), {'repeat': {}, 'trna': {}}
    for row in table(sources['reference_catalog']):
        key = row['source_provider'], row['source_reference_id']; checksum = row['sequence_sha256']
        if not all(key) or key in aliases or not re.fullmatch('[a-f0-9]{64}', checksum):
            raise ValueError('Cell21 source alias is empty, duplicated or lacks a full-length sequence identity')
        if (sequences.get('RNA_'+checksum) != (integer(row['sequence_length'], positive=True), checksum)
                or not all(row.get(k) for k in ('rna_name', 'rna_type', 'primary_rna_id', 'canonical_rna_name', 'canonical_rna_type'))):
            raise ValueError('Cell21 catalog differs from its full RNA FASTA or lacks source identity')
        branch = row['branch']; prefix = {'': 'RNA_', 'repeat': 'REP_', 'trna': 'TRNA_'}.get(branch)
        if prefix is None or row['reference_id'] != prefix+checksum:
            raise ValueError('Cell21 catalog changes the native branch/sequence identity')
        aliases[key] = row; groups[checksum].append(row)
        if branch:
            branches[branch][row['reference_id']] = sequences['RNA_'+checksum]
    if set(sequences) != {'RNA_'+checksum for checksum in groups}:
        raise ValueError('Cell21 catalog does not cover every full reference RNA')
    canonical = {}
    for checksum, rows in groups.items():
        primary = min(rows, key=lambda r:(r['source_provider'] != 'RNAcentral', r['source_reference_id']))
        expected = primary['source_reference_id'], primary['rna_name'], primary['rna_type']
        if any((r['primary_rna_id'], r['canonical_rna_name'], r['canonical_rna_type']) != expected for r in rows):
            raise ValueError('Cell21 exact-sequence aliases disagree on their representative ID/name/type')
        canonical[checksum] = expected
    for branch in branches:
        if fasta(sources[branch+'_fasta']) != branches[branch]:
            raise ValueError('Cell21 short-reference FASTA differs from the complete source catalog: '+branch)
    filters = {role: len(fasta(sources[role])) for role in required if role.endswith('_fasta')
               and role not in {'rna_fasta', 'repeat_fasta', 'trna_fasta'}}
    if species == 'human':
        consensus = fasta(sources['retroviral_fasta']); seen = set()
        for row in table(sources['retroviral_metadata']):
            identity = row['reference_id']
            if (identity not in consensus or identity in seen or not boolean(row['included'])
                    or consensus[identity] != (integer(row['sequence_length'], positive=True), row['sequence_sha256'])
                    or not row.get('family_name') or not row.get('family_name_basis')
                    or row.get('location_kind') != 'sequence_reference' or not row.get('location_reason', '').strip()):
                raise ValueError('Cell21 repeat-filter consensus lacks matching identity or coordinate provenance')
            seen.add(identity)
        if seen != set(consensus):
            raise ValueError('Cell21 repeat-filter metadata does not cover the full consensus library')
    annotations, by_sequence, annotation_signatures = {}, defaultdict(set), {}
    for row in table(sources['metadata']):
        identity = row['annotation_record_id']; checksum = row['sequence_sha256']
        if not identity or identity in annotations or checksum not in canonical:
            raise ValueError('Cell21 annotation has a duplicate ID or a sequence outside the full RNA library')
        if (row['primary_rna_id'], row['rna_name'], row['rna_type']) != canonical[checksum]:
            raise ValueError('Cell21 annotation changes the full-sequence representative')
        chrom, strand, blocks = geometry(row, genome_lengths)
        length = integer(row['sequence_length'], positive=True)
        if (not boolean(row['genome_compatible']) or length != sequences['RNA_'+checksum][0]
                or sum(right-left for left, right in blocks) != length
                or row['annotation_coordinate'] != f"{chrom}:{row['start']}-{row['end']}({strand})"):
            raise ValueError('Cell21 source annotation length/coordinate convention differs')
        sequence = ''.join(fetch(chrom, left, right).upper().replace('U', 'T') for left, right in blocks)
        if strand == '-':
            sequence = sequence.translate(COMPLEMENT)[::-1]
        if len(sequence) != length or hashlib.sha256(sequence.encode('ascii')).hexdigest() != checksum:
            raise ValueError('Cell21 declared source exons do not encode their supplied full RNA sequence')
        sources_json = provenance(row['source_annotations'], aliases, checksum)
        locus = chrom, strand, blocks
        if locus in by_sequence[checksum]:
            raise ValueError('Cell21 source annotation duplicates an exact RNA genomic occurrence')
        by_sequence[checksum].add(locus); annotations[identity] = row
        annotation_signatures[checksum, locus] = sources_json
    if not annotations:
        raise ValueError('Cell21 unified reference lacks genomic RNA annotations')
    for role in ('annotation', 'compatible_annotation'):
        seen = set()
        with Path(sources[role]).open(encoding='utf-8') as stream:
            for fields in csv.reader(stream, delimiter='\t'):
                if len(fields) != 12 or fields[3] not in annotations or fields[3] in seen:
                    raise ValueError('Cell21 BED12 has missing/duplicate/unknown RNA annotations')
                row = annotations[fields[3]]; seen.add(fields[3])
                actual = fields[0], int(fields[1]), int(fields[2]), fields[5], fields[10].rstrip(','), fields[11].rstrip(',')
                expected = row['chrom'], int(row['start']), int(row['end']), row['strand'], row['block_sizes'].rstrip(','), row['block_starts'].rstrip(',')
                if actual != expected or int(fields[9]) != len(row['block_sizes'].rstrip(',').split(',')):
                    raise ValueError('Cell21 BED12 and direct source metadata disagree')
        if seen != set(annotations):
            raise ValueError('Cell21 BED12 omits members of the complete annotation library')
    unresolved = {}
    for checksum, rows in groups.items():
        occurrences = len(by_sequence[checksum])
        for row in rows:
            if integer(row['valid_genomic_occurrences']) != occurrences:
                raise ValueError('Cell21 catalog genomic occurrence count differs from supplied annotations')
            if not occurrences and not row['projection_reason'].strip():
                raise ValueError('Cell21 unlocated source RNA lacks its specific reason')
        if not occurrences:
            unresolved['RNA_'+checksum] = '; '.join(sorted({r['projection_reason'] for r in rows}))
    expected_projections = set(); seen_projections = set(); unlocated_short = set()
    short = {identity: (branch, value) for branch, records in branches.items() for identity, value in records.items()}
    for identity, (branch, (_, checksum)) in short.items():
        expected_projections.update((identity, locus) for locus in by_sequence[checksum])
    for row in table(sources['reference_loci']):
        identity = row['reference_id']
        if identity not in short:
            raise ValueError('Cell21 projection maps a sequence outside both short references')
        branch, (length, checksum) = short[identity]
        if (row['branch'] != branch or row['primary_rna_id'] != canonical[checksum][0]
                or integer(row['sequence_length'], positive=True) != length or row['sequence_sha256'] != checksum):
            raise ValueError('Cell21 projection changes its source sequence identity/length')
        if boolean(row['projection_eligible']):
            locus = geometry(row, genome_lengths)
            key = identity, locus
            if (not boolean(row['genome_compatible']) or integer(row['spliced_length'], positive=True) != length
                    or key not in expected_projections or key in seen_projections
                    or provenance(row['source_annotations'], aliases, checksum) != annotation_signatures[checksum, locus]):
                raise ValueError('Cell21 projection differs from the complete direct source annotations')
            seen_projections.add(key)
        else:
            if (by_sequence[checksum] or identity in unlocated_short or not row['projection_reason'].strip()
                    or boolean(row['genome_compatible']) or any(row.get(k) for k in
                        ('chrom', 'start', 'end', 'strand', 'block_sizes', 'block_starts', 'spliced_length'))):
                raise ValueError('Cell21 unlocated short reference has fabricated coordinates or missing reasons')
            unlocated_short.add(identity)
    if seen_projections != expected_projections or unlocated_short != {k for k, (_, (_, s)) in short.items() if not by_sequence[s]}:
        raise ValueError('Cell21 complete short-reference projection coverage differs')
    return dict(status='complete_cell21_source_contract_verified', scope='complete_selected_reference_library',
        species=species, full_rna_sequences=len(sequences), source_alias_rows=len(aliases),
        records_with_alternate_sources=sum(len(rows) > 1 for rows in groups.values()),
        canonical_rna_types=dict(Counter(row[2] for row in canonical.values())),
        short_reference_sequences={branch: len(rows) for branch, rows in branches.items()},
        annotation_records=len(annotations), direct_short_projection_rows=len(seen_projections),
        with_direct_genomic_annotation=len(groups)-len(unresolved), without_direct_genomic_annotation=len(unresolved),
        unresolved_reasons=dict(sorted(unresolved.items())), reason_counts=dict(Counter(unresolved.values())),
        filter_sequences=filters, coordinate_policy='supplied same-assembly exons only; no sequence-to-genome search')
