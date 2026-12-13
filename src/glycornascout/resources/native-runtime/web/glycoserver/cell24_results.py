# Purpose: Group Cell24 sequence calls and read their exact parent RNA annotations
# Created: 2026-12-06
# Creator: Quasimodo
# Last modified: 2026-12-06
"""Project the saved exact-sequence calls onto their selected reference RNAs."""
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
import json
from pathlib import Path

from .reference_sequences import context, fasta, selected_reference, sha, table, text
from .result_annotations import _cell24_public_identity, _public_rna_name, load_annotations


LEGACY = Path(__file__).resolve().parents[1] / 'config/cell24-legacy-rna-source.json'


@dataclass(frozen=True)
class SourceRNA:
    target: str
    chrom: str
    start: int
    end: int
    strand: str
    assembly: str
    exons: tuple
    target_digest: str
    rna_digest: str
    direct_rna: bool

    @property
    def length(self):
        return sum(end - start for start, end in self.exons) if self.exons else self.end - self.start


def _signature(path):
    stat = path.stat()
    return path, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


@lru_cache(maxsize=2)
def _original_gff(signature, index_signature):
    """Index the original RNAcentral transcript and exon relationships."""
    with index_signature[0].open(encoding='ascii') as stream:
        contigs = {row[0]: int(row[1]) for line in stream if (row := line.split())}
    transcripts, exons = {}, defaultdict(list)
    with text(signature[0]) as stream:
        for line in stream:
            if not line.strip() or line.startswith('#'):
                continue
            chrom, _, kind, start, end, _, strand, _, attrs = line.rstrip('\r\n').split('\t')
            if kind not in {'transcript', 'noncoding_exon', 'exon'}:
                continue
            attrs = dict(term.split('=', 1) for term in attrs.split(';') if '=' in term)
            bounds = int(start) - 1, int(end)
            if kind == 'transcript':
                if 'ID' in attrs and 'Name' in attrs and chrom in contigs:
                    transcripts[attrs['ID']] = (attrs['Name'], chrom, strand, *bounds)
            else:
                for parent in attrs.get('Parent', '').split(','):
                    exons[parent].append((chrom, strand, *bounds))
    occurrences = defaultdict(set)
    for key, (identity, chrom, strand, start, end) in transcripts.items():
        blocks = tuple(sorted({(a, b) for c, s, a, b in exons.get(key, ())
                               if c == chrom and s == strand}))
        if blocks and blocks[0][0] == start and blocks[-1][1] == end:
            occurrences[identity, chrom, strand, max(0, start - 50), min(end + 50, contigs[chrom])].add(blocks)
    return occurrences


def _blocks(value):
    items = json.loads(value) if isinstance(value, str) else value
    return tuple(sorted(set(tuple(map(int, pair)) for pair in items)))


@lru_cache(maxsize=2)
def _source_rows(signature, legacy):
    indexed = defaultdict(set)
    occurrences = _original_gff(*legacy) if legacy else None
    for row in table(signature[0]):
        target = row['reference_id']
        identity = _cell24_public_identity(row.get('RNAname') or target, row)[0]
        direct = (row['location_kind'] == 'rna_reference' or
                  row.get('extraction_rule', '').startswith('NCBI_RefSeq_full_record'))
        if row['location_kind'] == 'rna_reference':
            identity = row['chrom']
        start, end = int(row['start_0']), int(row['end_exclusive'])
        chrom, strand = row['chrom'], row['strand']
        if occurrences is not None and not direct:
            block_sets = occurrences.get((identity, chrom, strand, start, end), ())
        elif row['location_kind'] == 'genomic' and direct:
            block_sets = [_blocks(row['exon_blocks'])] if row.get('exon_blocks') else []
        elif row['location_kind'] == 'genomic' and row.get('source_annotations'):
            block_sets = [_blocks(item['exon_blocks']) for item in json.loads(row['source_annotations'])
                          if item.get('exon_blocks')]
        else:
            block_sets = [()] if direct else []
        for blocks in block_sets:
            if blocks and (any(not start <= a < b <= end for a, b in blocks)
                           or any(b > c for (_, b), (c, _) in zip(blocks, blocks[1:]))):
                continue
            indexed[identity].add(SourceRNA(target, chrom, start, end, strand, row.get('assembly', ''),
                                           blocks, row.get('sequence_sha256') or row.get('reference_sha256', ''),
                                           row.get('source_rna_sha256', ''), direct))
    return {identity: tuple(sorted(rows, key=lambda r: (r.chrom, r.start, r.end, r.target, r.exons)))
            for identity, rows in indexed.items()}


@lru_cache(maxsize=2)
def _compatibility_data(files):
    if any(sha(signature[0]) != expected for signature, expected in files):
        raise ValueError('Saved Cell24 RNA sources differ from their archived release')


def _sources(directory, design):
    if (design.get('species') == 'mouse' and design.get('reference_source') != 'custom'
            and design.get('example_mode') != 'de-novo' and LEGACY.is_file()):
        binding = json.loads(LEGACY.read_text(encoding='utf-8'))
        try:
            annotations = load_annotations(directory, design)
            paths = {row['role']: Path(row['path']) for row in annotations['input_signature']['files']}
        except (OSError, ValueError, KeyError, TypeError):
            paths = {}
        if all(paths.get(role) == Path(binding[role]['path']) for role in ('ncrna_metadata', 'ncrna_fasta')):
            files = {role: Path(item['path']) for role, item in binding.items()}
            _compatibility_data(tuple((_signature(path), binding[role]['sha256']) for role, path in files.items()))
            digest = binding['ncrna_fasta']['sha256']
            legacy = (_signature(files['rnacentral_gff']), _signature(files['genome_index']))
            return _source_rows(_signature(files['ncrna_metadata']), legacy), lambda: (files['ncrna_fasta'], digest)
    reference = selected_reference(directory, design)
    if reference is None or not {'ncrna_metadata', 'ncrna_fasta'} <= reference.files.keys():
        return {}, None
    return (_source_rows(_signature(reference.source('ncrna_metadata')), None),
            lambda: (reference.source('ncrna_fasta'), reference.source('ncrna_fasta_sha')))


def sequence_key(row):
    return row.get('fragment_sequence') or row['rna_id']


def reference_groups(rows):
    """Keep the original candidate keys private; group only declared reference IDs."""
    groups = defaultdict(list)
    used = {row['reference_ids'][0] for row in rows if row.get('reference_ids')}
    for index, row in enumerate(rows, 1):
        identity = (row.get('reference_ids') or [''])[0]
        if not identity:
            identity = f'Candidate-{index}'
            while identity in used:
                identity += '-unannotated'
            used.add(identity)
        groups[identity].append(row)
    return groups


def reference_summaries(directory, design, rows):
    groups = reference_groups(rows)
    catalog, _ = _sources(directory, design) if groups else ({}, None)
    projected = []
    for identity, fragments in groups.items():
        reference_ids = fragments[0].get('reference_ids', [])
        source = catalog.get(identity, ()) if reference_ids else ()
        support = defaultdict(set)
        for fragment in fragments:
            for group, count in fragment['site_counts'].items():
                if count > 0:
                    support[group].add(sequence_key(fragment))
        locations = sorted({f'{r.chrom}:{r.exons[0][0]}-{r.exons[-1][1]}({r.strand})' for r in source if r.exons})
        lengths = sorted({r.length for r in source})
        fragment = fragments[0]
        scopes = sorted({r.assembly for r in source if r.exons and r.assembly})
        projected.append(dict(rna_id=identity, reference_ids=reference_ids,
                              rna_type=fragment['rna_type'], rna_name=_public_rna_name(fragment['rna_name']),
                              annotation_status=fragment.get('annotation_status', 'unavailable'),
                              location_status='available' if locations else 'not_provided',
                              genomic_intervals=locations, location_assemblies=scopes,
                              reference_intervals=[], reference_location_kind='',
                              sequence_length=lengths[0] if len(lengths) == 1 else None,
                              sequence_lengths=lengths, site_counts={group: len(keys) for group, keys in support.items()},
                              fragment_count=len({sequence_key(row) for row in fragments}),
                              alignment_flank=any(not row.direct_rna for row in source)))
    return projected, groups


def parent_sequence(directory, design, identity):
    """Recover the complete RNA from the release-bound spliced or full RefSeq record."""
    catalog, read_source = _sources(directory, design)
    records = catalog.get(identity, ())
    if not records:
        return None
    # The complete RNA for a given accession must agree across its occurrences.
    if len({r.length for r in records}) != 1 or len({r.rna_digest for r in records if r.rna_digest}) > 1:
        return None
    path, digest = read_source()
    # Current metadata binds the full RNA checksum. For saved older references,
    # agree on the spliced sequence itself if an accession has multiple occurrences.
    checked_records = records[:1] if all(r.rna_digest for r in records) else records
    targets = fasta(path, {row.target for row in checked_records}, cache=directory/'analysis/sequence-sources', source_sha=digest)
    full_sequence = None
    for row in checked_records:
        target = context(targets[row.target], row.target, 'search reference')
        if row.target_digest != target['sequence_sha256']:
            raise ValueError('The saved Cell24 alignment target differs from its annotation')
        sequence = target['sequence']
        if not row.direct_rna:
            if row.strand == '-':
                sequence = ''.join(sequence[row.end - b:row.end - a] for a, b in reversed(row.exons))
            else:
                sequence = ''.join(sequence[a - row.start:b - row.start] for a, b in row.exons)
        result = context(sequence, identity, 'full RNA sequence')
        if len(sequence) != row.length or (row.rna_digest and result['sequence_sha256'] != row.rna_digest):
            raise ValueError('Cell24 full RNA sequence differs from its source annotation')
        if full_sequence is not None and full_sequence['sequence'] != result['sequence']:
            return None
        full_sequence = result
    return full_sequence
