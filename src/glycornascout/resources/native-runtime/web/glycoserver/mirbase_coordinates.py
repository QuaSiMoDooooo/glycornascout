"""Recover mature-miRNA loci from pinned miRBase sources without runtime HTTP.

Coordinates are 0-based half-open. A mature sequence may have several supported
reference occurrences; these are annotation occurrences, not assigned read origins.
"""
from __future__ import annotations

from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import unquote


def _text(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


def _sequence(value):
    return value.upper().replace('U', 'T')


def fasta_records(path):
    """Yield exact identifiers, original descriptions and DNA-normalised sequences."""
    header = None
    pieces = []
    with _text(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    yield header.split()[0], header, _sequence(''.join(pieces))
                header, pieces = line[1:].strip(), []
            elif line.strip():
                if header is None:
                    raise ValueError('FASTA sequence precedes its header: '+str(path))
                pieces.append(line.strip())
    if header is not None:
        yield header.split()[0], header, _sequence(''.join(pieces))


def _fasta_map(path):
    records = {}
    for identity, header, sequence in fasta_records(path):
        if identity in records and records[identity][1] != sequence:
            raise ValueError('Conflicting FASTA sequences for '+identity)
        records[identity] = (header, sequence)
    return records


def verified_source_paths(spec, server_root):
    """Resolve only manifest-declared sources and reject changed downloaded bytes."""
    result = {}
    for role, source in spec['sources'].items():
        path = Path(server_root)/source['path']
        if not path.is_file():
            raise ValueError('Missing pinned miRBase source; run scripts/fetch-mirbase-coordinates.py: '+str(path))
        with path.open('rb') as handle:
            digest = hashlib.file_digest(handle, 'sha256').hexdigest()
        if digest != source['sha256']:
            raise ValueError('Pinned miRBase source checksum mismatch: '+str(path))
        result[role] = path
    return result


def supplement_spec(species):
    """Return the configured species-specific immutable source specification."""
    manifest = json.loads(Path(__file__).with_name('mirbase-supplements.json').read_text())
    species_spec = manifest['species'].get(species)
    if not species_spec:
        return None
    return dict(species_spec, release=manifest['release'],
                sources=dict(manifest['sources'], gff=species_spec['gff']))


def _gff(path):
    mature = defaultdict(list)
    precursors = {}
    with _text(path) as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            values = line.rstrip('\n').split('\t')
            if len(values) != 9:
                raise ValueError('Invalid miRBase GFF row: '+str(path))
            chrom, _, feature, first, last, _, strand, _, attributes = values
            attrs = dict((k, unquote(v)) for k, v in
                         (piece.split('=', 1) for piece in attributes.split(';') if '=' in piece))
            if feature not in {'miRNA', 'miRNA_primary_transcript'}:
                continue
            start, end = int(first)-1, int(last)
            if start < 0 or end <= start or strand not in {'+', '-'}:
                raise ValueError('Invalid miRBase GFF interval: '+str(path))
            item = dict(chrom=chrom, start_0=start, end_exclusive=end, strand=strand,
                        name=attrs.get('Name', ''), accession=attrs.get('Alias', ''),
                        precursor=attrs.get('Derives_from', ''))
            if feature == 'miRNA':
                mature[item['name']].append(item)
            else:
                precursors[attrs['ID']] = item
    return mature, precursors


def dat_mature_offsets(path, targets):
    """Read exact miRNA.dat mature offsets; uncertain or compound positions are skipped."""
    result = defaultdict(list)
    precursor = ''
    feature = None

    def save():
        if feature and feature.get('product') in targets:
            result[feature['product']].append(dict(feature, precursor=precursor))

    with _text(path) as handle:
        for line in handle:
            if line.startswith('ID   '):
                save()
                precursor, feature = line[5:].split()[0], None
            elif line.startswith('FT   miRNA '):
                save()
                match = re.fullmatch(r'(\d+)\.\.(\d+)', line[21:].strip())
                feature = dict(start_0=int(match[1])-1, end_exclusive=int(match[2])) if match else None
            elif line.startswith('FT                   /') and feature is not None:
                match = re.match(r'/([^=]+)="([^"]+)"', line[21:].strip())
                if match:
                    feature[match[1]] = match[2]
            elif line.startswith('//'):
                save()
                precursor, feature = '', None
    save()
    return result


def _precursor_genomic_occurrences(path, wanted_sequences):
    """Match full unspliced precursors to exact selected-reference FASTA sequences."""
    result = defaultdict(list)
    if path is None:
        return result
    for identity, header, sequence in fasta_records(path):
        if sequence not in wanted_sequences:
            continue
        match = re.search(r'\b(?:chromosome|supercontig|scaffold):([^: ]+):([^: ]+):(\d+):(\d+):(-?1)\b', header)
        if not match:
            continue
        assembly, chrom, first, last, strand = match.groups()
        start, end = int(first)-1, int(last)
        if end-start != len(sequence):
            continue  # Spliced or inconsistent spans cannot be projected by offsets.
        result[sequence].append(dict(chrom=chrom, start_0=start, end_exclusive=end,
                                     strand='+' if strand == '1' else '-',
                                     assembly=assembly, transcript=identity))
    return result


def _row(identity, sequence, locus, assembly, source, method):
    return dict(reference_id=identity, chrom=locus['chrom'],
                start_0=locus['start_0'], end_exclusive=locus['end_exclusive'],
                strand=locus['strand'], assembly=assembly,
                location_scope='Full mature miRNA genomic interval',
                location_kind='genomic', source=source,
                reason='', mapping_method=method,
                reference_sha256=hashlib.sha256(sequence.encode('ascii')).hexdigest())


def _fallback(identity, sequence, reason, source):
    return dict(reference_id=identity, chrom=identity, start_0=0,
                end_exclusive=len(sequence), strand='+', assembly='RNA reference',
                location_scope='Full mature miRNA reference sequence',
                location_kind='rna_reference', source=source, reason=reason,
                mapping_method='unresolved',
                reference_sha256=hashlib.sha256(sequence.encode('ascii')).hexdigest())


def mirbase_rows(mature_path, hairpin_path, spec, precursor_fasta=None, server_root=None, include_hairpins=False):
    """Return all mature-miRNA loci or a per-record explanation for RNA fallback.

    ``spec`` comes from :func:`supplement_spec`. Downloaded source paths are
    relative to ``server_root`` and verified before use. The selected mature and
    hairpin FASTAs must exactly agree with that release's official sequences.
    Extra precursor projection uses only the caller's selected Ensembl FASTA,
    never another workflow's references. This function performs no network I/O.
    """
    if server_root is None:
        raise ValueError('An explicit server root is required for pinned miRBase sources')
    paths = verified_source_paths(spec, server_root)
    selected = _fasta_map(mature_path)
    hairpins = _fasta_map(hairpin_path)
    official = _fasta_map(paths['mature'])
    official_hairpins = _fasta_map(paths['hairpin'])
    features, gff_precursors = _gff(paths['gff'])
    offsets = dat_mature_offsets(paths['dat'], set(selected))
    needed_sequences = {hairpins[item['precursor']][1] for identity in selected
                        for item in offsets.get(identity, []) if item['precursor'] in hairpins}
    genomic_precursors = _precursor_genomic_occurrences(precursor_fasta, needed_sequences)
    for precursor in gff_precursors.values():
        name = precursor['name']
        if name not in hairpins or name not in official_hairpins:
            continue
        sequence = hairpins[name][1]
        if (sequence in needed_sequences and sequence == official_hairpins[name][1]
                and precursor['end_exclusive']-precursor['start_0'] == len(sequence)):
            genomic_precursors[sequence].append(dict(precursor, assembly=spec['assembly'],
                                                     transcript=name, coordinate_source=paths['gff'].name))
    source = 'miRBase '+spec['release']+' / '+paths['gff'].name
    rows = []
    for identity, (_, sequence) in selected.items():
        if identity not in official:
            rows.append(_fallback(identity, sequence, 'Mature ID is absent from the pinned miRBase release.', source))
            continue
        if official[identity][1] != sequence:
            rows.append(_fallback(identity, sequence, 'Selected mature sequence differs from the pinned miRBase release.', source))
            continue
        resolved = []
        rejected = set()
        for locus in features.get(identity, []):
            if locus['end_exclusive']-locus['start_0'] != len(sequence):
                rejected.add('Official mature GFF span does not match the selected mature sequence length.')
                continue
            precursor = gff_precursors.get(locus['precursor'])
            if precursor and precursor['name'] in official_hairpins:
                hairpin_sequence = official_hairpins[precursor['name']][1]
                offset = (locus['start_0']-precursor['start_0'] if locus['strand'] == '+'
                          else precursor['end_exclusive']-locus['end_exclusive'])
                if (precursor['end_exclusive']-precursor['start_0'] == len(hairpin_sequence)
                        and hairpin_sequence[offset:offset+len(sequence)] != sequence):
                    rejected.add('Official GFF offsets disagree with the pinned precursor and mature sequences.')
                    continue
            resolved.append(_row(identity, sequence, locus, spec['assembly'], source, 'official_mature_gff'))
        if resolved:
            rows.extend(resolved)
            continue
        for item in offsets.get(identity, []):
            name = item['precursor']
            if name not in hairpins or name not in official_hairpins:
                rejected.add('The selected bundle lacks the exact official precursor for mature-offset projection.')
                continue
            precursor_sequence = hairpins[name][1]
            if precursor_sequence != official_hairpins[name][1]:
                rejected.add('Selected precursor sequence differs from the pinned miRBase release.')
                continue
            start, end = item['start_0'], item['end_exclusive']
            if precursor_sequence[start:end] != sequence:
                rejected.add('Official precursor mature offsets do not reproduce the selected mature sequence.')
                continue
            occurrences = genomic_precursors.get(precursor_sequence, [])
            if not occurrences:
                rejected.add('No identical unspliced precursor with explicit genomic coordinates was found in the selected reference.')
                continue
            for precursor in occurrences:
                projected = dict(precursor)
                if precursor['strand'] == '+':
                    projected.update(start_0=precursor['start_0']+start, end_exclusive=precursor['start_0']+end)
                else:
                    projected.update(start_0=precursor['end_exclusive']-end, end_exclusive=precursor['end_exclusive']-start)
                origin = precursor.get('coordinate_source') or Path(precursor_fasta).name
                extra = source+' / miRNA.dat / '+origin+' / '+precursor['transcript']
                resolved.append(_row(identity, sequence, projected, precursor['assembly'], extra, 'exact_precursor_mature_offset'))
        if resolved:
            rows.extend(resolved)
        else:
            if not features.get(identity):
                rejected.add('The archived species GFF contains no mature feature for this exact ID.')
            rows.append(_fallback(identity, sequence, ' '.join(sorted(rejected)) or
                                  'No exact version-matched genomic projection is available.', source))
    if include_hairpins:
        for row in rows:
            row['reference_role'] = 'mature'
        for identity, (_, sequence) in hairpins.items():
            loci = [item for item in gff_precursors.values() if item['name'] == identity]
            resolved = []
            if identity in official_hairpins and official_hairpins[identity][1] == sequence:
                for locus in loci:
                    if locus['end_exclusive']-locus['start_0'] == len(sequence):
                        row = _row(identity, sequence, locus, spec['assembly'], source, 'official_precursor_gff')
                        row['location_scope'] = 'Full precursor miRNA genomic interval'
                        row['reference_role'] = 'hairpin'
                        resolved.append(row)
            if resolved:
                rows.extend(resolved)
            else:
                reason = ('Selected precursor sequence or span differs from the pinned miRBase release.'
                          if loci else 'The archived species GFF contains no precursor feature for this exact ID.')
                row = _fallback(identity, sequence, reason, source)
                row['location_scope'] = 'Full precursor miRNA reference sequence'
                row['reference_role'] = 'hairpin'
                rows.append(row)
    # An official record can repeat a mature feature; preserve distinct loci only.
    unique = {tuple(sorted(row.items())): row for row in rows}
    return sorted(unique.values(), key=lambda row: (row['reference_id'], row['chrom'], row['start_0'], row['end_exclusive'], row['strand']))
