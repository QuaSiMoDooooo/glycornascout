"""Validate complete reference annotation libraries before any sample is analysed.

No candidates, sample outputs, network resources or prepared-reference resolver
are used here. The same checks accept prepared files and extracted uploads.
"""
from __future__ import annotations

from collections import Counter
import csv
from functools import lru_cache
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile

VERSION = 6
CACHE_VERSION = 2
RNA_ACCESSIONS = ('NR_', 'XR_', 'NM_', 'XM_')


def text_file(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


def fasta_index(path):
    """Retain record metadata, not sequences; bound reads even for unwrapped FASTA."""
    records = {}
    identity = None
    length = 0
    digest = hashlib.sha256()
    header = ''
    with text_file(path) as handle:
        while line := handle.readline(1024 * 1024):
            if line.startswith('>'):
                if identity is not None:
                    if not length:
                        raise ValueError('Empty reference sequence: '+identity)
                    records[identity] = (length, digest.hexdigest(), header)
                if not line.endswith('\n') and len(line) == 1024 * 1024:
                    raise ValueError('Reference FASTA header exceeds 1 MiB')
                header = line[1:].strip()
                identity = header.split()[0] if header else ''
                if not identity or identity in records:
                    raise ValueError('Duplicate or empty reference FASTA identifier: '+identity)
                length, digest = 0, hashlib.sha256()
            else:
                sequence = ''.join(line.split()).upper().replace('U', 'T')
                if sequence:
                    if identity is None or re.search('[^ACGTNRYKMSWBDHV]', sequence):
                        raise ValueError('Invalid reference FASTA sequence: '+str(path))
                    length += len(sequence)
                    digest.update(sequence.encode('ascii'))
    if identity is not None:
        if not length:
            raise ValueError('Empty reference sequence: '+identity)
        records[identity] = (length, digest.hexdigest(), header)
    return records


def table(path):
    csv.field_size_limit(64 * 1024 * 1024)
    with text_file(path) as handle:
        yield from csv.DictReader(handle, delimiter=',' if str(path).endswith('.csv') else '\t')


def interval(chrom, start, end, strand, kind='genomic'):
    if (not chrom or int(start) < 0 or int(end) <= int(start) or strand not in {'+', '-'}
            or kind == 'genomic' and chrom.startswith(RNA_ACCESSIONS)):
        raise ValueError('Invalid '+kind+' reference interval: '+str((chrom, start, end, strand)))


def _unique(rows, key):
    result = {}
    for row in rows:
        identity = row.get(key, '')
        if not identity or identity in result:
            raise ValueError('Duplicate or empty annotation '+key+': '+identity)
        result[identity] = row
    return result


def _coverage(expected, actual, label):
    missing = set(expected) - set(actual)
    if missing:
        raise ValueError(f'{label} is missing {len(missing)} reference records: '+', '.join(map(str, sorted(missing)[:5])))


def _mapping(path):
    """Both GENCODE headerless mappings and declared-column mappings use exact IDs."""
    with text_file(path) as handle:
        result = {}
        for row in csv.reader(handle, delimiter='\t'):
            if not row or row[0] == 'transcript_id':
                continue
            if len(row) < 2 or not row[0] or not row[1]:
                raise ValueError('Invalid transcript mapping: '+str(path))
            if row[0] in result and result[row[0]] != row[1:]:
                raise ValueError('Conflicting transcript mapping: '+row[0])
            result[row[0]] = row[1:]
        return result


def _sidecar(path, targets, *, role_aliases=None, require_identity=False):
    counts = Counter()
    covered = set()
    genomic = set()
    reasons = {}
    role_qualified = False
    for row in table(path):
        identity = row['reference_id']
        role_qualified |= bool(row.get('reference_role'))
        source_role = row.get('reference_role') or ''
        key = ((role_aliases or {}).get(source_role, source_role), identity)
        if not row.get('reference_role'):
            matches = [k for k in targets if k[1] == identity and k[0] != 'hairpin']
            if len(matches) == 1:
                key = matches[0]
        if key not in targets:
            raise ValueError('Coordinate annotation has no matching reference sequence: '+identity)
        kind = row.get('location_kind', 'genomic')
        if kind not in {'genomic', 'rna_reference', 'reference_sequence'}:
            raise ValueError('Unknown reference coordinate system: '+kind)
        interval(row['chrom'], row['start_0'], row['end_exclusive'], row['strand'], kind)
        expected = row.get('reference_sha256')
        if require_identity and (not expected or not row.get('sequence_length')):
            raise ValueError('Coordinate annotation requires sequence checksum and length: '+identity)
        if expected and targets[key][1] != expected:
            raise ValueError('Coordinate annotation sequence checksum mismatch: '+identity)
        if row.get('sequence_length') and int(row['sequence_length']) != targets[key][0]:
            raise ValueError('Coordinate annotation sequence length mismatch: '+identity)
        if kind != 'genomic' and not row.get('reason', '').strip():
            raise ValueError('Non-genomic reference requires a specific reason: '+identity)
        covered.add(key)
        if kind == 'genomic':
            if not row.get('assembly'):
                raise ValueError('Genomic annotation lacks its assembly: '+identity)
            genomic.add(key)
        else:
            reasons[key] = row['reason']
        counts[kind] += 1
    if not role_qualified:
        for key in set(targets) - covered:
            if key[0] == 'hairpin':
                covered.add(key)
                reasons[key] = 'Legacy coordinate sidecar annotates mature RNAs only; precursor coordinates were not supplied.'
    _coverage(targets, covered, 'Coordinate annotation')
    return genomic, {key: value for key, value in reasons.items() if key not in genomic}, dict(counts)


def _transcript_catalog(path, sequences):
    """Bind every retained alignment target and alias catalogue to its full sequence."""
    catalog = _unique(table(path), 'reference_id')
    _coverage(sequences, catalog, 'Transcript reference catalog')
    _coverage(catalog, sequences, 'Transcript reference FASTA')
    for identity, (length, digest, _) in sequences.items():
        row = catalog[identity]
        if int(row['sequence_length']) != length or row['sequence_sha256'] != digest:
            raise ValueError('Transcript catalog sequence checksum/length mismatch: '+identity)
        if not row.get('rna_name') or row.get('alignment_eligible') != 'True':
            raise ValueError('Transcript catalog requires a named retained alignment target: '+identity)
        if int(row['valid_genomic_occurrences']) < 0:
            raise ValueError('Transcript catalog has negative genomic occurrence count: '+identity)
        if int(row['valid_genomic_occurrences']) == 0 and not row.get('reason', '').strip():
            raise ValueError('Transcript catalog requires a specific non-genomic reason: '+identity)
        if row.get('alternate_reference_ids'):
            aliases = json.loads(row['alternate_reference_ids'])
            if not isinstance(aliases, list) or any(not isinstance(value, str) or not value for value in aliases):
                raise ValueError('Transcript catalog aliases must be an identifier list: '+identity)
    return catalog


def _reference_contract(pid, species, reference_revision, reference_schema):
    # Resolve the versioned human Cell21 schema without losing cache identity.
    from .reference_cell21 import PAPERLIKE_REVISION, PAPERLIKE_SCHEMA
    if reference_revision == PAPERLIKE_REVISION or reference_schema == PAPERLIKE_SCHEMA:
        if pid != 'cell21' or species != 'human':
            raise ValueError('The selected Cell21 reference schema is human-specific')
        if reference_revision not in (None, PAPERLIKE_REVISION):
            raise ValueError('The selected Cell21 reference revision conflicts with its schema')
        if reference_schema not in (None, PAPERLIKE_SCHEMA):
            raise ValueError('The selected Cell21 reference schema conflicts with its revision')
        return PAPERLIKE_REVISION, PAPERLIKE_SCHEMA
    return reference_revision, reference_schema


def _canonical_method_contract(method_contract):
    if method_contract is None:
        return None
    try:
        return json.loads(json.dumps(method_contract, ensure_ascii=False, sort_keys=True,
                                     separators=(',', ':')))
    except (TypeError, ValueError) as error:
        raise ValueError('Reference method contract must be JSON-serializable') from error


def _audit_unified_cell21(species, sources, *, reference_revision=None, reference_schema=None):
    """Check supplied exons with a disposable FAI, preserving immutable inputs."""
    import pysam
    from .reference_cell21 import (audit, audit_paperlike, PAPERLIKE_REVISION,
                                   PAPERLIKE_SCHEMA)
    with tempfile.TemporaryDirectory(prefix='cell21-source-audit-') as folder:
        temporary = Path(folder)
        selected = {}
        for role, path in sources.items():
            if path.name.endswith('.gz'):
                target = temporary / (role + path.with_suffix('').suffix)
                with gzip.open(path, 'rb') as source, target.open('wb') as destination:
                    shutil.copyfileobj(source, destination, 8 * 1024 * 1024)
                selected[role] = target
            else:
                selected[role] = path
        genome = temporary / 'genome.fa'
        if selected['genome'] != genome:
            try:
                os.link(selected['genome'], genome)
            except OSError:
                shutil.copyfile(selected['genome'], genome)
        selected['genome'] = genome
        pysam.faidx(str(genome))
        with pysam.FastaFile(str(genome)) as reader:
            lengths = dict(zip(reader.references, reader.lengths))
            paperlike = (reference_revision == PAPERLIKE_REVISION
                         or reference_schema == PAPERLIKE_SCHEMA)
            checked = (audit_paperlike(selected, species, lengths, reader.fetch)
                       if paperlike
                       else audit(selected, species, lengths, reader.fetch))
    return dict(version=VERSION, pipeline_id='cell21', species=species, scope=checked['scope'],
                status='passed', annotation_units=checked['full_rna_sequences'],
                sequence_records=checked['full_rna_sequences'],
                with_genomic_annotation=checked['with_direct_genomic_annotation'],
                without_genomic_annotation=checked['without_direct_genomic_annotation'],
                records_with_alternate_names=checked['records_with_alternate_sources'],
                coordinate_rows={'genomic': checked['annotation_records']},
                unresolved_reasons=checked['unresolved_reasons'], reason_counts=checked['reason_counts'],
                source_contract=checked, reference_revision=reference_revision,
                reference_schema=reference_schema or checked.get('schema'),
                policy='Version-matched direct source annotations; no sequence-to-genome remapping')


def audit_sources(pid, species, sources, *, reference_snapshot=None, reference_revision=None,
                  reference_schema=None, method_contract=None):
    """Audit every RNA unit from the supplied files, independent of demo hits.

    Missing optional annotation in a legacy upload is explicit in the report.
    Present but incomplete, conflicting or sequence-mismatched annotation fails
    before index building. Genuine RNA/source coordinates remain valid with a
    recorded reason; multiple genomic occurrences are legitimate.
    """
    sources = {k: Path(p) for k, p in sources.items()}
    reference_revision, reference_schema = _reference_contract(
        pid, species, reference_revision, reference_schema)
    if pid == 'cell21' and (
            reference_snapshot == 'unified-2026-11-07-v1'
            or reference_revision == 'paperlike-unified-sources-v3'
            or reference_schema == 'cell21-paperlike-repeat-trna-v1'):
        return _audit_unified_cell21(species, sources, reference_revision=reference_revision,
                                     reference_schema=reference_schema)
    units, genomic, reasons = set(), set(), {}
    locations = {}
    aliases = 0
    sequence_records = 0
    if pid in {'surface', 'merr'}:
        with text_file(sources['gtf']) as handle:
            for line in handle:
                if line.startswith('#') or not line.strip():
                    continue
                values = line.rstrip('\n').split('\t')
                if len(values) != 9:
                    raise ValueError('Invalid reference GTF row')
                chrom, _, feature, start, end, _, strand, _, attrs = values
                identity = dict(re.findall(r'(\w+) "([^"]*)"', attrs)).get('gene_id')
                if feature not in {'gene', 'exon'}:
                    continue
                if not identity:
                    raise ValueError('Gene/exon reference annotation lacks gene_id')
                interval(chrom, int(start)-1, end, strand)
                units.add(identity)
                genomic.add(identity)
    elif pid == 'ev':
        from .reference_ev import audit_ev
        units = audit_ev(sources, unified=reference_snapshot == 'unified-2026-11-07-v1')
        genomic = units.copy()
    elif pid == 'cell21':
        mapping = _unique(table(sources['metadata']), 'annotation_record_id')
        for role in ('annotation', 'compatible_annotation'):
            ids = set()
            with text_file(sources[role]) as handle:
                for row in csv.reader(handle, delimiter='\t'):
                    if len(row) < 12:
                        raise ValueError('Cell21 annotation requires BED12 records')
                    interval(row[0], row[1], row[2], row[5])
                    if row[3] not in mapping:
                        raise ValueError('Cell21 feature lacks annotation metadata: '+row[3])
                    ids.add(row[3])
            if role == 'annotation':
                units = ids; genomic = ids.copy()
        for sequence_role in ('repeat_fasta', 'trna_fasta', 'projection_repeat', 'projection_trna'):
            if sequence_role not in sources:
                continue
            sequences = fasta_index(sources[sequence_role])
            sequence_records += len(sequences)
            locus_role = 'projection_loci' if sequence_role.startswith('projection_') else 'reference_loci'
            if locus_role not in sources:  # Native human concatenated repeat / legacy tRNA coordinates.
                continue
            used = set()
            for row in table(sources[locus_role]):
                interval(row['chrom'], row['start'], row['end'], row['strand'])
                if row['reference_id'] in sequences:
                    if row.get('projection_eligible') == 'True':
                        used.add(row['reference_id'])
                    if row.get('sequence_length') and int(row['sequence_length']) != sequences[row['reference_id']][0]:
                        raise ValueError('Cell21 projection sequence length mismatch: '+row['reference_id'])
            catalog = (_unique(table(sources['reference_catalog']), 'reference_id')
                       if 'reference_catalog' in sources else {})
            for identity, (length, digest, _) in sequences.items():
                key = 'sequence:'+sequence_role+':'+identity
                units.add(key)
                if identity in catalog:
                    if int(catalog[identity]['length']) != length or catalog[identity]['sha256'] != digest:
                        raise ValueError('Cell21 reference catalog sequence mismatch: '+identity)
                if identity in used:
                    genomic.add(key)
                elif identity in catalog and catalog[identity].get('reason'):
                    reasons[key] = catalog[identity]['reason']
                elif catalog:
                    raise ValueError('Cell21 source-to-genome annotation is missing: '+identity)
                else:
                    reasons[key] = 'This legacy bundle supplies no direct full-length source-to-genome annotation for this sequence.'
    else:
        role = 'blast_fasta' if pid in {'spcgrna', 'tnorna'} else 'ncrna_fasta' if pid == 'cell24' else 'transcripts'
        sequences = fasta_index(sources[role])
        sequence_records = len(sequences)
        targets = sequences
        units = set(sequences)
        if pid in {'spcgrna', 'tnorna'}:
            mapping = _unique(table(sources['blast_metadata']), 'subject_id')
            _coverage(sequences, mapping, 'BLAST source metadata')
            _coverage(mapping, sequences, 'BLAST reference FASTA')
            targets = {}
            for identity, seq in sequences.items():
                row = mapping[identity]
                if int(row['length']) != seq[0]:
                    raise ValueError('BLAST metadata sequence length mismatch: '+identity)
                canonical = row['canonical_id']
                if canonical in targets and targets[canonical][:2] != seq[:2]:
                    raise ValueError('Canonical reference ID has conflicting sequences: '+canonical)
                targets[canonical] = seq
            targets = {('blast_fasta', identity): seq for identity, seq in targets.items()}
            for extra in ('mature', 'hairpin'):
                for identity, seq in fasta_index(sources[extra]).items():
                    targets[(extra, identity)] = seq
            units = set(targets)
            sequence_records = len(sequences) + sum(len(fasta_index(sources[r])) for r in ('mature', 'hairpin'))
        elif pid in {'amour', 'scoops'}:
            keys = {identity.split('|')[0] for identity in sequences}
            for mapping_role in ('tx2gene', 'tx2type'):
                _coverage(keys, _mapping(sources[mapping_role]), mapping_role)
        elif pid == 'ont':
            mapping = _unique(table(sources['tx2gene']), 'transcript_id')
            _coverage(sequences, mapping, 'ONT transcript metadata')
            for identity, (length, _, _) in sequences.items():
                row = mapping[identity]
                interval(row['chromosome'], int(row['start_1'])-1, row['end_1'], row['strand'])
                if int(row['fasta_length']) != length:
                    raise ValueError('ONT transcript metadata sequence length mismatch: '+identity)
                genomic.add(identity)
        elif pid == 'cell24' and 'ncrna_metadata' in sources:
            mapping = _unique(table(sources['ncrna_metadata']), 'reference_id')
            _coverage(sequences, mapping, 'Cell24 ncRNA metadata')
            _coverage(mapping, sequences, 'Cell24 ncRNA reference FASTA')
            ranked = any('canonical_reference_id' in row for row in mapping.values())
            if ranked:
                fields = ('canonical_reference_id', 'reference_rank', 'sequence_sha256')
                if any(not all(row.get(key) for key in fields) for row in mapping.values()):
                    raise ValueError('Cell24 ranked metadata requires canonical_reference_id, reference_rank and sequence_sha256')
                ranks = [int(row['reference_rank']) for row in mapping.values()]
                if sorted(ranks) != list(range(len(mapping))):
                    raise ValueError('Cell24 whole-reference ranks are incomplete or duplicated')
            for identity, (length, digest, _) in sequences.items():
                row = mapping[identity]
                kind = row['location_kind']
                interval(row['chrom'], row['start_0'], row['end_exclusive'], row['strand'], kind)
                if int(row['length']) != length:
                    raise ValueError('Cell24 ncRNA metadata sequence length mismatch: '+identity)
                # Historical metadata's sequence_sha256 describes the source RNA
                # before flanks; its reference_sha256 binds the alignment target.
                checksum_fields = ('reference_sha256', 'sequence_sha256') if ranked else ('reference_sha256',)
                checksums = [row[key] for key in checksum_fields if row.get(key)]
                if any(value != digest for value in checksums):
                    raise ValueError('Cell24 ncRNA metadata sequence checksum mismatch: '+identity)
                if ranked:
                    canonical = mapping.get(row['canonical_reference_id'])
                    if (canonical is None or sequences[canonical['reference_id']][:2] != (length,digest)
                            or canonical['canonical_reference_id'] != canonical['reference_id']
                            or int(canonical['reference_rank']) > int(row['reference_rank'])):
                        raise ValueError('Cell24 representative alias differs from the stable full target: '+identity)
                if kind == 'genomic':
                    genomic.add(identity)
                else:
                    reasons[identity] = row.get('reason') or ('Independent '+row['chrom']+' RNA source; this bundle supplies no direct source-to-genome annotation.')
        elif pid in {'rpal', 'vegf', 'general'}:
            from .result_annotations import _header, _new
            mapping_role = ('transcript_family' if pid in {'rpal', 'general'}
                            else 'transcripts_metadata')
            mapping = _unique(table(sources[mapping_role]), 'transcript_id')
            _coverage(sequences, mapping, 'Transcript source metadata')
            if 'rna_catalog' in sources:
                _coverage(mapping, sequences, 'Transcript reference FASTA')
                _transcript_catalog(sources['rna_catalog'], sequences)
            details_role = ('rna_metadata' if 'rna_metadata' in sources else
                            'transcript_details' if 'transcript_details' in sources else
                            'transcripts_metadata' if 'rna_catalog' in sources else None)
            if details_role:
                details = _unique(table(sources[details_role]), 'transcript_id')
                _coverage(sequences, details, 'Transcript details')
                _coverage(details, sequences, 'Transcript reference FASTA')
                for identity, (length, digest, _) in sequences.items():
                    record = details[identity]
                    if int(record['length']) != length or record.get('sequence_sha256') != digest:
                        raise ValueError('Transcript details sequence checksum/length mismatch: '+identity)
            for identity, (length, _, header) in sequences.items():
                item = _new(); _header(item, header, length, role)
                if item['genomic_intervals']:
                    genomic.add(identity)
                else:
                    reasons[identity] = ('The selected FASTA supplies RNA-accession source intervals but no direct source-to-genome annotation.'
                                         if item['reference_intervals'] else 'The selected FASTA header and metadata provide no direct genomic annotation.')
                aliases += int(len(item['names']) > 1)
                if mapping[identity].get('length') and int(mapping[identity]['length']) != length:
                    raise ValueError('Transcript metadata sequence length mismatch: '+identity)
        if 'rna_coordinates' in sources:
            if pid not in {'spcgrna', 'tnorna'}:
                targets = {('transcripts', identity): seq for identity, seq in targets.items()}
            role_aliases = ({role: 'transcripts' for role in ('rnacentral', 'mature', 'hairpin')}
                            if pid in {'rpal', 'vegf', 'general'} else None)
            genomic, reasons, locations = _sidecar(sources['rna_coordinates'], targets,
                                                  role_aliases=role_aliases,
                                                  require_identity=(pid in {'rpal', 'vegf', 'general'}
                                                                    and 'rna_catalog' in sources))
            if pid in {'rpal', 'vegf', 'general'} and 'rna_catalog' in sources:
                catalog = _transcript_catalog(sources['rna_catalog'], sequences)
                for identity, row in catalog.items():
                    if bool(int(row['valid_genomic_occurrences'])) != (('transcripts', identity) in genomic):
                        raise ValueError('Transcript catalog genomic status differs from its coordinates: '+identity)
            units = set(targets)
        # Printable role-qualified identities distinguish mature/precursor IDs
        # that have the same spelling but describe different molecules.
        units = {':'.join(k) if isinstance(k, tuple) else k for k in units}
        genomic = {':'.join(k) if isinstance(k, tuple) else k for k in genomic}
        reasons = {':'.join(k) if isinstance(k, tuple) else k: v for k, v in reasons.items()}
        for identity in units - genomic - set(reasons):
            reasons[identity] = ('This source-only bundle has no coordinate sidecar for this exact reference ID; RNA reference coordinates are retained.'
                                 if pid in {'amour', 'scoops', 'spcgrna', 'tnorna'} else
                                 'This legacy source-only bundle has no ncRNA annotation metadata; native RNA reference coordinates are retained.')
    if not units:
        raise ValueError('Reference annotation library is empty: '+pid+'/'+species)
    return dict(version=VERSION, pipeline_id=pid, species=species, scope='complete_selected_reference_library',
                status='passed', annotation_units=len(units), sequence_records=sequence_records,
                with_genomic_annotation=len(genomic), without_genomic_annotation=len(units-genomic),
                records_with_alternate_names=aliases, coordinate_rows=locations,
                unresolved_reasons=dict(sorted(reasons.items())),
                reason_counts=dict(Counter(reasons.values())),
                policy='Version-matched direct source annotations; no sequence-to-genome remapping')


@lru_cache(maxsize=256)
def _sha(path, size, mtime):
    with open(path, 'rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def audit_reference(pid, species, sources, destination, *, reference_snapshot=None,
                    reference_revision=None, reference_schema=None, method_contract=None):
    """Cache a complete audit by all selected source signatures and save provenance."""
    sources = {role: Path(path) for role, path in sources.items()}
    reference_revision, reference_schema = _reference_contract(
        pid, species, reference_revision, reference_schema)
    method_contract = _canonical_method_contract(method_contract)
    signature = dict(version=VERSION, cache_version=CACHE_VERSION, pipeline_id=pid, species=species,
                     reference_snapshot=reference_snapshot,
                     reference_revision=reference_revision, reference_schema=reference_schema,
                     method_contract=method_contract,
                     files=[(role, str(path.resolve()), path.stat().st_size, path.stat().st_mtime_ns)
                            for role, path in sorted(sources.items())])
    signature = json.loads(json.dumps(signature))
    destination = Path(destination)
    if destination.is_file():
        cached = json.loads(destination.read_text())
        if cached.get('input_signature') == signature:
            return cached
    report = audit_sources(pid, species, sources, reference_snapshot=reference_snapshot,
                           reference_revision=reference_revision,
                           reference_schema=reference_schema, method_contract=method_contract)
    report['input_signature'] = signature
    # Genomes are validated by the native builder; hash provenance is recorded
    # by its build report. Avoid reading multi-GB chromosomes to audit RNA labels.
    report['annotation_sha256'] = {role: _sha(str(path), path.stat().st_size, path.stat().st_mtime_ns)
                                   for role, path in sources.items()
                                   if role not in {'genome', 'adapter', 'adapters_fasta'}}
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', dir=destination.parent, delete=False) as handle:
        temporary = Path(handle.name)
        json.dump(report, handle, ensure_ascii=False)
        handle.write('\n')
    temporary.replace(destination)
    return report


def summary(report):
    return {key: report[key] for key in ('version', 'scope', 'status', 'annotation_units',
                                        'with_genomic_annotation', 'without_genomic_annotation',
                                        'records_with_alternate_names', 'reason_counts', 'annotation_sha256')}
