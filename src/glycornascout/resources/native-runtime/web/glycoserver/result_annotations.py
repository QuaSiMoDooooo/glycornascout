"""Attach source annotations to native candidate identities without changing selection."""
from __future__ import annotations

from collections import defaultdict
import csv
import gzip
import hashlib
import json
import logging
import os
from functools import lru_cache
from pathlib import Path
import re
import tempfile
from urllib.parse import unquote

from glycornascout.runtime import public_native_label

from .rna_views import interval_parts, read_rows

VERSION = 'candidate-annotations-v17'

# These labels are generated while references are compiled. They are useful for
# joining native records, but are not biological names or accessions and must not
# reach the public candidate annotation contract.
_GENERATED_SUFFIX = re.compile(
    r'__(?:span|source)_[0-9a-f]{12,64}|__locus[0-9]+$', re.IGNORECASE)
_KNOWN_TYPE_PREFIX = {
    'mrna', 'lncrna', 'snrna', 'snorna', 'mirna', 'trna', 'rrna',
    'misc_rna', 'ncrna', 'repeat', 'pre_mirna', 'premirna',
    'precursor_rna', 'antisense_rna', 'srna', 'srp_rna',
}
_ORIGINAL_NAME = re.compile(r'(?:^|\s)original_name:([^\s]+)', re.IGNORECASE)
_ORIGINAL_ID = re.compile(r'(?:^|\s)original_id:([^\s]+)', re.IGNORECASE)
_REFSEQ_SUFFIX = re.compile(r'_(NR|XR|NM|XM)_?(\d{6,9})(?:\.(\d+))?$', re.IGNORECASE)
_TRANSCRIPT_HEADER_FIELDS = re.compile(
    r'^(?:(?:cdna|ncrna)\s+\w+:\S+\s+gene:|direct_annotation\s+gene:)', re.IGNORECASE)


def _public_reference_label(value, *, strip_type=True):
    """Return a stable source label without compiler-only wrappers."""
    value = unquote(str(value or '')).strip()
    if not value:
        return ''
    value = _GENERATED_SUFFIX.sub('', value)
    if strip_type:
        separator = next((sep for sep in ('__', '|') if sep in value), '')
        prefix, remainder = value.split(separator, 1) if separator else ('', value)
        if prefix.casefold() in _KNOWN_TYPE_PREFIX:
            value = remainder
    return value


def _public_rna_name(value, *, strip_type=True):
    """Normalize a source name while retaining the biological name itself."""
    value = _public_reference_label(value, strip_type=strip_type)
    if _TRANSCRIPT_HEADER_FIELDS.match(value):
        return ''
    match = _ORIGINAL_NAME.search(value)
    if match:
        return _public_reference_label(match.group(1), strip_type=strip_type)
    # A few older compiled bundles used original_id for a name-like field.
    match = _ORIGINAL_ID.search(value)
    if match and value.split()[0].startswith(('MI', 'MIMAT')):
        return _public_reference_label(match.group(1), strip_type=strip_type)
    return value


def _public_reference_interval(value):
    parts = interval_parts(value)
    if not parts:
        return _public_reference_label(value)
    chrom, start, end, strand = parts
    return f'{_public_reference_label(chrom)}:{start}-{end}({strand})'



def _text(path):
    return (gzip.open if str(path).endswith('.gz') else open)(path, 'rt', encoding='utf-8')


def _table(path):
    with _text(path) as handle:
        yield from csv.DictReader(handle, delimiter=',' if str(path).endswith('.csv') else '\t')


def _location(chrom, start, end, strand, *, one_based=False):
    start, end = int(start), int(end)
    start -= int(one_based)
    if not str(chrom).strip() or start < 0 or end <= start or strand not in {'+', '-'}:
        raise ValueError('Invalid source annotation coordinates')
    return f'{chrom}:{start}-{end}({strand})'


def _cell24_public_identity(record, metadata=None):
    metadata = metadata or {}
    def clean(value, *, strip_type=False):
        value = _public_reference_label(value, strip_type=strip_type)
        value = _public_rna_name(value, strip_type=strip_type)
        prefix, separator, remainder = value.partition('__')
        rna_type = str(metadata.get('type') or '')
        known_types = {'mrna', 'lncrna', 'snrna', 'snorna', 'mirna', 'trna', 'rrna',
                       'misc_rna', 'ncrna', 'repeat'}
        if strip_type and separator and (prefix.casefold() == rna_type.casefold()
                                         or prefix.casefold() in known_types):
            value = remainder
        return value

    reference_id = ''
    for key in ('source_id', 'source_reference_id', 'canonical_reference_id'):
        if metadata.get(key):
            reference_id = clean(metadata[key], strip_type=True)
            break
    if not reference_id:
        reference_id = clean(metadata.get('RNAname') or metadata.get('reference_id') or record,
                             strip_type=True)
    name = ''
    for key in ('canonical_rna_name', 'rna_name', 'RNAname', 'display_name'):
        if metadata.get(key):
            name = clean(metadata[key])
            break
    if not name:
        name = clean(record) or reference_id
    refseq = _REFSEQ_SUFFIX.search(reference_id)
    if refseq:
        reference_id = f'{refseq.group(1).upper()}_{refseq.group(2)}'
        if refseq.group(3):
            reference_id += '.' + refseq.group(3)
        if not any(metadata.get(key) for key in ('canonical_rna_name', 'rna_name', 'RNAname', 'display_name')):
            name = refseq.string[:refseq.start()].replace('_', ' ').strip()
    return reference_id, name


def _new():
    return dict(reference_ids=set(), names=set(), genomic_intervals=set(),
                reference_intervals=set(), lengths=set(), sources=set(), gene_ids=set(),
                location_assemblies=set(), location_scopes=set(), name_order=[], preferred_name='',
                reference_scope='', source_records=[], reference_source_ids=set(), reference_kind='rna_reference', preferred_id='',
                location_reasons=set(), reference_hashes={}, genomic_mapping_records=[])


def _add(item, *, identifier='', name='', location='', length=None, source='', gene=''):
    for key, value in [('reference_ids', identifier), ('names', name),
                       ('genomic_intervals', location), ('sources', source), ('gene_ids', gene)]:
        if value and value not in {'-', 'NA', 'nan', 'None'}:
            value = unquote(str(value))
            item[key].add(value)
            if key == 'reference_ids' and not item['preferred_id']:
                item['preferred_id'] = value
            if key == 'names' and value not in item['name_order']:
                item['name_order'].append(value)
    if length is not None and int(length) > 0:
        item['lengths'].add(int(length))


def reference_sources(directory, design):
    """Use only the job's selected source contract; uploaded jobs never fall back."""
    import yaml
    from .literature import settings
    from .task_reference_sources import consumer
    directory = Path(directory)
    config = yaml.safe_load((directory/'config.yaml').read_text())
    bound = consumer(directory, config)
    if bound is not None:
        return bound.annotations(design)
    selected = Path(config['references'][design['species']])
    local = design.get('reference_source') == 'custom' or design.get('example_mode') == 'de-novo'
    if local:
        if not selected.resolve().is_relative_to(directory.resolve()):
            raise ValueError('Uploaded annotation reference leaves this job')
        upload = directory/('custom-reference' if design.get('reference_source') == 'custom' else 'example-reference')
        manifest = json.loads((upload/'web-reference.json').read_text())
        if manifest['pipeline_id'] != design['pipeline_id'] or manifest['species'] != design['species']:
            raise ValueError('Annotation source does not match the job')
        if selected.resolve() != (upload/manifest['reference_root']).resolve():
            raise ValueError('Selected annotation reference differs from the uploaded manifest')
        sources = {r['role']: selected/r['path'] for r in manifest['files']}
        if any(not p.resolve().is_relative_to(selected.resolve()) for p in sources.values()):
            raise ValueError('Annotation source leaves the uploaded reference')
    else:
        if selected.resolve() != Path(settings(design['pipeline_id'])['references'][design['species']]).resolve():
            raise ValueError('Saved reference differs from configured prepared reference')
        from .reference_contracts import prepared_sources
        sources = prepared_sources(design['pipeline_id'], design['species'])
    # Genomes and adapters do not contain RNA annotations and can be gigabytes.
    excluded = {
        'genome', 'adapter', 'adapters_fasta', 'repeat_fasta', 'trna_fasta',
        'DV_fasta', 'ZV_fasta', 'HCV_JFH1_fasta', 'retroviral_fasta',
        'projection_repeat', 'projection_trna', 'projection_loci', 'reference_loci',
        'assembly_report', 'compatible_annotation', 'annotation', 'metadata'}
    if design['pipeline_id'] == 'cell21':
        excluded.remove('metadata')
    return {role: path for role, path in sources.items() if role not in excluded}


def _fasta(path, wanted):
    """Stream full FASTA but retain only exact requested records, including descriptions."""
    with _text(path) as handle:
        header = None
        length = 0
        sequence_hash = hashlib.sha256()
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    yield header, length, sequence_hash.hexdigest()
                value = line[1:].strip()
                header = value if value.split()[0] in wanted else None
                length = 0
                sequence_hash = hashlib.sha256()
            elif header is not None:
                sequence = ''.join(line.split()).upper().replace('U', 'T')
                length += len(sequence)
                sequence_hash.update(sequence.encode('ascii'))
        if header is not None:
            yield header, length, sequence_hash.hexdigest()


def _header(item, header, length, source):
    identity, _, description = header.partition(' ')
    # GENCODE's documented pipe-delimited transcript header carries stable IDs,
    # transcript name, gene name and spliced length. Keep the native compound key.
    parts = identity.split('|')
    if len(parts) >= 8 and parts[6].isdigit():
        _add(item, identifier=parts[0], name=parts[4], gene=parts[1], length=length, source=source)
        return
    blocks = re.findall(r'\[([^\]]+)\]', description)
    # miRBase FASTA records use ``<name> <MIMAT/MI accession>
    # original_name:<name>``.  Keep the stable accession as the public ID and
    # the source name as the public label; the wrapper is compiler metadata.
    original_name = _ORIGINAL_NAME.search(description)
    accession = re.search(r'\b(?:MIMAT|MI)\d{7,9}\b', description)
    if original_name:
        _add(item, identifier=accession.group(0) if accession else identity,
             name=_public_rna_name(original_name.group(1)), length=length, source=source)
        if accession:
            item['preferred_id'] = accession.group(0)
        return
    _add(item, identifier=identity, length=length, source=source)
    for block in blocks:
        attrs = dict(part.split('=', 1) for part in block.split(';') if '=' in part)
        _add(item, name=attrs.get('geneName') or attrs.get('product', ''), gene=attrs.get('geneID', ''))
        record = dict(reference_id=identity, rna_name=unquote(attrs.get('geneName') or attrs.get('product', '')),
                      gene_id=attrs.get('geneID', ''), accession=attrs.get('ncbiID', ''), genomic_intervals=[])
        item['source_records'].append(record)
        for value in attrs.get('location', '').split(','):
            match = re.fullmatch(r'([^:]+):(\d+)\.\.(\d+):([+-])', value)
            if match:
                chrom, start, end, strand = match.groups()
                place = _location(chrom, start, end, strand, one_based=True)
                if chrom.startswith(('NR_', 'XR_', 'NM_', 'XM_')):
                    item['reference_intervals'].add(place)
                else:
                    _add(item, location=place)
                    record['genomic_intervals'].append(place)
    # Plain descriptive headers are annotations too; never parse arbitrary IDs as names.
    if description and not blocks and not re.search(r'(?:^|[;\s])(?:gene_source|gene_biotype|transcript_biotype)=', description):
        _add(item, name=description)


def _gtf(path, data):
    exons = defaultdict(list)
    with_gene_span = set()
    with _text(path) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            values = line.rstrip('\n').split('\t')
            if len(values) != 9:
                raise ValueError('Invalid source GTF row')
            chrom, source, feature, start, end, _, strand, _, attributes = values
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', attributes))
            ident = attrs.get('gene_id')
            if ident not in data:
                continue
            item = data[ident]
            _add(item, identifier=ident, name=attrs.get('gene_name', ''), gene=ident, source='gtf: '+source)
            if feature == 'gene':
                with_gene_span.add(ident)
                place = _location(chrom, start, end, strand, one_based=True)
                if chrom.startswith(('NR_', 'XR_', 'NM_', 'XM_')):
                    item['reference_intervals'].add(place)
                else:
                    _add(item, location=place)
            if feature == 'exon':
                exons[(ident, chrom, strand)].append((int(start)-1, int(end)))
    totals = defaultdict(int)
    for (ident, chrom, strand), spans in exons.items():
        merged = []
        for start, end in sorted(spans):
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(end, merged[-1][1])
            else:
                merged.append([start, end])
        totals[ident] += sum(end-start for start, end in merged)
        if ident not in with_gene_span:
            _add(data[ident], location=_location(chrom, min(a for a,b in spans), max(b for a,b in spans), strand))
    for ident, length in totals.items():
        _add(data[ident], length=length)


def _ev(sources, data):
    fmap = {r['feature_id']: r for r in _table(sources['feature_map'])}
    amap = {r['feature_id']: r for r in _table(sources['feature_author_map'])} if 'feature_author_map' in sources else {}
    gmap = {r['feature_id']: r for r in _table(sources['feature_gene_map'])} if 'feature_gene_map' in sources else {}
    gene_data = {r['gene_id']: data['gene:'+r['gene_id']] for r in gmap.values() if 'gene:'+r['gene_id'] in data}
    if gene_data:
        _gtf(sources['gene_annotation'], gene_data)
        for row in gmap.values():
            if row['gene_id'] in gene_data:
                item = gene_data[row['gene_id']]
                item['preferred_name'] = row['gene_name']
                item['location_assemblies'].add(row['assembly'])
                item['location_scopes'].add('Full gene span')
                item['length_basis'] = 'Merged exonic gene length'
    with _text(sources['features']) as handle:
        for values in csv.reader(handle, delimiter='\t'):
            chrom, start, end, fid = values[:4]
            info = fmap.get(fid, {})
            author = amap.get(fid, {})
            if fid in gmap:
                continue  # The native unit is the full GTF gene, not this feature span.
            key = ('author:'+author['author_id'] if author else
                   'miRNA:'+info['display_name'] if info.get('feature_class') == 'miRNA' else
                   'rnacentral:'+info['feature_class']+'|'+info['display_name'] if info else None)
            if key not in data:
                continue
            strand = values[6]  # Native BED8: column 7, not standard BED6.
            display_name = info.get('display_name') or fid
            rnacentral = re.search(r'URS[0-9A-F]{10}(?:[_/]\d+)?', display_name, re.IGNORECASE)
            reference_id = (author.get('author_id') or info.get('reference_id') or
                            (rnacentral.group(0).replace('/', '_') if rnacentral else display_name))
            name = author.get('author_name') or info.get('rna_name') or display_name
            if rnacentral and name == display_name:
                name = rnacentral.group(0).replace('/', '_')
            _add(data[key], identifier=reference_id,
                 name=name,
                 location=_location(chrom, start, end, strand), length=int(end)-int(start),
                 source='feature_map / features'+(' / feature_author_map' if author else ''))
            if not author and name:
                data[key]['preferred_name'] = name


def _transcript_names(path, links, data):
    """Read both declared-column and native headerless transcript-to-type tables."""
    by_source = defaultdict(set)
    for ident in data:
        by_source[ident.split('|')[0]].add(ident)
    with _text(path) as handle:
        reader = csv.reader(handle, delimiter='\t')
        first = next(reader, [])
        if not first:
            return
        if first[0] == 'transcript_id':
            rows = (dict(zip(first, values)) for values in reader)
        else:
            from itertools import chain
            columns = ['transcript_id', 'gene_id', 'gene_name', 'gene_type', 'transcript_type']
            rows = (dict(zip(columns, values)) for values in chain([first], reader))
        for row in rows:
            for ident in by_source.get(row['transcript_id'], ()):
                item = data[ident]
                # A GENCODE transcript label in the FASTA is already authoritative.
                parts = ident.split('|')
                if len(parts) >= 8 and parts[6].isdigit():
                    continue
                name = row.get('transcript_name') or row.get('gene_name')
                if name:
                    item['preferred_name'] = unquote(name)
                    _add(item, name=name, source='tx2type')


def _reference_location(item, chrom, start, end, strand, *, scope, kind='rna_reference', one_based=False):
    item['reference_intervals'].add(_location(chrom, start, end, strand, one_based=one_based))
    item['reference_source_ids'].add(chrom)
    item['reference_scope'] = scope
    item['reference_kind'] = kind


def _coordinate_sidecar(path, data, *, authoritative=False, separate_precursors=True):
    """Join typed source intervals by exact identity; never guess versions or assemblies."""
    links = defaultdict(set)
    for ident, item in data.items():
        links[ident].add(ident)
        for reference_id in item['reference_ids']:
            links[reference_id].add(ident)
        # Coordinate sidecars may retain the source FASTA name (for example
        # hsa-miR-... for a mature miRBase record) rather than its accession.
        for name in item['names']:
            links[name].add(ident)
    replaced = set()
    for row in _table(path):
        if separate_precursors and row.get('reference_role') == 'hairpin':
            continue  # miRDeep reports mature RNAs; precursor IDs have a separate namespace.
        for ident in links.get(row['reference_id'], ()):
            item = data[ident]
            kind = row.get('location_kind', 'genomic')
            expected = row.get('reference_sha256', '')
            if expected and item['reference_hashes'].get(row['reference_id']) != expected:
                raise ValueError('Coordinate sidecar sequence checksum mismatch: '+row['reference_id'])
            if row.get('reason'):
                item['location_reasons'].add(row['reason'])
            if kind == 'genomic':
                if authoritative and ident not in replaced:
                    item['genomic_intervals'].clear()
                    item['location_assemblies'].clear()
                    item['location_scopes'].clear()
                    replaced.add(ident)
                if row['chrom'].startswith(('NR_', 'XR_', 'NM_', 'XM_')):
                    raise ValueError('RNA accession cannot be a genomic coordinate')
                _add(item, location=_location(row['chrom'], row['start_0'], row['end_exclusive'], row['strand']),
                     source='rna_coordinates')
                if row.get('assembly'):
                    item['location_assemblies'].add(row['assembly'])
                if row.get('location_scope'):
                    item['location_scopes'].add(row['location_scope'])
                item['genomic_mapping_records'].append({key: row[key] for key in (
                    'reference_id', 'chrom', 'start_0', 'end_exclusive', 'strand',
                    'assembly', 'location_scope', 'source', 'reference_sha256', 'reason', 'mapping_method') if row.get(key)})
            elif kind in {'reference_sequence', 'rna_reference'}:
                _reference_location(item, row['chrom'], row['start_0'], row['end_exclusive'], row['strand'],
                                    scope=row['location_scope'], kind=kind)
                _add(item, source='rna_coordinates')
            else:
                raise ValueError('Unknown source coordinate system')


def build_annotations(directory, design, sources=None, *, native=None):
    """Create one annotation record per native RNA identity, preserving one-to-many matches."""
    directory = Path(directory)
    native = Path(native or directory/'analysis/native')
    candidates = read_rows(directory/'analysis/result/candidates.tsv')
    data = {r['rna_id']: _new() for r in candidates}
    pid = design['pipeline_id']
    for row in candidates:
        description = (row.get('description') or '').strip()
        if description and description != row['rna_id'] and not description.startswith('RNA-level candidate'):
            _add(data[row['rna_id']], name=description)
    inputs = {'candidates': directory/'analysis/result/candidates.tsv'}
    if (directory/'config.yaml').is_file():
        inputs['config'] = directory/'config.yaml'
    if pid == 'cell21':
        # Native projection defines the occurrence; the selected full RNA defines
        # its sequence length. A genomic span can contain introns.
        import yaml
        from .reference_sequences import SNAPSHOT, sequences
        config = yaml.safe_load(inputs['config'].read_text()) if 'config' in inputs else {}
        local = design.get('reference_source') == 'custom' or design.get('example_mode') == 'de-novo'
        if local:
            manifest = directory/('custom-reference' if design.get('reference_source') == 'custom'
                                  else 'example-reference')/'web-reference.json'
        else:
            selected = config.get('references', {}).get(design['species'])
            manifest = Path(selected)/'web-assets.json' if selected else None
        selected_manifest = json.loads(manifest.read_text()) if manifest and manifest.is_file() else {}
        snapshot = selected_manifest.get('reference_snapshot')
        source_bound = (config.get('reference_snapshot') == SNAPSHOT or snapshot == SNAPSHOT
                        or isinstance(config.get('web_source_binding'), dict)
                        or any(design.get(key) for key in
                               ('reference_revision', 'reference_variant', 'reference_schema')))
        if sources is None:
            # Historical Cell21 results already carry their inline annotations;
            # they must not acquire a dependency on today's Prepared selection.
            sources = reference_sources(directory, design) if source_bound else {}
        source_bound = source_bound or 'rna_fasta' in sources
        unique = {(row['rna_id'], row.get('annotation_locus', '')): row for row in candidates}
        lengths = {}
        if source_bound:
            if not {'metadata', 'rna_fasta'} <= sources.keys():
                raise ValueError('Selected Cell21 annotation requires its complete RNA metadata and FASTA')
            inputs.update({role: sources[role] for role in ('metadata', 'rna_fasta')})
            contexts = sequences('cell21', lambda role: sources[role], list(unique.values()))
            lengths = {key: len(item['sequence']) for key, item in zip(unique, contexts)}
        for row in candidates:
            key = (row['rna_id'], row.get('annotation_locus', ''))
            place = row.get('annotation_locus', '')
            parts = interval_parts(place)
            _add(data[row['rna_id']], identifier=row['rna_id'], name=row.get('description', ''),
                 location=place, length=lengths[key] if source_bound else parts[2]-parts[1] if parts else None,
                 source=row.get('projection_source') or row.get('sources', 'Native RNA annotation'))
            if source_bound:
                _add(data[row['rna_id']], source='metadata / rna_fasta')
                data[row['rna_id']]['length_basis'] = 'Full spliced RNA sequence'
    else:
        sources = reference_sources(directory, design) if sources is None else sources
        inputs.update(sources)
        if pid in {'surface', 'merr'}:
            _gtf(sources['gtf'], data)
        elif pid == 'ev':
            _ev(sources, data)
        else:
            # Map exact reference record IDs to every candidate which uses them.
            links = defaultdict(set)
            if pid == 'cell24':
                from .cell24_annotations import DESCRIPTION, POLICY, representatives
                selected_by_group = defaultdict(dict)
                preferred_by_group = defaultdict(dict)
                for candidate in candidates:
                    if candidate.get('sequence'):
                        group = str(candidate.get('group_id') or 'Unassigned')
                        selected_by_group[group][candidate['sequence']] = candidate['rna_id']
                cohort_annotations = native/'cohort/small-rna-annotations.tsv'
                if cohort_annotations.is_file():
                    inputs['sequence_representatives'] = cohort_annotations
                    for row in _table(cohort_annotations):
                        group = str(row.get('group_id') or 'Unassigned')
                        if row['species'] == design['species'] and row['sequence'] in selected_by_group[group]:
                            value = (row['RNAname'], row['stage'])
                            preferred = preferred_by_group[group]
                            if row['sequence'] in preferred and preferred[row['sequence']] != value:
                                raise ValueError('Conflicting Cell24 cohort representatives')
                            preferred[row['sequence']] = value
                    for group, selected in selected_by_group.items():
                        if set(preferred_by_group[group]) != set(selected):
                            raise ValueError('Cell24 cohort representatives do not cover the candidates')
                for row in candidates:
                    if row.get('sequence'):
                        _add(data[row['rna_id']], length=len(row['sequence']), source='Native candidate sequence')
                for sample in design.get('samples', []):
                    path = native/'samples'/sample['sample_id']/'sequence-annotations.tsv'
                    inputs['alignment:'+sample['sample_id']] = path
                chosen_by_group = {}
                for group, selected in selected_by_group.items():
                    sample_ids = [
                        sample['sample_id'] for sample in design.get('samples', [])
                        if str(sample.get('group_id') or 'Unassigned') == group
                    ]
                    chosen_by_group[group] = representatives(
                        native, sample_ids, selected, preferred_by_group[group]
                    )
                requested_names = {
                    row['RNAname']
                    for chosen in chosen_by_group.values()
                    for row in chosen.values()
                    if row['stage'] == 'ncrna'
                }
                metadata_index = {}
                if 'ncrna_metadata' in sources:
                    for metadata in _table(sources['ncrna_metadata']):
                        if metadata.get('reference_id') in requested_names or metadata.get('RNAname') in requested_names:
                            metadata_index[metadata.get('reference_id', '')] = metadata
                            metadata_index[metadata.get('RNAname', '')] = metadata
                for group, chosen in chosen_by_group.items():
                    selected = selected_by_group[group]
                    for sequence, row in chosen.items():
                        ident = selected[sequence]
                        item = data[ident]
                        item['representative_sample'] = row['source_sample']
                        item['annotation_policy'] = POLICY
                        item['annotation_policy_description'] = DESCRIPTION
                        if row['stage'] == 'ncrna':
                            record = row['RNAname']
                            metadata = metadata_index.get(record, {})
                            source_id, public_name = _cell24_public_identity(record, metadata)
                            item['names'] = {public_name}
                            item['name_order'] = [public_name]
                            item['preferred_name'] = public_name
                            links[record].add(ident)
                            links[source_id].add(ident)
                            _add(item, identifier=source_id, name=public_name, source='ncrna_fasta')
                            coordinate_id = (source_id if metadata.get('source_id')
                                             or metadata.get('source_reference_id')
                                             or metadata.get('canonical_reference_id') else record)
                            place = _location(coordinate_id, row['start'], row['end'], row['strand'])
                            item['reference_intervals'].add(place)
                            item['reference_source_ids'].add(source_id)
                        else:
                            item['names'] = {row['RNAname']}
                            _add(item, location=_location(row['RNAname'], row['start'], row['end'], row['strand']),
                                 source='Native genome alignment')
                fasta_roles = ['ncrna_fasta']
                if 'ncrna_metadata' in sources:
                    for metadata in _table(sources['ncrna_metadata']):
                        # Native Cell24 retained the exact alignment record; display its
                        # source accession and canonical name from the selected metadata.
                        for ident in links.get(metadata['RNAname'], set()) | links.get(metadata['reference_id'], set()):
                            item = data[ident]
                            source_id, public_name = _cell24_public_identity(
                                metadata.get('reference_id') or metadata.get('RNAname', ''), metadata)
                            item['names'] = {public_name}
                            item['name_order'] = [public_name]
                            item['preferred_name'] = public_name
                            _add(item, identifier=source_id, name=public_name, source='ncrna_metadata')
                            place = _location(metadata['chrom'],metadata['start_0'],metadata['end_exclusive'],metadata['strand'])
                            if metadata['location_kind'] == 'genomic':
                                _add(item, location=place)
                                item['location_assemblies'].add(metadata['assembly'])
                                item['location_scopes'].add(metadata['location_scope'])
                            else:
                                # Use the standard RefSeq accession as the single display ID.
                                item['reference_ids'] = {metadata['chrom']}
                                item['reference_intervals'] = {
                                    _location(metadata['chrom'], *interval_parts(alignment)[1:])
                                    for alignment in item['reference_intervals']
                                }
                                # The full RefSeq span is reference metadata, not a read alignment.
                                # Keep only the actual native RNA-reference intervals above.
            elif pid in {'spcgrna', 'tnorna'}:
                fasta_roles = ['mature', 'blast_fasta']
                for ident in data:
                    kind, _, record = ident.partition('|')
                    links[record].add(ident)
                for row in _table(sources['blast_metadata']):
                    ident = row['rna_class']+'|'+row['canonical_id']
                    if ident in data:
                        links[row['subject_id']].add(ident)
                        _add(data[ident], identifier=row['canonical_id'], name=row['canonical_id'],
                             source=row.get('source') or 'blast_metadata')
                        # Preserve source intervals; a selected coordinate sidecar supplies
                        # direct source annotations and mature-miRNA genomic intervals.

                        match = re.fullmatch(r'([^/]+)/([0-9]+)-([0-9]+)', row['canonical_id'])
                        if match:
                            chrom, a, b = match.groups(); a, b = int(a), int(b)
                            strand = '+' if a <= b else '-'
                            _reference_location(data[ident], chrom, min(a,b), max(a,b), strand,
                                                scope='Rfam source-sequence interval', kind='reference_sequence', one_based=True)
            else:
                fasta_roles = ['transcripts']
                for ident in data:
                    links[ident].add(ident)
            for role in fasta_roles:
                if role not in sources:
                    continue
                for header, length, sequence_hash in _fasta(sources[role], links):
                    record = header.split()[0]
                    for ident in links[record]:
                        for key in {record, record.split('|')[0], ident.partition('|')[2]} | data[ident]['reference_ids']:
                            if key:
                                data[ident]['reference_hashes'][key] = sequence_hash
                        if pid == 'cell24':
                            # Keep the representative name; source headers may supply locations.
                            other = _new(); _header(other, header, length, role)
                            data[ident]['genomic_intervals'].update(other['genomic_intervals'])
                        elif role == 'blast_fasta':
                            _add(data[ident], length=length, source=role)
                            if not data[ident]['reference_intervals']:
                                _reference_location(data[ident], ident.partition('|')[2], 0, length, '+', scope='Full RNA reference sequence')
                        else:
                            _header(data[ident], header, length, role)
                            reference_id = header.split()[0].split('|')[0]
                            _reference_location(data[ident], reference_id, 0, length, '+', scope='Full RNA reference sequence')
                            if pid in {'spcgrna','tnorna'} and not data[ident]['names']:
                                _add(data[ident], name=record)
            if pid == 'ont':
                for row in _table(sources['tx2gene']):
                    if row['transcript_id'] in data:
                        data[row['transcript_id']]['preferred_name'] = unquote(row['gene_name'])
                        data[row['transcript_id']]['preferred_id'] = row['source_transcript_id']
                        _add(data[row['transcript_id']], identifier=row['source_transcript_id'], name=row['gene_name'],
                             gene=row['gene_id'], source='tx2gene',
                             location=_location(row['chromosome'], row['start_1'], row['end_1'], row['strand'], one_based=True))
            if pid in {'amour', 'scoops'} and 'tx2type' in sources:
                _transcript_names(sources['tx2type'], links, data)
            if pid in {'rpal','vegf'}:
                role = ('rna_metadata' if 'rna_metadata' in sources else
                        'transcript_details' if pid == 'rpal' and 'transcript_details' in sources else
                        'transcript_family' if pid == 'rpal' else 'transcripts_metadata')
                for row in _table(sources[role]):
                    ident = row['transcript_id']
                    if ident in data:
                        name = row.get('rna_name') or row.get('gene_name') or row.get('product', '')
                        if name:
                            data[ident]['preferred_name'] = unquote(name)
                        _add(data[ident], name=name, source=role, gene=row.get('gene_id',''))
                if 'rna_catalog' in sources:
                    for row in _table(sources['rna_catalog']):
                        ident = row['reference_id']
                        if ident in data:
                            for alias in json.loads(row.get('alternate_reference_ids') or '[]'):
                                _add(data[ident], identifier=alias, source='rna_catalog')
    if pid != 'cell21' and 'rna_coordinates' in sources:
        _coordinate_sidecar(sources['rna_coordinates'], data, authoritative=pid in {'spcgrna', 'tnorna'},
                            separate_precursors=pid not in {'rpal', 'vegf'})
    output = {}
    for ident, item in data.items():
        # Normalize every source-derived label at the single public annotation
        # boundary. Native candidate keys remain unchanged for joins and detail
        # lookups, while IDs and names exposed to users stay source-backed.
        item['reference_ids'] = {_public_reference_label(value) for value in item['reference_ids'] if _public_reference_label(value)}
        item['names'] = {_public_rna_name(value) for value in item['names'] if _public_rna_name(value)}
        item['name_order'] = [_public_rna_name(value) for value in item['name_order'] if _public_rna_name(value)]
        item['preferred_name'] = _public_rna_name(item['preferred_name'])
        item['preferred_id'] = _public_reference_label(item['preferred_id'])
        item['reference_intervals'] = {_public_reference_interval(value) for value in item['reference_intervals']}
        item['reference_source_ids'] = {_public_reference_label(value) for value in item['reference_source_ids']}
        names = sorted(item['names'])
        ids = sorted(item['reference_ids'])
        primary_id = item['preferred_id'] if item['preferred_id'] in ids else (ids[0] if ids else '')
        preferred = item['preferred_name'] or next((n for n in item['name_order'] if n in item['names']), '')
        representative_name = preferred or (names[0] if names else primary_id or 'Not annotated')
        if pid == 'cell24' and not primary_id and re.fullmatch(
                r'URS[0-9A-F]{10}(?:[_/]\d+)?', representative_name, re.IGNORECASE):
            # Older Cell24 bundles retain the RNAcentral accession as the
            # representative name but have no source_id column. Keep that
            # source-backed accession as the public RNA ID.
            primary_id = representative_name.replace('/', '_')
            ids = [primary_id]
        elif pid == 'cell24' and not primary_id:
            fallback_id, fallback_name = _cell24_public_identity(representative_name)
            if fallback_id != representative_name:
                primary_id = fallback_id
                ids = [primary_id]
                representative_name = fallback_name
        # A label equal to the accession remains a reference label, not a gene symbol.
        output[ident] = dict(rna_id=ident, reference_ids=[primary_id] if primary_id else [], rna_name=representative_name,
                            alternate_reference_ids=[identifier for identifier in ids if identifier != primary_id], alternate_rna_names=[n for n in names if n != representative_name],
                            name_policy='Source metadata name, then first reference annotation',
                            source_records=item['source_records'],
                            genomic_mapping_records=item['genomic_mapping_records'],
                            location_notes=sorted(item['location_reasons']),
                            genomic_intervals=sorted(item['genomic_intervals']),
                            reference_intervals=sorted(item['reference_intervals']),
                            sequence_length=next(iter(item['lengths'])) if len(item['lengths']) == 1 else None,
                            sequence_lengths=sorted(item['lengths']), gene_ids=sorted(item['gene_ids']),
                            annotation_sources=sorted(item['sources']),
                            location_assemblies=sorted(item['location_assemblies']),
                            location_scopes=sorted(item['location_scopes']),
                            annotation_status='available' if ids else 'unavailable',
                            location_status='available' if item['genomic_intervals'] else item['reference_kind'] if item['reference_intervals'] else 'not_provided',
                            reference_location_kind=item['reference_kind'],
                            reference_source_ids=sorted(item['reference_source_ids']),
                            reference_location_scope=item['reference_scope'] or ('Aligned candidate fragment' if pid == 'cell24' and item['reference_intervals'] else ''),
                            location_reason='' if item['genomic_intervals'] else '; '.join(sorted(item['location_reasons'])) or (
                                'No verified genomic mapping is supplied for the selected RefSeq RNA accession; RNA-reference fragment coordinates are retained'
                                if pid == 'cell24' else 'The selected reference bundle does not supply an exact, version-matched genomic mapping for this RNA'),
                            length_basis=item.get('length_basis') or ('Candidate sequence' if pid == 'cell24' else 'Merged exonic gene length' if pid in {'surface','merr'} else 'Annotated RNA interval' if pid in {'cell21','ev'} else 'RNA reference sequence'))
        if pid == 'cell24':
            output[ident]['name_policy'] = item.get('annotation_policy', 'cell24-first-sequence-representative-v1')
            for key in ('representative_sample', 'annotation_policy', 'annotation_policy_description'):
                if key in item:
                    output[ident][key] = item[key]
    validate_annotation_records(output)
    from .workflow import sha256
    quality = dict(total=len(output),
                   multiple_primary_ids=sum(len(r['reference_ids']) > 1 for r in output.values()),
                   with_genomic_location=sum(bool(r['genomic_intervals']) for r in output.values()),
                   with_rna_reference_only=sum(not r['genomic_intervals'] and bool(r['reference_intervals']) for r in output.values()),
                   without_location=sum(not r['genomic_intervals'] and not r['reference_intervals'] for r in output.values()),
                   with_alternate_names=sum(bool(r['alternate_rna_names']) for r in output.values()))
    return dict(version=VERSION, workflow_id=public_native_label(pid), annotation_quality=quality, species=design['species'], assembly=design.get('assembly',''),
                coordinate_system='0-based, half-open; strand explicit', candidates=output,
                source_sha256={key:sha256(path) for key,path in inputs.items()},
                input_signature=_signature(inputs, design))


def validate_annotation_records(records):
    """Reject ambiguous primary identities and misclassified coordinates at every write."""
    for ident, row in records.items():
        if len(row['reference_ids']) > 1 or not row['rna_name']:
            raise ValueError('Candidate primary identity is ambiguous: '+ident)
        public_labels = [*row['reference_ids'], *row.get('alternate_reference_ids', [])]
        if any(value != _public_reference_label(value) for value in public_labels):
            raise ValueError('Candidate reference ID contains a generated label: '+ident)
        public_names = [row['rna_name'], *row.get('alternate_rna_names', [])]
        if any(value != _public_rna_name(value) for value in public_names):
            raise ValueError('Candidate RNA name contains a generated label: '+ident)
        for place in row['genomic_intervals']:
            parts = interval_parts(place)
            if not parts or parts[0].startswith(('NR_', 'XR_', 'NM_', 'XM_')):
                raise ValueError('Invalid candidate genomic coordinate: '+ident)
        if any(not interval_parts(place) for place in row['reference_intervals']):
            raise ValueError('Invalid candidate reference coordinate: '+ident)
        if not row['genomic_intervals'] and not row['location_reason']:
            raise ValueError('Missing candidate location requires an explicit reason: '+ident)


def _signature(inputs, design):
    reference = {key: design.get(key) for key in
                 ('reference_snapshot', 'reference_revision', 'reference_variant', 'reference_schema')}
    return dict(version=VERSION,
                design=hashlib.sha256(json.dumps(design,sort_keys=True).encode()).hexdigest(),
                reference=reference,
                files=[dict(role=k,path=str(p.absolute()),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
                       for k,p in sorted(inputs.items())])


def _compatible_signature(saved, current, design):
    if not isinstance(saved, dict) or saved.get('version') not in {
            VERSION, 'candidate-annotations-v16'}:
        return False
    if saved['version'] == VERSION:
        return saved == current
    legacy = {key: value for key, value in current.items() if key != 'reference'}
    legacy['version'] = 'candidate-annotations-v16'
    return ('reference' not in saved
            and not any(design.get(key) for key in
                        ('reference_revision', 'reference_variant', 'reference_schema'))
            and saved == legacy)


def save_annotations(directory, design, sources=None, *, native=None):
    value = build_annotations(directory, design, sources, native=native)
    path = Path(directory)/'analysis/result/candidate-annotations.json'
    with tempfile.NamedTemporaryFile('w', dir=path.parent, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            json.dump(value, handle, ensure_ascii=False, indent=2); handle.write('\n')
            handle.flush(); os.fsync(handle.fileno())
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
    return value


def load_annotations(directory, design):
    directory = Path(directory)
    path = directory/'analysis/result/candidate-annotations.json'
    generation = directory/'demo-generation.json'
    if generation.is_file():
        # A completed demo seals the annotation and candidate files together.
        # Reader upgrades must not discard or rewrite those saved records.
        return _sealed_annotations(_stamp(generation), _stamp(path),
                                   _stamp(path.with_name('candidates.tsv')),
                                   design['pipeline_id'], design['species'])
    try:
        value = _read_saved_annotations(*_stamp(path))
        files = {row['role']: Path(row['path']) for row in value['input_signature']['files']}
        if isinstance(value.get('candidates'), dict) and value.get('version') in {
                VERSION, 'candidate-annotations-v16'}:
            current = _signature(files, design)
            if _compatible_signature(value['input_signature'], current, design):
                return value
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return save_annotations(directory, design)


def _stamp(path):
    stat = path.stat()
    return str(path.resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ino


@lru_cache(maxsize=4)
def _sealed_annotations(generation_stamp, annotation_stamp, candidate_stamp, pipeline_id, species):
    from .workflow import sha256

    generation = Path(generation_stamp[0])
    report = json.loads(generation.read_text(encoding='utf-8'))
    if report.get('state') != 'ready' or report.get('directory') != str(generation.parent):
        raise ValueError('Invalid saved demo annotation receipt')
    for stamp in (annotation_stamp, candidate_stamp):
        path = Path(stamp[0])
        role = path.relative_to(generation.parent).as_posix()
        if sha256(path) != report['artifacts'].get(role) or _stamp(path) != stamp:
            raise ValueError('Saved demo annotation or candidate file changed')
    value = _read_saved_annotations(*annotation_stamp)
    saved_workflow = value.get('workflow_id') or public_native_label(value.get('pipeline_id', ''))
    if (saved_workflow, value.get('species')) != (public_native_label(pipeline_id), species):
        raise ValueError('Saved demo annotations refer to a different workflow or species')
    if value.get('version') not in {VERSION, *(f'candidate-annotations-v{version}' for version in range(10, 17))}:
        raise ValueError('Unsupported saved demo annotation format')
    if value['version'] != VERSION:
        value = _project_saved_annotations(value)
    validate_annotation_records(value['candidates'])
    return value


def _project_saved_annotations(value):
    """Normalize display labels in saved annotations without changing their coordinates."""
    value = dict(value)
    if 'workflow_id' not in value and value.get('pipeline_id'):
        value['workflow_id'] = public_native_label(value['pipeline_id'])
    value.pop('pipeline_id', None)
    records = {}
    for ident, saved in value['candidates'].items():
        row = dict(saved)
        raw_name = row['rna_name']
        for key in ('reference_ids', 'alternate_reference_ids', 'reference_source_ids'):
            row[key] = list(dict.fromkeys(filter(None, map(_public_reference_label, row.get(key, [])))))
        # Older compiled miRBase annotations saved the accession in the name.
        mature = re.fullmatch(r'(MIMAT\d{7,9})\s+original_name:\S+', raw_name)
        if mature and ident.startswith('miRNA|'):
            row['reference_ids'] = [mature[1]]
        names = list(dict.fromkeys(filter(None, map(_public_rna_name, row.get('alternate_rna_names', [])))))
        row['rna_name'] = (_public_rna_name(raw_name) or next(iter(names), '')
                           or next(iter(row['reference_ids']), 'Not annotated'))
        row['alternate_rna_names'] = [name for name in names if name != row['rna_name']]
        row['alternate_reference_ids'] = [
            identifier for identifier in row['alternate_reference_ids']
            if identifier not in row['reference_ids']]
        row['reference_intervals'] = list(dict.fromkeys(map(_public_reference_interval, row.get('reference_intervals', []))))
        records[ident] = row
    return dict(value, candidates=records)


@lru_cache(maxsize=4)
def _read_saved_annotations(path, size, modified_ns, inode):
    value = json.loads(Path(path).read_text(encoding='utf-8'))
    if isinstance(value, dict) and value.get('version') == VERSION and isinstance(value.get('candidates'), dict):
        return _project_saved_annotations(value)
    return value


def annotate_summaries(directory, design, rows, *, annotations=None):
    """Shared by the list and detail APIs; never change native identity or evidence."""
    if annotations is None:
        annotations = annotations_for_display(directory, design)
    for row in rows:
        annotation = annotations.get(row['rna_id'])
        if annotation:
            row.update(annotation)
        else:
            row.update(annotation_status='unavailable', annotation_sources=[], reference_ids=[],
                       reference_intervals=[], location_status='unavailable',
                       location_reason='Selected reference annotation could not be loaded')
    return rows


def annotations_for_display(directory, design):
    try:
        return load_annotations(directory, design)['candidates']
    except (OSError, ValueError, KeyError, TypeError):
        logging.getLogger(__name__).exception('Could not load selected reference annotations for %s', directory)
        return {}
