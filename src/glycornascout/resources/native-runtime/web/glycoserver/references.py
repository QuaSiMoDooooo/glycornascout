"""Allowlisted multi-species reference bundles and custom reference validation."""
from __future__ import annotations

import csv
import gzip
import json
import re
import shutil
import subprocess
from pathlib import Path

from .workflow import ARCHIVE, MOUSE_ARCHIVE, PIPELINE, sha256

ROOT = PIPELINE / 'test/multi-species_26_10_12'
ASSEMBLIES = {
    'human': 'GRCh38', 'mouse': 'GRCm39', 'rat': 'GRCr8',
    'zebrafish': 'GRCz11', 'fruit-fly': 'BDGP6.54',
    'yeast': 'R64-1-1', 'arabidopsis': 'TAIR10',
}
SPECIES_NAME = re.compile(r'^[A-Za-z][A-Za-z0-9 _-]{1,79}$')
REFERENCE_KEYS = {'site': ('genome_fasta', 'annotation_tsv'),
                  'rna': ('genome_fasta', 'rna_fasta')}
SITE_COLUMNS = ('chrom', 'start', 'end', 'strand', 'rna_id', 'rna_type',
                'source', 'source_id', 'gene_id')


def route(design):
    return 'rna' if design.get('protocol') == 'rna_enrichment' else 'site'


def source(design):
    return design.get('reference_source', 'archive')


def default_source(route_name, species):
    return 'archive' if (route_name, species) in {('site', 'human'), ('rna', 'mouse')} else 'catalog'


def archive_downloads(route_name, species):
    """Expose archive-compatible files for the two frozen route/species pairs."""
    if (route_name, species) == ('site', 'human'):
        historic = ROOT / 'site-level/references/human/GRCh38/archived-2025'
        manifest = json.loads((historic / 'manifest.json').read_text(encoding='utf-8'))
        return {'manifest.json': historic / 'manifest.json',
                'genome.fa': Path(manifest['genome_fasta']),
                'annotation.tsv': historic / 'annotation.tsv',
                'archived-annotation.bed': Path(manifest['historical_annotation'])}
    if (route_name, species) == ('rna', 'mouse'):
        generic = ROOT / 'RNA-level/references/mouse/GRCm39/rnacentral-27/manifest.json'
        info = json.loads(generic.read_text(encoding='utf-8'))
        return {'dependency-sha256.tsv': MOUSE_ARCHIVE / 'validation/dependency-sha256.tsv',
                'genome-format-example.fa': Path(info['genome_fasta']),
                'rna.fa': MOUSE_ARCHIVE / 'resources/references/GRCm39_45S.fa'}
    return {}


def bundle(route_name, species):
    if route_name not in REFERENCE_KEYS or species not in ASSEMBLIES:
        raise ValueError('Select a supported analysis route and species')
    folder = 'RNA-level' if route_name == 'rna' else 'site-level'
    return ROOT / folder / 'references' / species / ASSEMBLIES[species] / 'rnacentral-27'


def catalogue_bundle(route_name, species):
    path = bundle(route_name, species)
    manifest_path = path / 'manifest.json'
    if not manifest_path.is_file():
        raise ValueError(f'{species}: reference bundle is unavailable')
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    if manifest.get('species') != species or manifest.get('assembly') != ASSEMBLIES[species]:
        raise ValueError(f'{species}: reference manifest does not match the selected assembly')
    expected = ('genome_fasta', 'annotation_tsv', 'annotation_bed', 'genome_index') if route_name == 'site' else ('genome_fasta', 'genome_index', 'rna_index')
    for key in expected:
        path_value = Path(manifest[key])
        if key.endswith('_index'):
            if not any(all(Path(f'{path_value}.{part}.{extension}').is_file() for part in ('1', '2', '3', '4', 'rev.1', 'rev.2')) for extension in ('bt2', 'bt2l')):
                raise ValueError(f'{species}: incomplete {key}')
        elif not path_value.is_file():
            raise ValueError(f'{species}: missing {key}')
    if route_name == 'rna' and not (path / 'rna.fa').is_file():
        raise ValueError(f'{species}: missing RNA FASTA')
    return manifest_path, manifest


def downloadable(route_name, species, filename):
    if default_source(route_name, species) == 'archive':
        allowed = archive_downloads(route_name, species)
        if filename not in allowed or not allowed[filename].is_file():
            raise FileNotFoundError(filename)
        return allowed[filename]
    path, manifest = catalogue_bundle(route_name, species)
    allowed = {'manifest.json': path}
    for key in REFERENCE_KEYS[route_name]:
        name = 'genome.fa' if key == 'genome_fasta' else 'rna.fa' if key == 'rna_fasta' else 'annotation.tsv'
        allowed[name] = Path(manifest['genome_fasta']) if key == 'genome_fasta' else path.parent / name
    if route_name == 'site':
        allowed['annotation.bed'] = Path(manifest['annotation_bed'])
    if filename not in allowed or not allowed[filename].is_file():
        raise FileNotFoundError(filename)
    return allowed[filename]


def validate_fasta(path, *, rna=False):
    opener = gzip.open if str(path).endswith('.gz') else open
    records, names, sequence = 0, set(), 0
    try:
        with opener(path, 'rt', encoding='ascii') as stream:
            for number, raw in enumerate(stream, 1):
                line = raw.strip()
                if line.startswith('>'):
                    name = line[1:].split()[0]
                    if not name or name in names or (rna and not re.fullmatch(r'[A-Za-z0-9_.-]+__[A-Za-z0-9_.-]+', name)):
                        raise ValueError(f'{path.name}:{number}: invalid or duplicate FASTA ID')
                    if records and not sequence:
                        raise ValueError(f'{path.name}:{number}: empty FASTA sequence')
                    names.add(name); records += 1; sequence = 0
                elif not records or not line or not re.fullmatch(r'[ACGTUNacgtun]+', line):
                    raise ValueError(f'{path.name}:{number}: invalid FASTA sequence')
                else:
                    sequence += len(line)
    except (OSError, UnicodeError, EOFError) as error:
        raise ValueError(f'{path.name}: cannot read FASTA: {error}') from error
    if not records or not sequence:
        raise ValueError(f'{path.name}: empty FASTA')
    return records


def validate_annotation(path):
    seen, rows = set(), 0
    try:
        with Path(path).open(encoding='utf-8', newline='') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            if tuple(reader.fieldnames or ()) != SITE_COLUMNS:
                raise ValueError('Annotation TSV columns must be: ' + ', '.join(SITE_COLUMNS))
            for number, row in enumerate(reader, 2):
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f'Annotation row {number}: expected exactly {len(SITE_COLUMNS)} tab-separated columns')
                try:
                    start, end = int(row['start']), int(row['end'])
                except (ValueError, TypeError) as error:
                    raise ValueError(f'Annotation row {number}: start and end must be integers') from error
                if start < 0 or end <= start or row['strand'] not in ('+', '-') or not row['chrom'] or not row['rna_id'] or not row['rna_type']:
                    raise ValueError(f'Annotation row {number}: invalid interval, strand or RNA identity')
                key = (row['chrom'], start, end, row['strand'], row['rna_id'])
                if key in seen:
                    raise ValueError(f'Annotation row {number}: duplicate RNA interval')
                seen.add(key); rows += 1
    except (OSError, UnicodeError) as error:
        raise ValueError(f'Cannot read annotation TSV: {error}') from error
    if not rows:
        raise ValueError('Annotation TSV contains no RNA intervals')
    return rows


def reference_keys(design):
    from .raw_references import is_direct, requirements
    if is_direct(design):
        return {r['role'] for r in requirements(design['pipeline_id'], design['species'], design['reference_input_schema'])}
    if design.get('pipeline_id') and source(design)=='custom':
        return {'reference_bundle'}
    return {'reference_' + key for key in REFERENCE_KEYS[route(design)]} if source(design) == 'custom' else set()


def validate_selection(design):
    chosen = source(design)
    example = design.get('sample_source')
    if example in ('GSE136967', 'mouse-archive'):
        required = ('site', 'human') if example == 'GSE136967' else ('rna', 'mouse')
        if chosen != 'archive' or (route(design), design.get('species')) != required:
            raise ValueError('Archive example must use its original route, species and reference')
    if chosen == 'archive':
        if example not in ('GSE136967', 'mouse-archive', None):
            raise ValueError('Unknown archive example')
        return
    if chosen not in ('catalog', 'custom'):
        raise ValueError('reference_source must be catalog or custom')
    if chosen == 'catalog':
        if design.get('species') not in ASSEMBLIES or design.get('reference') != 'rnacentral-27':
            raise ValueError('Select a listed species and the RNAcentral 27 reference')
        if default_source(route(design), design['species']) == 'archive':
            raise ValueError('This route and species use the archived reference profile')
        catalogue_bundle(route(design), design['species'])
    else:
        if design.get('species') == 'custom':
            species_name = design.get('species_name', '')
            if species_name not in (None, '') and (not isinstance(species_name, str) or not SPECIES_NAME.fullmatch(species_name)):
                raise ValueError('species_name must contain 2–80 letters, digits, spaces, _ or - and start with a letter')
        elif design.get('species') not in ASSEMBLIES:
            raise ValueError('species must be a listed species or custom for uploaded references')
        if not isinstance(design.get('assembly'), str) or not re.fullmatch(r'[A-Za-z0-9._-]{1,60}', design['assembly']):
            raise ValueError('assembly must contain 1–60 letters, digits, ., _ or -')
        if design.get('reference') != 'custom':
            raise ValueError('Uploaded references require reference=custom')


def reference_info(job_dir, design):
    """Return paths in the approved bundle or a job-local custom bundle."""
    mode = source(design)
    if mode == 'catalog':
        path, info = catalogue_bundle(route(design), design['species'])
        return {'manifest': path, 'assembly': info['assembly'],
                'genome_fasta': Path(info['genome_fasta']),
                'genome_index': Path(info['genome_index']),
                'annotation_tsv': Path(info['annotation_tsv']) if route(design) == 'site' else None,
                'annotation_bed': Path(info['annotation_bed']) if route(design) == 'site' else None,
                'rna_fasta': path.parent / 'rna.fa' if route(design) == 'rna' else None,
                'rna_index': Path(info['rna_index']) if route(design) == 'rna' else None}
    folder = Path(job_dir) / 'references'
    return {'manifest': folder / 'manifest.json', 'assembly': design['assembly'],
            'genome_fasta': folder / 'genome.fa', 'genome_index': folder / 'genome-index/genome',
            'annotation_tsv': folder / 'annotation.tsv' if route(design) == 'site' else None,
            'annotation_bed': folder / 'annotation.bed' if route(design) == 'site' else None,
            'rna_fasta': folder / 'rna.fa' if route(design) == 'rna' else None,
            'rna_index': folder / 'rna-index/rna' if route(design) == 'rna' else None}


def _copy_fasta(source_path, target):
    opener = gzip.open if str(source_path).endswith('.gz') else open
    target.parent.mkdir(parents=True, exist_ok=True)
    with opener(source_path, 'rb') as reader, target.open('wb') as writer:
        shutil.copyfileobj(reader, writer, 8 * 1024 * 1024)
    validate_fasta(target, rna=target.name == 'rna.fa')


def _genome_lengths(path):
    lengths = {}
    current = None
    with path.open(encoding='ascii') as handle:
        for line in handle:
            if line.startswith('>'):
                current = line[1:].split()[0]
                lengths[current] = 0
            else:
                lengths[current] += len(line.strip())
    return lengths


def prepare(job_dir, design, paths):
    """Validate custom files, build indexes, and make a site annotation BED10."""
    info = reference_info(job_dir, design)
    if source(design) == 'custom':
        folder = Path(job_dir) / 'references'
        folder.mkdir(exist_ok=True)
        _copy_fasta(paths['reference_genome_fasta'], info['genome_fasta'])
        if route(design) == 'rna':
            _copy_fasta(paths['reference_rna_fasta'], info['rna_fasta'])
        else:
            shutil.copyfile(paths['reference_annotation_tsv'], info['annotation_tsv'])
            validate_annotation(info['annotation_tsv'])
            target = info['annotation_bed']
            lengths = _genome_lengths(info['genome_fasta'])
            with info['annotation_tsv'].open(encoding='utf-8', newline='') as stream, target.open('w', encoding='utf-8') as output:
                for number, row in enumerate(csv.DictReader(stream, delimiter='\t'), 2):
                    chrom, start, end = row['chrom'], int(row['start']), int(row['end'])
                    if chrom not in lengths or not 0 <= start < end <= lengths[chrom]:
                        raise ValueError(f'Annotation row {number}: interval does not match the selected genome')
                    fields = [chrom, str(start), str(end), row['rna_id'], '0', row['strand'],
                              row['rna_type'], row['source'], row['source_id'], row['gene_id'] or '.']
                    output.write('\t'.join(fields) + '\n')
        for key, fasta in [('genome_index', info['genome_fasta']), ('rna_index', info['rna_fasta'])]:
            prefix = info.get(key)
            if prefix is None:
                continue
            prefix.parent.mkdir(parents=True, exist_ok=True)
            log_path = folder / (key + '.build.log')
            with log_path.open('w') as log:
                result = subprocess.run(['bowtie2-build', '--threads', '8', str(fasta), str(prefix)],
                                        stdout=log, stderr=subprocess.STDOUT, check=False)
            if result.returncode:
                lines = log_path.read_text(errors='replace').splitlines()
                detail = next((line.strip() for line in reversed(lines) if line.strip()), 'inspect the build log')
                raise RuntimeError(f'Bowtie2 {key} build failed: {detail}')
        payload = {'schema_version': 1, 'source': 'user_upload',
                   'species': (design.get('species_name') or 'Other') if design['species'] == 'custom' else design['species'],
                   'assembly': design['assembly'], 'route': route(design),
                   'genome_fasta': str(info['genome_fasta']), 'genome_index': str(info['genome_index']),
                   'input_sha256': {key: sha256(paths[key]) for key in sorted(reference_keys(design))}}
        if route(design) == 'rna':
            payload.update(rna_fasta=str(info['rna_fasta']), rna_index=str(info['rna_index']),
                           rna_fasta_sha256=sha256(info['rna_fasta']))
        else:
            payload.update(annotation_tsv=str(info['annotation_tsv']), annotation_source='user',
                           annotation_release='user-provided', annotation_bed=str(info['annotation_bed']),
                           annotation_sha256=sha256(info['annotation_tsv']),
                           annotation_bed_sha256=sha256(info['annotation_bed']))
    if source(design) == 'custom':
        info['manifest'].write_text(json.dumps(payload, indent=2) + '\n', encoding='utf-8')
    return info
