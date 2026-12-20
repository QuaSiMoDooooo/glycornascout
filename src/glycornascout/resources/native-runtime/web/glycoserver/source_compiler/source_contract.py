# Purpose: Declare upstream database inputs for unified reference compilation
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-12-13
from pathlib import Path
import hashlib
import json
from functools import lru_cache
from urllib.parse import urlencode

ROOT = Path(__file__).resolve().parent
RUNTIME_LOCK = ROOT.parents[2] / 'source-lock.json'
PACKAGE_LOCK = ROOT.parents[3] / 'source-lock.json'
LOCK = RUNTIME_LOCK if RUNTIME_LOCK.is_file() else PACKAGE_LOCK
SCHEMA = 'raw-database-reference-v1'
PIDS = {'cell21', 'cell24', 'surface', 'merr', 'amour', 'scoops',
        'spcgrna', 'tnorna', 'ont', 'rpal', 'vegf', 'ev'}
CONFIGURATION_FILES = {
    'sources.json',
    'rfam-sources.json',
    'ncbi-gene-sources.json',
    'cell24-precursor-sources.json',
    'species.json',
    'cell21-reference-policy.json',
    'cell21-human-reference-policy.json',
    'cell21-repeat-filter-policy.json',
    'method-reference-sources.json',
    'cell21-human-reference/annotation-admission.tsv',
    'cell21-human-reference/repeat-segments.tsv',
    'cell21-human-reference/trna-sequences.tsv',
    'cell21-human-reference/reference-policy.json',
    'cell21-human-reference/complete.json',
}
CELL21_HUMAN_METHOD_DIRECTORY = 'cell21-human-reference'
METHOD_RESOURCE_FILES = {
    'annotation-admission.tsv', 'reference-policy.json',
    'repeat-segments.tsv', 'trna-sequences.tsv', 'complete.json',
}
METHOD_SOURCE_IDS = {
    'cell21-human-filter-DV', 'cell21-human-filter-ZV',
    'cell21-human-filter-HCV_JFH1', 'dfam-human-consensus',
}


def _sha256_file(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _valid_checksum(value):
    return (isinstance(value, str) and len(value) == 64
            and all(character in '0123456789abcdef' for character in value))


def _safe_relative_path(value):
    return (isinstance(value, str) and '\\' not in value and not Path(value).is_absolute()
            and all(part not in {'', '.', '..'} for part in value.split('/')))


def _validate_method_resources(value):
    if not isinstance(value, dict) or set(value) != {'cell21-human-reference'}:
        raise ValueError('The packaged source lock has an incomplete method-resource contract')
    record = value['cell21-human-reference']
    if not isinstance(record, dict) or record.get('directory') != CELL21_HUMAN_METHOD_DIRECTORY:
        raise ValueError('The packaged human Cell21 method-resource directory differs')
    if record.get('receipt') != 'complete.json':
        raise ValueError('The packaged human Cell21 method-resource receipt differs')
    directory = ROOT/'config'/CELL21_HUMAN_METHOD_DIRECTORY
    receipt_path = directory/'complete.json'
    if not _valid_checksum(record.get('receipt_sha256')) or not receipt_path.is_file():
        raise ValueError('The packaged human Cell21 method-resource receipt is missing or invalid')
    if _sha256_file(receipt_path) != record['receipt_sha256']:
        raise ValueError('The packaged human Cell21 method-resource receipt differs')
    files = record.get('files')
    if not isinstance(files, dict) or set(files) != METHOD_RESOURCE_FILES:
        raise ValueError('The packaged human Cell21 method-resource inventory is incomplete')
    for name, item in files.items():
        if not isinstance(item, dict) or not _valid_checksum(item.get('sha256')):
            raise ValueError('The packaged human Cell21 method-resource checksum is invalid: '+name)
        path = directory/name
        if not path.is_file() or path.stat().st_size != item.get('bytes') or _sha256_file(path) != item['sha256']:
            raise ValueError('The packaged human Cell21 method resource differs: '+name)
    receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
    policy = json.loads((ROOT/'config/cell21-human-reference-policy.json').read_text(encoding='utf-8'))
    if not isinstance(receipt, dict) or receipt.get('status') != 'fixed_method_resources_verified':
        raise ValueError('The packaged human Cell21 method resources lack a verified receipt')
    revision = receipt.get('reference_revision')
    schema = receipt.get('reference_schema')
    accepted = receipt.get('accepted_reference_manifest_sha256')
    if (record.get('reference_revision') != revision or record.get('reference_schema') != schema
            or policy.get('revision') != revision or policy.get('schema') != schema
            or policy.get('method_directory') != 'config/'+CELL21_HUMAN_METHOD_DIRECTORY
            or policy.get('method_receipt') != 'complete.json'
            or policy.get('annotation_admission') != 'annotation-admission.tsv'
            or policy.get('repeat_segments') != 'repeat-segments.tsv'
            or policy.get('trna_sequences') != 'trna-sequences.tsv'
            or not _valid_checksum(accepted) or record.get('accepted_reference_manifest_sha256') != accepted):
        raise ValueError('The packaged human Cell21 method resources differ from their selected policy')
    receipt_files = receipt.get('files')
    if not isinstance(receipt_files, dict) or set(receipt_files) != METHOD_RESOURCE_FILES-{'complete.json'}:
        raise ValueError('The packaged human Cell21 method-resource receipt inventory differs')
    for name, item in receipt_files.items():
        if (not isinstance(item, dict) or item.get('bytes') != files[name]['bytes']
                or item.get('sha256') != files[name]['sha256']):
            raise ValueError('The packaged human Cell21 method-resource receipt differs: '+name)


def _validate_method_sources(value):
    if not isinstance(value, dict) or set(value) != METHOD_SOURCE_IDS:
        raise ValueError('The packaged source lock has an incomplete fixed method-source contract')
    for identifier, record in value.items():
        if (not isinstance(record, dict) or not _safe_relative_path(record.get('path'))
                or not _valid_checksum(record.get('sha256'))):
            raise ValueError('The packaged source lock has an invalid fixed method source: '+identifier)


@lru_cache(maxsize=16)
def config(name):
    return json.loads((ROOT/'config'/name).read_text())


def _validate_source_lock(value):
    if not isinstance(value, dict):
        raise ValueError('The packaged source lock must be a JSON object')
    if value.get('schema_version') != 2:
        raise ValueError('The packaged source lock has an unsupported schema')
    configuration = value.get('configuration')
    if not isinstance(configuration, dict) or not configuration:
        raise ValueError('The packaged source lock has no configuration identity')
    if set(configuration) != CONFIGURATION_FILES:
        raise ValueError('The packaged source lock does not cover the complete configuration')
    for name, checksum in configuration.items():
        if (
            not isinstance(name, str)
            or not isinstance(checksum, str)
            or len(checksum) != 64
            or any(character not in '0123456789abcdef' for character in checksum)
        ):
            raise ValueError('The packaged source lock has an invalid configuration checksum')
        path = ROOT / 'config' / name
        if not path.is_file() or _sha256_file(path) != checksum:
            raise ValueError(f'The packaged source lock configuration differs for {name}')
    _validate_method_resources(value.get('method_resources'))
    _validate_method_sources(value.get('method_sources'))
    sources = value.get('sources')
    if not isinstance(sources, dict) or not sources:
        raise ValueError('The packaged source lock has no static source records')
    for identifier, record in sources.items():
        if not isinstance(identifier, str) or not isinstance(record, dict):
            raise ValueError('The packaged source lock contains an invalid source record')
        checksum = str(record.get('sha256') or '').casefold()
        if len(checksum) != 64 or any(character not in '0123456789abcdef' for character in checksum):
            raise ValueError(f'The packaged source lock has no valid checksum for {identifier}')
    dynamic = value.get('dynamic_sources')
    if not isinstance(dynamic, dict):
        raise ValueError('The packaged source lock has no dynamic-source section')
    rpal = dynamic.get('rnacentral-metadata-pages')
    if not isinstance(rpal, dict) or not rpal:
        raise ValueError('The packaged source lock has no rPAL snapshot records')
    for species, snapshot in rpal.items():
        if not isinstance(species, str) or not isinstance(snapshot, dict):
            raise ValueError('The packaged rPAL snapshot has an invalid species record')
        pages = snapshot.get('pages')
        records = snapshot.get('records')
        if (
            not isinstance(pages, list)
            or len(pages) != snapshot.get('page_count')
            or type(records) is not int
            or records < 1
        ):
            raise ValueError(f'The packaged rPAL snapshot is incomplete for {species}')
        for page in pages:
            checksum = str(page.get('canonical_sha256') or '').casefold() if isinstance(page, dict) else ''
            if len(checksum) != 64 or any(character not in '0123456789abcdef' for character in checksum):
                raise ValueError(f'The packaged rPAL snapshot has an invalid page checksum for {species}')
        archive = snapshot.get('archive')
        if not isinstance(archive, dict):
            raise ValueError(f'The packaged rPAL snapshot has no archive for {species}')
        url = archive.get('url')
        archive_sha = str(archive.get('sha256') or '').casefold()
        archive_bytes = archive.get('bytes')
        if (
            archive.get('schema_version') != 1
            or not isinstance(url, str)
            or not url.startswith(('https://', 'http://'))
            or len(archive_sha) != 64
            or any(character not in '0123456789abcdef' for character in archive_sha)
            or type(archive_bytes) is not int
            or archive_bytes < 1
        ):
            raise ValueError(f'The packaged rPAL snapshot has an invalid archive for {species}')


@lru_cache(maxsize=1)
def source_lock():
    """Return the packaged source lock, if this runtime was installed as a wheel."""
    try:
        value = json.loads(LOCK.read_text(encoding='utf-8'))
    except FileNotFoundError:
        value = {}
    if value:
        _validate_source_lock(value)
    return value


def _locked_source(identifier):
    value = source_lock().get('sources', {})
    if not isinstance(value, dict):
        return {}
    record = value.get(identifier, {})
    return record if isinstance(record, dict) else {}


def _lock_fields(identifier, source):
    locked = _locked_source(identifier)
    result = dict(source)
    for field in ('database', 'release', 'assembly', 'accession', 'sha256'):
        value = locked.get(field) or source.get(field, '')
        if value:
            result[field] = value
    if locked:
        result['checksum_status'] = 'pinned'
    elif result.get('sha256'):
        result['checksum_status'] = 'pinned'
    else:
        result['checksum_status'] = 'unpinned'
    return result


def _dynamic_source(identifier, species):
    value = source_lock().get('dynamic_sources', {})
    if not isinstance(value, dict):
        return {}
    by_species = value.get(identifier, {})
    if not isinstance(by_species, dict):
        return {}
    record = by_species.get(species, {})
    return record if isinstance(record, dict) else {}


def species_spec(name):
    return next(row for row in config('species.json') if row['species'] == name and row['core'])


@lru_cache(maxsize=1)
def specifications():
    return {r['id']: r for name in ['sources.json', 'rfam-sources.json',
            'ncbi-gene-sources.json', 'cell24-precursor-sources.json']
            for r in config(name)['sources']}


COORDINATE_PROVIDERS = {
    'human': ('ensembl', 'ensembl_gencode'),
    'mouse': ('ensembl', 'ensembl_gencode'),
    'rat': ('ensembl',),
    'zebrafish': ('ensembl',),
    'fruit-fly': ('flybase',),
    'yeast': ('sgd',),
    'arabidopsis': ('ensembl_plants', 'tair'),
}


def groups(pid, species):
    """Each group contains untouched upstream files, never derived reference tables."""
    if pid not in PIDS:
        raise ValueError('Unknown workflow')
    spec = species_spec(species)
    result = {'ensembl': ['ensembl-'+species+'-'+r for r in
                         (['genome', 'gtf'] + (['gff3'] if species == 'fruit-fly' else []) if pid in {'surface', 'merr'}
                          else ['genome', 'gtf', 'gff3', 'cdna', 'ncrna'])]}
    if pid in {'surface', 'merr', 'amour', 'scoops', 'ont'}:
        return result
    result['rnacentral'] = ['rnacentral-'+species+'-'+r for r in ['sequences', 'bed', 'gff3']]
    result['rnacentral'] += ['ncbi-'+species+'-assembly-report']
    result['rnacentral'] += ['rnacentral-mapping-'+r for r in
        ('mirbase', 'gtrnadb', 'refseq', 'rfam', *COORDINATE_PROVIDERS[species])]
    result['mirbase'] = ['mirbase-mature-fa', 'mirbase-hairpin-fa']
    if spec.get('mirbase_prefix'):
        result['mirbase'].append('mirbase-'+species+'-gff')
    if pid == 'cell24':
        result['refseq'] = ['ncbi-cell24-precursor-records']
    if pid == 'cell21' and species == 'human':
        result['viral_filters'] = ['cell21-human-filter-'+r for r in ['DV', 'ZV', 'HCV_JFH1']]
        result['dfam'] = ['dfam-human-consensus']
    if pid == 'rpal':
        result['rnacentral_metadata'] = ['rnacentral-metadata-pages']
    if pid == 'vegf':
        result['ncbi_gene'] = ['ncbi-gene-rna-accessions', 'ncbi-gene-'+species+'-info']
        result['ncbi_gene'] += ['vegf-rnacentral-mapping-'+r for r in ['hgnc', 'snornadb', 'snodb', 'snopy']]
    if pid in {'spcgrna', 'tnorna'}:
        # Original family FASTA and original SQL/text dumps are parsed on the server.
        families = set(config('rfam-required-families.json')['families'][species])
        result['rfam'] = [r['id'] for r in config('rfam-sources.json')['sources']
                          if r['id'].startswith('rfam-database_files-') or
                          r['id'].removeprefix('rfam-') in families]
    return result



ORIGINAL_SCHEMA = 'original-files-v1'
MINIMAL_SCHEMA = 'original-files-v2'
TRANSCRIPT_WORKFLOWS = {'amour', 'scoops', 'ont'}
MIRBASE_WORKFLOWS = {'cell21', 'spcgrna', 'tnorna', 'rpal', 'vegf', 'ev'}
# Same-release GFF adds fruit-fly transcripts and explicit SGD source aliases;
# retain it only where the workflow consumes those records or identities.
GFF_WORKFLOWS = {
    'fruit-fly': PIDS-{'spcgrna','tnorna'},
    'yeast': {'cell21','cell24','rpal','vegf','ev'},
}
VEGF_PROVIDERS = {
    'human': ('hgnc', 'snodb', 'snopy'), 'mouse': ('snopy',),
    'rat': (), 'zebrafish': ('snopy',), 'fruit-fly': ('snopy',),
    'yeast': ('snopy',), 'arabidopsis': ('snopy',),
}


def input_groups(pid, species, schema=MINIMAL_SCHEMA):
    """Biological source requirements; legacy source contracts remain readable."""
    if schema == ORIGINAL_SCHEMA:
        return groups(pid, species)
    if schema != MINIMAL_SCHEMA:
        raise ValueError('Unsupported original-source input schema')
    result = {group: list(ids) for group, ids in groups(pid, species).items()}
    if pid not in {'surface', 'merr'}:
        if pid not in GFF_WORKFLOWS.get(species, set()):
            result['ensembl'].remove('ensembl-'+species+'-gff3')
        if pid not in TRANSCRIPT_WORKFLOWS:
            for role in ('cdna', 'ncrna'):
                result['ensembl'].remove('ensembl-'+species+'-'+role)
    if 'rnacentral' in result:
        if pid != 'vegf':
            result['rnacentral'].remove('rnacentral-'+species+'-gff3')
        if species in {'human', 'mouse'}:
            result['rnacentral'].remove('rnacentral-mapping-ensembl_gencode')
        if species == 'yeast':
            result['rnacentral'].remove('rnacentral-mapping-mirbase')
        if pid in {'spcgrna', 'tnorna'}:
            # Only mature/hairpin direct-coordinate supplementation consumes RNAcentral.
            keep = {'rnacentral-'+species+'-sequences', 'rnacentral-'+species+'-bed',
                    'ncbi-'+species+'-assembly-report', 'rnacentral-mapping-mirbase'}
            result['rnacentral'] = [i for i in result['rnacentral'] if i in keep]
            if not species_spec(species).get('mirbase_prefix'):
                result.pop('rnacentral')
    if pid not in MIRBASE_WORKFLOWS or not species_spec(species).get('mirbase_prefix'):
        result.pop('mirbase', None)
    elif pid == 'ev':
        result['mirbase'].remove('mirbase-hairpin-fa')
    if 'rfam' in result:
        # SQL defines the frozen file format; it carries no per-record biological data.
        result['rfam'] = [i for i in result['rfam'] if not i.endswith('-sql') and i != 'rfam-database_files-taxonomy-txt-gz']
    if pid=='cell21' and species=='human':
        result.pop('viral_filters')
        result.pop('dfam')
    if 'ncbi_gene' in result:
        keep = {'vegf-rnacentral-mapping-'+provider for provider in VEGF_PROVIDERS[species]}
        result['ncbi_gene'] = [i for i in result['ncbi_gene']
                              if not i.startswith('vegf-rnacentral-mapping-') or i in keep]
    return result

def source_path(identifier):
    if identifier == 'dfam-human-consensus':
        return config('cell21-repeat-filter-policy.json')['source']['path']
    return specifications()[identifier]['path']


LABELS = dict(ensembl='Ensembl sequence and gene annotation',
              rnacentral='RNAcentral sequences and source annotations',
              mirbase='miRBase mature and precursor sequences and annotations',
              refseq='RefSeq precursor RNA records',
              viral_filters='Viral filter sequences', dfam='Dfam family consensus records',
              rnacentral_metadata='RNAcentral original metadata responses',
              ncbi_gene='NCBI Gene and source identity records',
              rfam='Rfam family sequences and original database records')


def description(identifier, source, species, pid=None):
    """Explain the scientific use and acquisition of an untouched original."""
    role = source.get('role', '')
    if identifier == 'rnacentral-metadata-pages':
        taxid = species_spec(species)['taxid']
        query = ('TAXONOMY:'+str(taxid)+
                 ' AND NOT rna_type:(circRNA OR lncRNA OR Gene OR "antisense RNA" OR piRNA)')
        return ('RNAcentral records used to assign native rPAL families. Download JSON pages with '
                'the same query shown by Official source, size=1000 and start=0, 1000, 2000, etc. '
                'until all hitCount records are covered; upload every page together.')
    if identifier == 'adapter':
        return 'Adapter sequences used to trim reads. Supply the adapter FASTA for your library protocol.'
    if identifier.startswith('rnacentral-mapping-') or identifier.startswith('vegf-rnacentral-mapping-'):
        provider = identifier.split('mapping-', 1)[1]
        use = (('explicit GtRNAdb membership for the RT-stop mapping tRNA branch' if pid=='cell21' else
                'tRNA source classification and canonical identity') if provider == 'gtrnadb' else
               'direct source-to-genome coordinate joins' if provider in COORDINATE_PROVIDERS[species] else
               'RNA identity, classification and native aggregation')
        return (f'RNAcentral {provider} identity mapping for {use}. This official all-species file '
                'is read only for the selected taxonomy ID and its documented aliases.')
    uses = {
        'genome': ('Complete genome sequence for native genome alignment and direct exon-coordinate validation'
                   if pid in {'cell21','cell24','surface','merr','ont','ev'} else
                   'Complete genome sequence for direct exon extraction and transcript-coordinate validation'),
        'cdna': 'Transcript sequences for the native transcript reference and RNA identity joins',
        'ncrna': 'Noncoding RNA sequences for native reference construction',
        'gtf': 'Gene, transcript and exon annotation for RNA classification, coordinate projection and aggregation',
        'gff3': 'Official RNA features and source identities for direct annotation joins',
        'bed': 'RNAcentral exon blocks and strand for direct genomic coordinates',
        'sequences': 'Complete species RNA sequences for classification, exact-sequence deduplication and reference construction',
        'assembly_report': 'Assembly sequence aliases used to join official coordinates to the selected genome',
    }
    if identifier.startswith('rfam-RF'):
        use = 'Rfam family FASTA used in the complete species snoRNA/tRNA source library and native sequence deduplication'
    elif identifier.startswith('rfam-database_files-'):
        table = identifier.removeprefix('rfam-database_files-').split('-',1)[0]
        purposes = dict(family='family ontology and RNA class', rfamseq='source accession, taxonomy and molecule identity',
                        taxonomy='species and strain taxonomy', genome='genome assembly identities',
                        genseq='source-accession to genome-assembly relationships')
        use = ('Official Rfam table format' if identifier.endswith('-sql') else 'Official Rfam data dump') + ' for ' + purposes[table]
    elif identifier.startswith('cell21-human-filter-'):
        use = 'Human viral read-filter reference for RT-stop mapping'
    elif identifier == 'dfam-human-consensus':
        use = 'Dfam family consensus sequences for human retroviral read filtering in RT-stop mapping'
    elif identifier.startswith('mirbase-'):
        use = (('miRBase mature miRNA sequences for the native miRNA quantification branch' if pid in {'spcgrna','tnorna'} else
                'miRBase mature miRNA sequences for exact source identity, RNA classification and direct coordinates') if 'mature' in identifier else
               ('miRBase precursor hairpin sequences for the native miRNA processing branch' if pid in {'spcgrna','tnorna'} else
                'miRBase precursor RNA sequences for complete pre-miRNA identities and direct coordinates') if 'hairpin' in identifier else
               'miRBase genomic miRNA features for direct coordinates and mature/precursor identities')
    elif identifier == 'ncbi-cell24-precursor-records':
        use = 'RefSeq precursor rRNA records used to construct complete precursor RNA mapping targets'
    elif identifier.startswith('ncbi-gene-'):
        use = 'NCBI Gene RNA accession and gene identity records for native VEGF gene-level aggregation'
    else:
        use = uses.get(role, 'Official source records used for native RNA annotation and reference construction')
    scope = ('Official all-species source; the server extracts the selected taxonomy.'
             if source.get('species') in {'shared', 'all'} else f'Selected species: {species}.')
    details = '; '.join(str(source[k]) for k in ('database', 'release', 'assembly') if source.get(k) and not str(source[k]).startswith('snapshot-'))
    return f'{use}. {scope} {details}.'


def requirements(pid, species, schema=MINIMAL_SCHEMA):
    """The single public contract shared by Analyze, Results and downloads."""
    specs = specifications()
    rows = []
    for group, identifiers in input_groups(pid, species, schema).items():
        family_ids = ([identifier for identifier in identifiers if identifier.startswith('rfam-RF')]
                      if group == 'rfam' else [])
        if family_ids:
            filenames = [Path(specs[identifier]['path']).name for identifier in family_ids]
            family_hashes = {
                Path(_locked_source(identifier).get('path') or specs[identifier]['path']).name:
                _locked_source(identifier).get('sha256', '')
                for identifier in family_ids
            }
            lock = source_lock()
            rfam_lock = lock.get('rfam', {}) if isinstance(lock.get('rfam'), dict) else {}
            rows.append(dict(source_id='rfam-family-fastas', role='source__rfam-family-fastas',
                name=f'Rfam family FASTA files ({len(family_ids)} files)', format='FASTA.GZ',
                description=('Upload the complete required set of official Rfam family FASTA files: '+
                    ', '.join(filenames)+'. Download each file from the official Rfam 15.1 family FASTA directory; '
                    'the required family set is specific to this workflow and species.'),
                source_url='https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/fasta_files/',
                category='Reference sequences', required=True, multiple=True, accept='.fa.gz',
                database='Rfam', release=rfam_lock.get('release', '15.1'),
                snapshot='rfam-15.1',
                sha256_by_filename={name: value for name, value in family_hashes.items() if value},
                checksum_status='pinned' if len(family_hashes) == len(family_ids) and all(family_hashes.values())
                else 'unpinned'))
        identifiers = [identifier for identifier in identifiers if identifier not in family_ids]
        for identifier in identifiers:
            if identifier == 'rnacentral-metadata-pages':
                taxid = species_spec(species)['taxid']
                query = ('TAXONOMY:'+str(taxid)+
                         ' AND NOT rna_type:(circRNA OR lncRNA OR Gene OR "antisense RNA" OR piRNA)')
                source = dict(path='RNAcentral-response-pages.json', format='json',
                              url='https://www.ebi.ac.uk/ebisearch/ws/rest/rnacentral?'+urlencode(
                                  dict(query=query,format='json',size=1000,start=0)))
            elif identifier == 'dfam-human-consensus':
                source = config('cell21-repeat-filter-policy.json')['source']
            else:
                source = specs[identifier]
            source = _lock_fields(identifier, source)
            dynamic = _dynamic_source(identifier, species)
            if dynamic:
                source.update({
                    'database': 'RNAcentral EBI Search',
                    'release': dynamic.get('revision', ''),
                    'snapshot': dynamic.get('snapshot', ''),
                    'url': next(
                        (
                            str(page.get('url'))
                            for page in dynamic.get('pages', [])
                            if isinstance(page, dict) and page.get('url')
                        ),
                        source.get('url', ''),
                    ),
                    'expected_records': dynamic.get('records'),
                    'sha256_by_index': [
                        page.get('canonical_sha256', '')
                        for page in dynamic.get('pages', [])
                        if isinstance(page, dict)
                    ],
                    'checksum_status': 'snapshot',
                })
                archive = dynamic.get('archive')
                if isinstance(archive, dict):
                    source.update({
                        'archive_schema_version': archive.get('schema_version'),
                        'archive_url': archive.get('url'),
                        'archive_sha256': archive.get('sha256'),
                        'archive_bytes': archive.get('bytes'),
                    })
            path = source['path']
            category = ('Reference sequences' if any(path.lower().endswith(x) for x in
                ('.fa', '.fa.gz', '.fasta', '.fasta.gz', '.fna', '.fna.gz', '.embl', '.embl.gz', '.gb', '.gb.gz', '.gbff', '.gbff.gz'))
                else 'Annotations')
            row = dict(source_id=identifier, role='source__'+identifier,
                name=Path(path).name, format=source.get('format') or ''.join(Path(path).suffixes).lstrip('.'),
                description=description(identifier, source, species, pid), source_url=source.get('url', ''),
                category=category, required=True, multiple=identifier=='rnacentral-metadata-pages',
                accept=','.join(upload_suffixes('source__'+identifier)))
            for field in (
                'database', 'release', 'assembly', 'accession', 'snapshot',
                'sha256', 'sha256_by_filename', 'sha256_by_index',
                'expected_records', 'checksum_status', 'archive_schema_version',
                'archive_url', 'archive_sha256', 'archive_bytes',
            ):
                if field in source and source[field] not in ('', None, {}, []):
                    row[field] = source[field]
            rows.append(row)
    if pid == 'surface':
        rows.append(dict(source_id='adapter',role='source__adapter',name='adapter.fa',format='FASTA',
            description=description('adapter',{},species,pid),source_url='',category='Reference sequences',
            required=True,multiple=False,accept='.fa,.fasta'))
    return rows


def upload_suffixes(role):
    if not role.startswith('source__'):
        return ()
    identifier = role.removeprefix('source__')
    if identifier == 'adapter':
        return ('.fasta', '.fa')
    if identifier == 'rfam-family-fastas':
        return ('.fa.gz',)
    if identifier == 'rnacentral-metadata-pages':
        return ('.json',)
    if identifier == 'dfam-human-consensus':
        path = source_path(identifier)
    else:
        source = specifications().get(identifier)
        if source is None:
            return ()
        path = source['path']
    # Preserve native compression; the compiler parses the corresponding official format.
    name = Path(path).name
    suffixes = ('.fasta.gz','.fa.gz','.fna.gz','.gtf.gz','.gff3.gz','.gff.gz','.bed.gz',
                '.tsv.gz','.txt.gz','.embl.gz','.gbff.gz','.fasta','.fa','.fna','.gff3',
                '.gff','.gtf','.bed','.tsv','.txt','.sql','.json','.embl','.gbff','.gb','.gz')
    return next(((s,) for s in suffixes if name.endswith(s)), ('.txt',))


def bind_uploaded_sources(pid, species, paths, schema=MINIMAL_SCHEMA):
    """Expand the single Rfam upload slot into its exact official family files."""
    result = dict(paths)
    role = 'source__rfam-family-fastas'
    if role not in result:
        return result
    family_ids = [identifier for identifier in input_groups(pid, species, schema).get('rfam', [])
                  if identifier.startswith('rfam-RF')]
    expected = {Path(source_path(identifier)).name.casefold(): identifier for identifier in family_ids}
    values = result.pop(role)
    values = values if isinstance(values, list) else [values]
    actual = {}
    for value in values:
        name = Path(value).name.casefold()
        if name not in expected:
            raise ValueError('Unexpected Rfam family FASTA filename: '+Path(value).name)
        if name in actual:
            raise ValueError('Duplicate Rfam family FASTA filename: '+Path(value).name)
        actual[name] = value
    missing = sorted(set(expected)-set(actual))
    if missing:
        raise ValueError('Missing required Rfam family FASTA files: '+', '.join(missing))
    for name, identifier in expected.items():
        result['source__'+identifier] = actual[name]
    return result
