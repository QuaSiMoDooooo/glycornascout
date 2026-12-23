# Purpose: Distribute upstream database files and compile raw reference uploads offline
# Created: 2026-11-27
# Creator: Quasimodo
# Last modified: 2026-11-30
from __future__ import annotations

import copy
import fcntl
import hashlib
import json
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import zipfile

from .source_compiler.source_contract import (ROOT as COMPILER, SCHEMA, LABELS,
    groups, source_path, species_spec, specifications, config, PIDS, requirements,
    bind_uploaded_sources, input_groups, ORIGINAL_SCHEMA, MINIMAL_SCHEMA)
from .compact_references import encoded, sha


def enabled():
    release = COMPILER/'release.json'
    return release.is_file() and json.loads(release.read_text()).get('enabled') is True


DIRECT_SCHEMA = MINIMAL_SCHEMA


def is_direct(design):
    return (isinstance(design, dict) and design.get('reference_source') == 'custom'
            and design.get('reference_input_schema') in {ORIGINAL_SCHEMA, MINIMAL_SCHEMA})


def validate_direct_paths(design, paths):
    """Validate individual upstream roles without borrowing any prepared source."""
    rows = requirements(design['pipeline_id'], design['species'], design['reference_input_schema'])
    if design.get('assembly') != species_spec(design['species'])['assembly']:
        raise ValueError('Original database sources must match the selected species and assembly')
    expected = {r['role'] for r in rows}
    actual = {key for key in paths if key.startswith('source__')}
    if actual != expected:
        raise ValueError('Missing original files: '+', '.join(sorted(expected-actual))+
                         '; unexpected files: '+', '.join(sorted(actual-expected)))
    for row in rows:
        selection = paths[row['role']]
        values = selection if isinstance(selection, list) else [selection]
        if not values or (not row['multiple'] and len(values) != 1):
            raise ValueError(row['name']+': supply '+('all original response pages' if row['multiple'] else 'one original file'))
        for value in values:
            if not isinstance(value, (str, Path)) or not Path(value).is_file() or not Path(value).stat().st_size:
                raise ValueError('Missing or empty original source: '+row['name'])
    bind_uploaded_sources(design['pipeline_id'], design['species'], paths, design['reference_input_schema'])
    return {key: paths[key] for key in expected}


def source_seals(paths):
    return {key: [dict(path=str(Path(p).resolve()), sha256=sha(p)) for p in
                 (value if isinstance(value, list) else [value])]
            for key, value in paths.items() if key.startswith('source__')}


def reference_method(design):
    from .reference_contracts import PAPERLIKE_REVISION, PAPERLIKE_SCHEMA, reference_schema
    if design.get('pipeline_id') != 'cell21' or design.get('species') != 'human':
        return {}
    selected_schema = reference_schema(
        design.get('pipeline_id'), design.get('species'),
        design.get('reference_revision'), design.get('reference_schema'))
    if selected_schema == PAPERLIKE_SCHEMA:
        return dict(reference_revision=PAPERLIKE_REVISION, reference_schema=PAPERLIKE_SCHEMA)
    return {}


def normalize_direct(directory, design, paths, *, allow_network=True, method_cache_root=None):
    """Compile sealed originals into an internal immutable native source bundle."""
    sources = validate_direct_paths(design, paths)
    work = Path(directory)/'original-file-conversion'
    work.mkdir(parents=True, exist_ok=True)
    output, receipt = work/'native-reference.zip', work/'complete.json'
    with (work/'conversion.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        seals = source_seals(sources)
        expected_method = reference_method(design)
        if receipt.is_file():
            saved = json.loads(receipt.read_text())
            if (saved['sources'] != seals or sha(output) != saved['output_sha256']
                    or saved.get('input_schema', ORIGINAL_SCHEMA) != design['reference_input_schema']
                    or saved['manifest'].get('reference_revision') != expected_method.get('reference_revision')
                    or saved['manifest'].get('reference_schema') != expected_method.get('reference_schema')):
                raise ValueError('Original reference sources changed after compilation')
        else:
            manifest = dict(pipeline_id=design['pipeline_id'], species=design['species'],
                            assembly=design['assembly'], direct_sources=True,
                            source_schema=design['reference_input_schema'], files=[])
            manifest.update(expected_method)
            native, files = expand(
                manifest,
                sources,
                work/'compiled',
                allow_network=allow_network,
                method_cache_root=method_cache_root,
            )
            temporary = output.with_suffix('.part')
            with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_STORED, allowZip64=True) as archive:
                archive.writestr('web-reference.json', encoded(native))
                for row in native['files']:
                    archive.write(files[row['role']], native['reference_root']+'/'+row['path'])
            temporary.replace(output)
            receipt.write_bytes(encoded(dict(input_schema=design['reference_input_schema'], sources=seals,
                                            output_sha256=sha(output), manifest=native,
                                            reference_revision=native.get('reference_revision'),
                                            reference_schema=native.get('reference_schema'))))
    return dict({key: value for key, value in paths.items() if not key.startswith('source__')},
                reference_bundle=str(output))


def is_raw(manifest):
    return isinstance(manifest,dict) and manifest.get('contract_version') == 5 and manifest.get('input_schema') == SCHEMA


def source_roles(pid, species):
    return set(groups(pid,species)) | ({'adapter'} if pid == 'surface' else set())


def manifest_for(pid, species):
    spec = species_spec(species)
    files = [dict(role=role,path=role+'-'+species+'.zip',format='ZIP',required=True,
                  label=LABELS[role]) for role in groups(pid,species)]
    if pid == 'surface':
        files.append(dict(role='adapter',path='adapter.fa',format='FASTA',required=True,label='Adapter sequences'))
    return dict(contract_version=5,input_schema=SCHEMA,pipeline_id=pid,species=species,
                assembly=spec['assembly'],reference_root='reference',files=files)


def peek(path, design=None):
    try:
        with zipfile.ZipFile(path) as archive:
            if 'web-reference.json' in archive.namelist():
                if archive.getinfo('web-reference.json').file_size > 65536:
                    return False
                return is_raw(json.loads(archive.read('web-reference.json')))
            if design:
                m = manifest_for(design['pipeline_id'],design['species'])
                return {x.filename for x in archive.infolist() if not x.is_dir()} == {
                    m['reference_root']+'/'+x['path'] for x in m['files']}
            return infer_manifest({x.filename for x in archive.infolist() if not x.is_dir()}) is not None
    except (ValueError,KeyError,TypeError,OSError,zipfile.BadZipFile,StopIteration):
        pass
    return False


def infer_manifest(names):
    # Fixed filenames identify the selected source contract without a user-written manifest.
    matches = []
    for spec in config('species.json'):
        if not spec['core']:
            continue
        for pid in sorted(PIDS):
            m = manifest_for(pid,spec['species'])
            if names == {m['reference_root']+'/'+r['path'] for r in m['files']}:
                matches.append(m)
    if not matches:
        return None
    # Several workflows share the same raw inputs. The analysis selection binds the final workflow.
    return matches[0]


def _inspect(path, design=None):
    from .reference_uploads import safe_relative, MAX_ENTRIES, MAX_EXPANDED
    with zipfile.ZipFile(path) as archive:
        entries = archive.infolist()
        if len(entries) > MAX_ENTRIES or sum(r.file_size for r in entries) > MAX_EXPANDED:
            raise ValueError('Raw reference ZIP exceeds expanded size or entry limits')
        names = set()
        for entry in entries:
            name = str(safe_relative(entry.filename.rstrip('/')))
            mode = entry.external_attr >> 16
            if (name.casefold() in names or entry.flag_bits & 1 or
                    stat.S_IFMT(mode) not in (0,stat.S_IFDIR,stat.S_IFREG)):
                raise ValueError('Raw reference ZIP has duplicate or unsafe entries')
            names.add(name.casefold())
        has_manifest = 'web-reference.json' in archive.namelist()
        if has_manifest:
            if archive.getinfo('web-reference.json').file_size > 65536:
                raise ValueError('Raw reference manifest is too large')
            manifest = json.loads(archive.read('web-reference.json'))
        elif design:
            manifest = manifest_for(design['pipeline_id'],design['species'])
        else:
            manifest = infer_manifest({r.filename for r in entries if not r.is_dir()})
            if manifest is None:
                raise ValueError('Select the workflow and species for the raw reference files')
        if not is_raw(manifest):
            raise ValueError('Select a raw database reference archive')
        try:
            expected_manifest = manifest_for(manifest['pipeline_id'],manifest['species'])
        except (KeyError,StopIteration) as error:
            raise ValueError('Raw reference workflow or species is unsupported') from error
        if manifest['assembly'] != expected_manifest['assembly'] or (design and any(
                manifest.get(k) != design.get(k) for k in ('pipeline_id','species','assembly'))):
            raise ValueError('Raw reference workflow, species and assembly must match the analysis')
        prefix = str(safe_relative(manifest['reference_root']))
        rows = manifest.get('files')
        if not isinstance(rows,list) or len(rows) != len(expected_manifest['files']):
            raise ValueError('Raw reference requires all database source archives')
        roles, files = set(), {'web-reference.json'} if has_manifest else set()
        for row in rows:
            role = row['role']
            name = prefix+'/'+str(safe_relative(row['path']))
            if (role in roles or row.get('required') is not True or
                    row.get('format') != ('FASTA' if role == 'adapter' else 'ZIP') or
                    name.casefold() in {x.casefold() for x in files}):
                raise ValueError('Raw reference requires unique original source archives')
            roles.add(role); files.add(name)
        if roles != source_roles(manifest['pipeline_id'],manifest['species']):
            raise ValueError('Raw reference database sources differ from the selected workflow')
        if files != {r.filename for r in entries if not r.is_dir()}:
            raise ValueError('Raw reference ZIP must contain exactly its declared source archives')
        return manifest


def inspect(path, design=None):
    try:
        return _inspect(path,design)
    except (KeyError,TypeError,AttributeError,UnicodeError,zipfile.BadZipFile,StopIteration) as error:
        raise ValueError('Invalid original database source ZIP: '+str(error)) from error


def _group_sources(stage, pid, species, group, identifiers):
    """Read upstream originals for example distribution only; never used by upload compilation."""
    if group == 'rnacentral_metadata':
        root = stage/'data/sources/rpal/ebi-2026-11-07-v1'/species
        report = json.loads((root/'complete.json').read_text())
        return [(name,root/name,item['sha256']) for name,item in sorted(report['artifacts'].items())]
    result = []
    for identifier in identifiers:
        if identifier == 'dfam-human-consensus':
            path = stage/'data/sources'/source_path(identifier)
            policy = json.loads((COMPILER/'config/cell21-repeat-filter-policy.json').read_text())
            checksum = policy['source']['sha256']
        else:
            receipt = json.loads((stage/'result/source-receipts'/(identifier+'.json')).read_text())
            if receipt['spec'] != specifications()[identifier]:
                raise ValueError('Original database source specification changed: '+identifier)
            path, checksum = Path(receipt['path']),receipt['sha256']
        result.append((source_path(identifier),path,checksum))
    return result


def export(manifest, paths, cache, source_stage):
    """Expose original database packages, retaining native prepared references internally."""
    pid, species = manifest['pipeline_id'],manifest['species']
    public = manifest_for(pid,species)
    cache = Path(cache); cache.mkdir(parents=True,exist_ok=True)
    result = {}
    for group, identifiers in groups(pid,species).items():
        originals = _group_sources(Path(source_stage),pid,species,group,identifiers)
        signature = [(name,str(path),checksum,path.stat().st_size,path.stat().st_mtime_ns)
                     for name,path,checksum in originals]
        key = hashlib.sha256(encoded(signature)).hexdigest()
        destination = cache/(key+'.zip')
        receipt = cache/(key+'.json')
        with (cache/(key+'.lock')).open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if not destination.is_file() or not receipt.is_file():
                partial = destination.with_suffix('.part')
                with zipfile.ZipFile(partial,'w',compression=zipfile.ZIP_STORED,allowZip64=True) as archive:
                    for name,path,checksum in originals:
                        if sha(path) != checksum:
                            raise ValueError('Original database source changed: '+name)
                        archive.write(path,name)
                partial.replace(destination)
                receipt.write_bytes(encoded(dict(sha256=sha(destination),signature=signature)))
            checksum = json.loads(receipt.read_text())['sha256']
        result[group] = destination
        row = next(r for r in public['files'] if r['role'] == group)
        row['sha256'] = checksum
    if pid == 'surface':
        result['adapter'] = Path(paths['adapter'])
        next(r for r in public['files'] if r['role']=='adapter')['sha256'] = sha(result['adapter'])
    return public,result


def expand(manifest, paths, destination, *, allow_network=True, method_cache_root=None):
    """Invoke the fixed offline source compiler, with no prepared-source fallback."""
    expected = ({r['role'] for r in requirements(manifest['pipeline_id'],manifest['species'], manifest.get('source_schema', ORIGINAL_SCHEMA))}
                if manifest.get('direct_sources') else source_roles(manifest['pipeline_id'],manifest['species']))
    if set(paths) != expected:
        raise ValueError('Upload all required original database source files')
    destination = Path(destination); destination.mkdir(parents=True,exist_ok=True)
    request = destination/'request.json'
    output = destination/'compiled-paths.json'
    for row in manifest['files']:
        if not manifest.get('direct_sources') and row.get('sha256') and sha(paths[row['role']]) != row['sha256']:
            raise ValueError('Raw database source archive checksum mismatch: '+row['role'])
    request_payload = dict(
        manifest=manifest,
        paths={
            r: (
                [str(Path(x).resolve()) for x in p]
                if isinstance(p, list)
                else str(Path(p).resolve())
            )
            for r, p in paths.items()
        },
        work=str((destination/'build').resolve()),
        output=str(output.resolve()),
        allow_network=bool(allow_network),
    )
    if method_cache_root is not None:
        request_payload['method_cache_root'] = str(Path(method_cache_root).expanduser().resolve())
    request.write_bytes(encoded(request_payload))
    with (destination/'compile.log').open('w') as log:
        process = subprocess.run([sys.executable,str(COMPILER/'compile_sources.py'),str(request.resolve())],
                                 stdout=log,stderr=subprocess.STDOUT)
    if process.returncode:
        detail = (destination/'compile.log').read_text(errors='replace').splitlines()[-1:]
        raise ValueError('Original database source compilation failed: '+(' '.join(detail))+
                         '; inspect the task reference compilation log')
    files = {r:Path(p) for r,p in json.loads(output.read_text()).items()}
    from .reference_contracts import (PAPERLIKE_REVISION, PAPERLIKE_SCHEMA,
        optional_roles, reference_schema as normalize_reference_schema, required_roles)
    revision = {'spcgrna':'native-target-v2','tnorna':'native-target-v2','rpal':'source-supported-v2',
                'vegf':'native-curated-v2','ev':'source-sequences-v3'}.get(manifest['pipeline_id'])
    selected_schema = normalize_reference_schema(
        manifest['pipeline_id'], manifest['species'],
        manifest.get('reference_revision'), manifest.get('reference_schema'))
    if selected_schema == PAPERLIKE_SCHEMA:
        revision = PAPERLIKE_REVISION
    native = dict(contract_version=3,pipeline_id=manifest['pipeline_id'],species=manifest['species'],
                  assembly=manifest['assembly'],reference_snapshot='unified-2026-11-07-v1',reference_root='reference',files=[])
    if revision:
        native['reference_revision'] = revision
    if selected_schema:
        native['reference_schema'] = selected_schema
    required = required_roles(native['pipeline_id'],native['species'],native['reference_snapshot'],
                              revision, reference_schema=selected_schema)
    allowed = required | optional_roles(native['pipeline_id'],native['reference_snapshot'],
                                       revision, selected_schema)
    if not required <= set(files) <= allowed:
        raise ValueError('Raw database compiler did not generate the complete native workflow inputs')
    for role,path in files.items():
        fmt = ('FASTA' if role in {'genome','transcripts','mature','hairpin','adapter'} or role.endswith('_fasta')
               else 'GTF' if role in {'gtf','gene_annotation'} else 'BED' if role in {'features','annotation','compatible_annotation'}
               else 'CSV' if role=='transcript_family' else 'TSV')
        suffix = {'FASTA':'.fa','GTF':'.gtf','BED':'.bed','CSV':'.csv','TSV':'.tsv'}[fmt]
        native['files'].append(dict(role=role,path=role+suffix,format=fmt,required=True,sha256=sha(path)))
    return native,files


def normalize_archive(path, directory, design=None):
    if not peek(path,design):
        return str(path),None
    manifest = inspect(path,design)
    directory = Path(directory)
    work = directory/'raw-reference-conversion'; work.mkdir(exist_ok=True)
    receipt, output = work/'complete.json',work/'native-reference.zip'
    archive_sha = sha(path)
    with (work/'conversion.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if receipt.is_file():
            saved = json.loads(receipt.read_text())
            if saved['input_sha256'] != archive_sha or sha(output) != saved['output_sha256']:
                raise ValueError('Raw reference conversion differs from its saved upload')
            return str(output),saved
        with tempfile.TemporaryDirectory(dir=work) as folder:
            folder = Path(folder)
            with zipfile.ZipFile(path) as archive:
                archive.extractall(folder)
            paths = {r['role']:folder/manifest['reference_root']/r['path'] for r in manifest['files']}
            try:
                native, paths = expand(manifest,paths,folder/'compiled')
            finally:
                log = folder/'compiled/compile.log'
                if log.is_file():
                    import shutil
                    shutil.copyfile(log,work/'compile.log')
            with zipfile.ZipFile(output.with_suffix('.part'),'w',compression=zipfile.ZIP_STORED,allowZip64=True) as archive:
                archive.writestr('web-reference.json',encoded(native))
                for row in native['files']:
                    archive.write(paths[row['role']],native['reference_root']+'/'+row['path'])
            output.with_suffix('.part').replace(output)
        saved = dict(input_path=str(Path(path).resolve()),input_schema=SCHEMA,input_sha256=archive_sha,output_sha256=sha(output),manifest=native)
        receipt.write_bytes(encoded(saved))
        return str(output),saved


def defer_configuration(directory, design, paths):
    """Queue source compilation instead of holding the submission HTTP request open."""
    direct = is_direct(design)
    from . import source_zip
    zipped = source_zip.selected(design)
    if design.get('reference_source') != 'custom' or not (direct or zipped or peek(paths.get('reference_bundle',''),design)):
        return False
    from flask import current_app
    import yaml
    registry = current_app.config.get('UNIFIED_REGISTRY')
    if not registry:
        raise ValueError('Original database uploads require the unified workflow registry')
    if direct:
        validate_direct_paths(design, paths)
    elif zipped:
        source_zip.inspect(paths['reference_bundle'],design)
    else:
        inspect(paths['reference_bundle'],design)
    registry = Path(registry).resolve()
    pins = {str(registry/name):sha(registry/name) for name in ['registry.json','complete.json','launch.json']}
    configuration = dict(raw_reference_pending=True,design=design,
        files={r:([str(Path(x).resolve()) for x in path] if isinstance(path,list) else str(Path(path).resolve())) for r,path in paths.items()},
        reference_selection=dict(UNIFIED_REGISTRY=str(registry),
            UNIFIED_ROOT=str(current_app.config.get('UNIFIED_ROOT') or registry.parents[5])),
        reference_selection_pins=pins,
        original_source_seals=source_seals(paths) if direct else {})
    (Path(directory)/'config.yaml').write_text(yaml.safe_dump(configuration,sort_keys=False))
    return True


def finish_configuration(directory, configuration, expected_sha256=None):
    """Bind the same immutable workflow selection after offline source compilation."""
    from flask import Flask
    from .workflow import make_config
    for path,checksum in configuration['reference_selection_pins'].items():
        if sha(path) != checksum:
            raise ValueError('The submitted workflow selection changed before reference compilation')
    original = configuration['files'].get('reference_bundle')
    if configuration.get('original_source_seals') != (source_seals(configuration['files']) if is_direct(configuration['design']) else {}):
        raise ValueError('Original source file changed after submission')
    if original and expected_sha256 and sha(original) != expected_sha256:
        raise ValueError('Original database source ZIP changed after upload')
    app = Flask('offline-reference-configuration')
    app.config.update(configuration['reference_selection'])
    with app.app_context():
        pending = Path(directory)/'config.yaml'
        pending.rename(Path(directory)/'source-submission.yaml')
        try:
            return make_config(directory,configuration['design'],configuration['files'])
        except Exception:
            if not pending.exists():
                (Path(directory)/'source-submission.yaml').rename(pending)
            raise


def original_files(pid, species, native_paths):
    """Resolve existing upstream files for individual downloads without copying or archiving."""
    from .workflow import PIPELINE
    stage = PIPELINE/'test/multi-species-pipeline-unified-version/02-reference-rebuild/main/01-build-reference'
    result = []
    specs = specifications()
    descriptions = {r['source_id']: r for r in requirements(pid, species)}
    for group, identifiers in input_groups(pid,species).items():
        sources = _group_sources(stage,pid,species,group,identifiers)
        source_ids = {source_path(i):i for i in identifiers if i != 'rnacentral-metadata-pages'}
        for name,path,checksum in sources:
            identifier = source_ids.get(name)
            source = specs.get(identifier, {})
            result.append((dict(role=identifier or group,path=name,required=True,
                format=source.get('format') or ''.join(path.suffixes).lstrip('.') or 'file',
                label=LABELS[group],sha256=checksum,
                description=descriptions.get(identifier or 'rnacentral-metadata-pages', {}).get(
                    'description', LABELS[group]),
                source_url=descriptions.get(identifier or 'rnacentral-metadata-pages', {}).get(
                    'source_url', source.get('url', ''))),path))
    if pid == 'surface':
        path = Path(native_paths['adapter'])
        result.append((dict(role='adapter',path=path.name,required=True,format='FASTA',
                           label='Adapter sequences',description=descriptions['adapter']['description'],
                           source_url=''),path))
    return result


def original_download_rows(pid, species, files):
    from .literature_downloads import describe
    from . import rfam_sources, rnacentral_sources
    rows = []
    families = rfam_sources.family_sources(files)
    combined = False
    metadata = rnacentral_sources.metadata_sources(files)
    metadata_combined = False
    for index,(item,path) in enumerate(files):
        if (item,path) in families:
            if not combined:
                rows.append(dict(name=rfam_sources.NAME,path=rfam_sources.NAME,role='rfam-family-fastas',
                    required=True,format='FASTA.gz',category='Reference sequences',group='Rfam family sequences',
                    bytes=sum(p.stat().st_size for _,p in families),
                    description=rfam_sources.DESCRIPTION,source_url=rfam_sources.DIRECTORY_URL,
                    families=rfam_sources.family_details(pid,species),
                    url=f'/api/downloads/unified/{pid}/{species}/rfam.fa.gz'))
                combined = True
            continue
        if (item,path) in metadata:
            if not metadata_combined:
                rows.append(dict(name=rnacentral_sources.NAME,path=rnacentral_sources.NAME,
                    role='rnacentral-metadata-pages',required=True,format='JSON.gz',category='Annotations',
                    group='RNAcentral annotations',description=rnacentral_sources.DESCRIPTION,
                    bytes=rnacentral_sources.compressed_size(rnacentral_sources.signature(metadata)),
                    source_url=rnacentral_sources.source_url(species),
                    url=f'/api/downloads/unified/{pid}/{species}/rnacentral.json.gz'))
                metadata_combined = True
            continue
        value = describe(item['role'],path,
            f'/api/downloads/unified/{pid}/{species}/originals/{index}',group=item['label'],
            description=item.get('description'))
        # Keep upstream filenames and compression; dotted accessions are not file suffixes.
        value.update(item,name=path.name,path=path.name)
        if path.name.lower().endswith(('.fa','.fasta','.fna','.fa.gz','.fasta.gz','.fna.gz','.embl','.embl.gz','.gb','.gb.gz','.gbff','.gbff.gz')):
            value['category'] = 'Reference sequences'
        else:
            value['category'] = 'Annotations'
        rows.append(value)
    return rows
