# Purpose: Bind Quick demo reuse to exact completed unified runs and immutable native payloads
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""No current-cache selection, old-template fallback, or scientific re-execution."""
from __future__ import annotations

import csv
import errno
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import tempfile

_SPEC = importlib.util.spec_from_file_location('quick_saved_sources', Path(__file__).with_name('unified-job-sources.py'))
SOURCE = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(SOURCE)
FILENAME = 'example-result-binding.json'


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def reference_compatibility(config, executed, manifest, digest):
    pid, species = config['web_design']['pipeline_id'], config['web_design']['species']
    selected = Path(config['references'][species]).resolve()
    original = Path(executed['references'][species]).resolve()
    if selected == original:
        return dict(mode='exact_execution_reference', path=str(original))
    complete = read(selected/'complete.json')
    extension = complete.get('identity', {}).get('source_sequence_augmentation')
    original_manifest = original/'reference-sources.json'
    if (pid != 'ev' or not extension
            or extension.get('original_complete_sha256') != digest(original/'complete.json')
            or extension.get('original_sources_sha256') != digest(original_manifest)):
        raise ValueError('Quick demo sources do not match their executed reference')
    current = {row['role']:row['sha256'] for row in manifest['files']}
    for row in read(original_manifest)['files']:
        if current.get(row['role']) != row['sha256']:
            raise ValueError('Quick demo source extension changes an executed scientific source')
    return dict(mode='verified_complete_source_rna_extension', path=str(original),
                inputs={str(original/'complete.json'):digest(original/'complete.json'),
                        str(original_manifest):digest(original_manifest)})


def write_binding(directory, config, entry, run, manifest, *, digest=None):
    """Require the explicitly completed registry entry, then seal all reused bytes."""
    digest = digest or SOURCE.PREPARED.ArtifactHasher()
    directory, run = Path(directory).resolve(), Path(run).resolve()
    design, example = config['web_design'], entry['example']
    if (design.get('sample_source') != 'literature-validation' or design.get('example_mode') != 'quick-demo'
            or not example['native_complete'] or example['execution_status'] != 'native_execution_complete_pending_category_comparison'
            or design['pipeline_id'] != entry['pipeline_id'] or design['species'] != example['species']):
        raise ValueError('Quick demo requires its exact completed unified example')
    execution, original = read(run/'execution.json'), read(run/'execution-config.json')
    cohort, identity = read(run/'cohort/complete.json'), execution.get('identity',{})
    if (execution.get('status') != example['execution_status'] or execution.get('exit_code') != 0
            or original.get('study') != config['study'] or original.get('reference_snapshot') != config['reference_snapshot']
            or cohort.get('status') != 'completed' or cohort.get('study') != config['study']
            or identity.get('pipeline_id') != design['pipeline_id']
            or identity.get('config_sha256') != example['config_sha256']
            or identity.get('samples_sha256') != example['samples_sha256']
            or identity.get('samples') != example['samples']
            or set(identity.get('references',{})) != {design['species']}
            or identity.get('references',{}).get(design['species'],{}).get('path') != original['references'][design['species']]):
        raise ValueError('Quick demo completion does not match the selected workflow')
    with Path(original['samples']).open(newline='') as stream:
        rows = list(csv.DictReader(stream, delimiter=chr(9)))
    names = [row['sample'] for row in rows]
    if (len(names) != example['samples'] or len(set(names)) != len(names)
            or names != [s['sample_id'] for s in design['samples']]
            or {r['species'] for r in rows} != {design['species']}):
        raise ValueError('Quick demo must preserve all frozen samples in their native order')
    seals = {str(run/'execution.json'):example['execution_sha256'],
             str(run/'execution-config.json'):example['config_sha256'],
             str(run/'cohort/complete.json'):example['cohort_sha256'],
             str(Path(original['samples']).resolve()):example['samples_sha256']}
    if any(digest(path) != expected for path,expected in seals.items()):
        raise ValueError('Quick demo inputs changed from their registered completion')
    compatibility = reference_compatibility(config, original, manifest, digest)
    selected = []
    for row in rows:
        folder = run/'samples'/row['sample']
        required = [folder/name for name in ('preprocess.json','quantification.json','counts.tsv')]
        if any(not path.is_file() for path in required):
            raise ValueError('Quick demo lacks complete native quantification: '+row['sample'])
        quant, preprocessing = read(folder/'quantification.json'), read(folder/'preprocess.json')
        expected = [str(Path(p).resolve()) for key in ('fastq1','fastq2') for p in row[key].split(';') if p]
        if (quant.get('stage') != 'quantification_complete' or quant.get('species') != row['species']
                or Path(quant.get('reference','')).resolve() != Path(original['references'][row['species']]).resolve()
                or [str(Path(p).resolve()) for p in preprocessing.get('input_paths',[])] != expected):
            raise ValueError('Quick demo quantification differs from its frozen FASTQ/reference: '+row['sample'])
        selected.extend(folder.glob('*.json'))
        selected.append(folder/'counts.tsv')
        if (folder/'sequence-annotations.tsv').is_file():selected.append(folder/'sequence-annotations.tsv')
    for base in (run/'cohort', run/'config'):
        if not base.is_dir():raise ValueError('Quick demo lacks complete native cohort/config outputs')
        selected.extend(path for path in base.rglob('*') if path.is_file())
    files = {}
    for path in selected:
        relative = SOURCE.relative(str(path.relative_to(run)))
        stat = path.stat()
        files[relative] = dict(source=str(path.resolve()), bytes=stat.st_size, sha256=digest(path))
    if not files:
        raise ValueError('Quick demo contains no reusable native outputs')
    record = dict(schema_version=1, pipeline_id=design['pipeline_id'], species=design['species'],
        reference_snapshot=config['reference_snapshot'], source_binding=config['web_source_binding'],
        samples=names, design_sha256=SOURCE.canonical_sha(design), run=str(run), seals=seals,
        reference_compatibility=compatibility, files=files)
    payload = (json.dumps(record, indent=2)+chr(10)).encode()
    path = directory/FILENAME
    fd, temporary = tempfile.mkstemp(prefix='.example-binding-', dir=directory)
    try:
        with os.fdopen(fd,'wb') as stream:
            stream.write(payload); stream.flush(); os.fsync(stream.fileno())
        os.link(temporary,path)
    finally:
        Path(temporary).unlink(missing_ok=True)
    return dict(path=FILENAME,sha256=hashlib.sha256(payload).hexdigest())


def stage(directory, config, design, *, digest=None):
    """Reuse only the saved completion and payload set; preserve every source file."""
    digest = digest or SOURCE.PREPARED.ArtifactHasher()
    directory = Path(directory).resolve(); pointer = config.get('web_example_results',{})
    if pointer.get('path') != FILENAME or not SOURCE.valid_sha(pointer.get('sha256')):
        raise ValueError('Quick demo lacks its immutable completed-result binding')
    path = SOURCE.contained(directory,FILENAME)
    if digest(path) != pointer['sha256']:raise ValueError('Quick demo result binding checksum changed')
    record = read(path)
    saved = config['web_design']
    if (record.get('schema_version') != 1 or saved.get('example_mode') != 'quick-demo'
            or saved.get('sample_source') != 'literature-validation'
            or design != saved or record.get('design_sha256') != SOURCE.canonical_sha(saved)
            or record['source_binding'] != config['web_source_binding']
            or (record['pipeline_id'],record['species'],record['reference_snapshot']) !=
               (design['pipeline_id'],design['species'],config['reference_snapshot'])
            or record['samples'] != [row['sample_id'] for row in design['samples']]):
        raise ValueError('Quick demo binding differs from the saved task design/reference')
    for name,expected in {**record['seals'],**record['reference_compatibility'].get('inputs',{})}.items():
        if digest(name) != expected:raise ValueError('Saved Quick demo completion/source changed: '+name)
    native = SOURCE.contained(directory,'analysis/native')
    native.mkdir(parents=True,exist_ok=True)
    for name,item in record['files'].items():
        target = SOURCE.contained(native,name); source = Path(item['source'])
        if source.stat().st_size != item['bytes'] or digest(source) != item['sha256']:
            raise ValueError('Saved Quick demo payload changed: '+name)
        if target.exists() or target.is_symlink():
            if target.is_symlink() or not target.is_file() or digest(target) != item['sha256']:
                raise ValueError('Quick demo staging contains a different payload: '+name)
        else:
            target.parent.mkdir(parents=True,exist_ok=True)
            if name.endswith('.log'):
                shutil.copyfile(source,target)
            else:
                try:os.link(source,target)
                except OSError as error:
                    if error.errno != errno.EXDEV:raise
                    shutil.copyfile(source,target)
        if digest(target) != item['sha256']:raise ValueError('Quick demo staging bytes differ: '+name)
    provenance = dict(mode='quick-demo', native_source=record['run'],
        binding=pointer, samples=record['samples'], reused_files=len(record['files']),
        reference_compatibility=record['reference_compatibility'])
    (directory/'precomputed-inputs.json').write_text(json.dumps(provenance,indent=2)+chr(10))
    return provenance
