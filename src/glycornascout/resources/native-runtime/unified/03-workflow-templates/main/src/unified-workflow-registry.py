# Purpose: Bind unified Web templates, all source profiles and exact native examples without historical fallback
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Staged binding registry; complete scientific acceptance remains a separate gate."""
from __future__ import annotations

import copy
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil

SNAPSHOT = 'unified-2026-11-07-v1'
WORKFLOWS = frozenset({'cell21', 'cell24', 'surface', 'merr', 'ont', 'amour',
                       'scoops', 'rpal', 'ev', 'vegf', 'spcgrna', 'tnorna'})
SPECIES = frozenset({'human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis'})
CATALOGUE_STATUS = 'all_84_prepared_upload_source_contracts_verified_not_production_cutover'
COMPLETE_EXECUTION = 'native_execution_complete_pending_category_comparison'


def sha(path):
    path = Path(path)
    before = path.stat()
    with path.open('rb') as stream:
        value = hashlib.file_digest(stream, 'sha256').hexdigest()
    after = path.stat()
    if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns, before.st_ctime_ns) != (
            after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
        raise ValueError('Registry input changed during hashing: '+str(path))
    return value


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def local(root, name, *, file=True):
    if (not isinstance(name, str) or not name or '\\' in name or Path(name).is_absolute()
            or any(part in {'', '.', '..'} for part in name.split('/'))):
        raise ValueError('Registry paths must be explicit safe relative paths')
    root = Path(root).resolve()
    path = root/name
    if not path.resolve().is_relative_to(root) or not (path.is_file() if file else path.is_dir()):
        raise ValueError('Registry input is missing or leaves the unified project: '+name)
    return path


def relative(root, value):
    path = Path(value)
    if not path.is_absolute() or not path.resolve().is_relative_to(Path(root).resolve()):
        raise ValueError('Template reference leaves the unified project: '+str(value))
    return str(path.relative_to(Path(root).resolve()))


def scope(selection, inventory, reference_selection, species_rows):
    rows = selection.get('workflows', [])
    ids = [row['pipeline_id'] for row in rows]
    originals = [row['pipeline_id'] for row in inventory.get('workflows', [])]
    selected = reference_selection.get('workflows', [])
    species = [row['species'] for row in species_rows if row.get('core') is True]
    if (selection.get('schema_version') != 1
            or selection.get('reference_snapshot') != SNAPSHOT
            or reference_selection.get('reference_snapshot') != SNAPSHOT
            or len(ids) != 12 or set(ids) != WORKFLOWS
            or len(originals) != 12 or set(originals) != WORKFLOWS
            or len(selected) != 12 or set(selected) != WORKFLOWS
            or len(species) != 7 or set(species) != SPECIES
            or ids[0] != 'cell21'):
        raise ValueError('Web registry requires the exact 12 workflows by 7 core species, site-level first')
    names = [row['workflow_name'] for row in inventory['workflows']]
    if len(set(names)) != 12 or any(not re.fullmatch('[A-Za-z0-9]+(?:-[A-Za-z0-9]+)*', n) for n in names):
        raise ValueError('Public workflow names must be unique canonical hyphenated identifiers')
    return rows, species


def verify_template(root, pipeline_id, revision, *, digest=sha, expected_sha256=None,
                    frozen_samples_sha256=None):
    root = Path(root)
    provenance_path = local(root, 'snapshot-provenance.json')
    checksum = digest(provenance_path)
    if expected_sha256 is not None and checksum != expected_sha256:
        raise ValueError('Template provenance differs from its explicit registry binding')
    provenance = read(provenance_path)
    version = provenance.get('schema_version', 1)
    early_unified = (version == 1 and revision == 'deterministic-v2'
                     and pipeline_id in {'merr', 'ont', 'amour', 'scoops'})
    if ((version != 2 and not early_unified) or provenance.get('pipeline_id') != pipeline_id
            or provenance.get('reference_snapshot') != SNAPSHOT
            or provenance.get('template_revision') != revision
            or provenance.get('status') != 'source_snapshot_created_not_execution_accepted'
            or provenance.get('reference_combinations') != 7):
        raise ValueError('Template provenance does not identify the selected unified workflow/revision')
    payload = provenance.get('payload', [])
    if early_unified:
        # These executed unified snapshots predate schema 2. Every source was
        # SHA-sealed; the sample table is independently sealed by the inventory.
        if not frozen_samples_sha256:
            raise ValueError('Early unified templates require a separately frozen sample table')
        payload = []
        for row in provenance['files']:
            path = local(root, row['snapshot'])
            payload.append(dict(path=row['snapshot'], bytes=path.stat().st_size,
                executable=bool(path.stat().st_mode & 0o111), sha256=row['snapshot_sha256']))
        if not any(row['path'] == 'main/config/samples.tsv' for row in payload):
            path = local(root, 'main/config/samples.tsv')
            payload.append(dict(path='main/config/samples.tsv', bytes=path.stat().st_size,
                executable=bool(path.stat().st_mode & 0o111), sha256=frozen_samples_sha256))
    if frozen_samples_sha256 and digest(local(root, 'main/config/samples.tsv')) != frozen_samples_sha256:
        raise ValueError('Template sample table differs from the frozen example selection')
    names = [row['path'] for row in payload]
    if (len(names) != len(set(n.casefold() for n in names))
            or not {'main/Snakefile', 'main/config/config.json', 'main/config/samples.tsv'} <= set(names)
            or not any(n.startswith('source/') for n in names)):
        raise ValueError('Template payload contains duplicated paths or lacks native entry points')
    inputs = {str(provenance_path): checksum}
    for row in payload:
        path = local(root, row['path'])
        if (type(row.get('bytes')) is not int or row['bytes'] < 0
                or type(row.get('executable')) is not bool
                or path.stat().st_size != row['bytes']
                or bool(path.stat().st_mode & 0o111) != row['executable']
                or digest(path) != row['sha256']):
            raise ValueError('Sealed template payload changed: '+row['path'])
        inputs[str(path)] = row['sha256']
    actual = {str(p.relative_to(root)) for p in root.rglob('*') if p.is_file()}
    # Native executions can create bytecode caches. Never stage or execute those caches.
    caches = {n for n in actual if '__pycache__' in Path(n).parts and n.endswith('.pyc')}
    if actual-caches != set(names) | {'snapshot-provenance.json'}:
        raise ValueError('Template contains an undeclared source or missing sealed member')
    return dict(provenance, payload=payload), inputs


def bind_profiles(root, catalogue, pipeline_id, revision, species, *, digest=sha):
    profiles, inputs = {}, {}
    for sp in species:
        row = next(r for r in catalogue['profiles'] if (r['pipeline_id'], r['species']) == (pipeline_id, sp))
        if row.get('reference_snapshot') != SNAPSHOT or row.get('reference_revision') != revision:
            raise ValueError('Prepared profile revision differs from explicit unified selection')
        bound = copy.deepcopy(row)
        for field, filename, checksum in [
                ('native_reference', 'complete.json', row['native_manifest_sha256']),
                ('source_bundle', 'complete.json', row['bundle_complete_sha256']),
                ('source_bundle', 'web-reference.json', row['source_manifest_sha256'])]:
            relative_path = relative(root, row[field])
            base = local(root, relative_path, file=False)
            path = local(base, filename)
            if digest(path) != checksum:
                raise ValueError('Reference binding differs from the completed source catalogue: '+pipeline_id+'/'+sp)
            inputs[str(path)] = checksum
            bound[field] = relative_path
        manifest = read(local(root, bound['source_bundle'], file=False)/'web-reference.json')
        native = read(local(root, bound['native_reference'], file=False)/'complete.json')
        expected = dict(pipeline_id=pipeline_id, species=sp, reference_snapshot=SNAPSHOT)
        if (any(native.get('identity', {}).get(k) != v for k, v in expected.items())
                or any(manifest.get(k) != v for k, v in expected.items())
                or manifest.get('reference_revision') != revision or manifest.get('files') != row['files']
                or manifest.get('assembly') != row['assembly']):
            raise ValueError('Selected native and downloadable source identities disagree')
        profiles[sp] = bound
    return profiles, inputs


def bind_example(root, row, original, executed, *, digest=sha):
    pid = row['pipeline_id']
    run = local(root, row['example_run'], file=False)
    if run.name != pid:
        raise ValueError('Example directory must identify its exact workflow')
    receipt_path, config_path = run/'execution.json', run/'execution-config.json'
    receipt, config = read(receipt_path), read(config_path)
    identity = receipt['identity']
    samples = local(root, original['selected_samples'])
    expected = dict(pipeline_id=pid, template_revision=row['execution_template_revision'],
                    template_sha256=executed['provenance_sha256'], config_sha256=digest(config_path),
                    samples_sha256=digest(samples), samples=original['samples'])
    if (any(identity.get(k) != v for k, v in expected.items())
            or digest(samples) != original['selected_samples_sha256']
            or Path(config.get('samples', '')).resolve() != samples.resolve()
            or Path(config.get('output', '')).resolve() != run.resolve()
            or Path(config.get('source_workflow', '')).resolve() != (local(root, executed['path'], file=False)/'source').resolve()
            or config.get('reference_snapshot') != SNAPSHOT or config.get('study') != original['source_name']):
        raise ValueError('Native example differs from its executed template or frozen sample scope')
    with samples.open(encoding='utf-8', newline='') as stream:
        sample_rows = list(csv.DictReader(stream, delimiter='\t'))
    sample_ids = [r['sample'] for r in sample_rows]
    fastqs = {name for r in sample_rows for field in ('fastq1', 'fastq2')
              for name in filter(None, r.get(field, '').split(';'))}
    reference = identity.get('references', {})
    sp = original['test_species']
    if (len(sample_rows) != identity['samples'] or {r['species'] for r in sample_rows} != {sp}
            or len(sample_ids) != len(set(sample_ids))
            or any(not re.fullmatch('[A-Za-z0-9._-]+', name) or name in {'.', '..'} for name in sample_ids)
            or not fastqs or fastqs != set(identity.get('inputs', {}))
            or set(reference) != {sp}
            or config.get('references', {}).get(sp) != reference[sp].get('path')):
        raise ValueError('Example sample count/species differs from the frozen inventory')
    status = receipt.get('status')
    if status not in {'execution_started', COMPLETE_EXECUTION} or (
            status == COMPLETE_EXECUTION and receipt.get('exit_code') != 0):
        raise ValueError('Native example is failed or has an unsupported execution state')
    inputs = {str(receipt_path): digest(receipt_path), str(config_path): expected['config_sha256'],
              str(samples): expected['samples_sha256']}
    if status == COMPLETE_EXECUTION:
        complete_path = run/'cohort/complete.json'
        complete = read(complete_path)
        if complete.get('status') != 'completed' or complete.get('study') != original['source_name']:
            raise ValueError('Completed example lacks its matching native cohort completion')
        inputs[str(complete_path)] = digest(complete_path)
    return dict(path=row['example_run'], species=original['test_species'], samples=identity['samples'],
                samples_path=original['selected_samples'], execution_sha256=inputs[str(receipt_path)],
                config_sha256=expected['config_sha256'], samples_sha256=expected['samples_sha256'],
                execution_status=status, native_complete=status == COMPLETE_EXECUTION,
                cohort_sha256=inputs.get(str(run/'cohort/complete.json')),
                scientific_acceptance='separate category, upload, sequence, structure and result publication gates'), inputs


def build(root, selection_path, inventory_path, reference_selection_path, species_path, catalogue_path, *, digest=sha):
    root = Path(root).resolve()
    paths = [selection_path, inventory_path, reference_selection_path, species_path, catalogue_path]
    inputs = {str(Path(p)): digest(p) for p in paths}
    selection, inventory, reference_selection, species_rows, catalogue = map(read, paths)
    for key, path in [('inventory_sha256', inventory_path), ('reference_selection_sha256', reference_selection_path),
                      ('species_sha256', species_path), ('prepared_catalogue_sha256', catalogue_path)]:
        if selection.get(key) != inputs[str(Path(path))]:
            raise ValueError('Explicit Web selection changed its pinned input: '+key)
    rows, species = scope(selection, inventory, reference_selection, species_rows)
    pairs = [(r['pipeline_id'], r['species']) for r in catalogue.get('profiles', [])]
    if (catalogue.get('status') != CATALOGUE_STATUS or catalogue.get('reference_snapshot') != SNAPSHOT
            or len(pairs) != 84 or set(pairs) != {(pid, sp) for pid in WORKFLOWS for sp in SPECIES}):
        raise ValueError('Registry requires the complete unique 84-profile Prepared source catalogue')
    result = []
    for row in rows:
        pid = row['pipeline_id']
        original = next(r for r in inventory['workflows'] if r['pipeline_id'] == pid)
        profiles, checked = bind_profiles(root, catalogue, pid,
            reference_selection['reference_revisions'].get(pid), species, digest=digest)
        inputs.update(checked)
        templates = {}
        for kind in ('execution_template', 'delivery_template'):
            path = local(root, row[kind], file=False)
            provenance, checked = verify_template(path, pid, row[kind+'_revision'], digest=digest,
                frozen_samples_sha256=original['selected_samples_sha256'])
            inputs.update(checked)
            config = read(path/'main/config/config.json')
            expected_refs = {sp: str(root/profiles[sp]['native_reference']) for sp in species}
            if config.get('references') != expected_refs:
                # Original EV execution precedes the sealed full-RNA-only augmentation.
                if kind != 'execution_template' or pid != 'ev' or set(config.get('references', {})) != set(species):
                    raise ValueError('Template has a historical, missing or unselected reference binding: '+pid)
                for sp, original_reference in config['references'].items():
                    original_path = local(root, relative(root, original_reference), file=False)/'complete.json'
                    extension = read(root/profiles[sp]['native_reference']/'complete.json').get(
                        'identity', {}).get('source_sequence_augmentation', {})
                    if not extension or extension.get('original_complete_sha256') != digest(original_path):
                        raise ValueError('EV execution reference lacks its sealed complete-source extension')
                    inputs[str(original_path)] = digest(original_path)
            if (config.get('reference_snapshot') != SNAPSHOT or config.get('study') != original['source_name']
                    or Path(config.get('source_workflow', '')).resolve() != (path/'source').resolve()):
                raise ValueError('Template source/configuration is not its selected unified snapshot')
            templates[kind] = dict(path=row[kind], revision=row[kind+'_revision'],
                provenance_sha256=checked[str(path/'snapshot-provenance.json')], payload_files=len(provenance['payload']),
                provenance_schema=provenance.get('schema_version', 1),
                frozen_samples_sha256=original['selected_samples_sha256'])
        differs = row['execution_template'] != row['delivery_template']
        if differs and pid not in {'cell21', 'ev'}:
            raise ValueError('A different delivery template requires an explicit native packaging contract')
        example, checked = bind_example(root, row, original, templates['execution_template'], digest=digest)
        inputs.update(checked)
        execution = read(local(root, row['example_run'], file=False)/'execution.json')
        sp = example['species']
        native = execution['identity']['references'].get(sp, {})
        selected = profiles[sp]
        expected = dict(path=str(root/selected['native_reference']), manifest_sha256=selected['native_manifest_sha256'])
        if native.get('path') != expected['path'] or native.get('manifest_sha256') != expected['manifest_sha256']:
            extension = read(root/selected['native_reference']/'complete.json').get('identity', {}).get('source_sequence_augmentation', {})
            if (pid != 'ev' or not extension or not native.get('path')
                    or extension.get('original_complete_sha256') != digest(local(root, relative(root, native['path']), file=False)/'complete.json')):
                raise ValueError('Example reference is not the selected reference or its sealed EV source-only extension')
            original_path = local(root, relative(root, native['path']), file=False)/'complete.json'
            if native.get('manifest_sha256') != digest(original_path):
                raise ValueError('EV original execution reference changed')
            inputs[str(original_path)] = digest(original_path)
        result.append(dict(pipeline_id=pid, workflow_name=original['workflow_name'], source_name=original['source_name'],
            demo_job_id=original['workflow_name']+'-demo', route='site' if pid == 'cell21' else 'rna',
            analysis_unit=original['analysis_unit'], method=original['method'], references=profiles,
            **templates, delivery_requires_packaging_parity=differs, example=example))
    if any(digest(Path(p)) != expected for p, expected in inputs.items()):
        raise ValueError('Registry inputs changed during binding verification')
    return dict(schema_version=1, reference_snapshot=SNAPSHOT,
        status='verified_unified_bindings_pending_complete_production_acceptance', production_cutover=False,
        validation_scope='template payload bytes/permissions; sealed reference headers; exact example execution/sample bindings',
        source_artifact_validation='84-profile catalogue plus fresh per-use Prepared source verification',
        workflows=result, profiles=84, completed_native_examples=sum(r['example']['native_complete'] for r in result),
        inputs=inputs)


def stage_template(root, binding, destination, *, digest=sha):
    """Copy sealed payload only; preserve source configuration for the job adapter."""
    source = local(root, binding['path'], file=False)
    provenance, _ = verify_template(source, binding['pipeline_id'], binding['revision'],
        expected_sha256=binding['provenance_sha256'], digest=digest,
        frozen_samples_sha256=binding.get('frozen_samples_sha256'))
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=False)
    for row in provenance['payload']:
        target = destination/row['path']
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source/row['path'], target)
        if digest(target) != row['sha256']:
            raise ValueError('Template payload changed while staging: '+row['path'])
    shutil.copy2(source/'snapshot-provenance.json', destination/'snapshot-provenance.json')
    verify_template(destination, binding['pipeline_id'], binding['revision'],
        expected_sha256=binding['provenance_sha256'], digest=digest,
        frozen_samples_sha256=binding.get('frozen_samples_sha256'))
    return destination


def prepared_sources(root, profile, load_bundle, *, required, optional=(), digest=sha):
    """Use the exact source-file consumer for both prepared downloads and uploads."""
    native = local(root, profile['native_reference'], file=False)
    if digest(native/'complete.json') != profile['native_manifest_sha256']:
        raise ValueError('Registered native reference changed before source resolution')
    bundle = local(root, profile['source_bundle'], file=False)
    if digest(bundle/'web-reference.json') != profile['source_manifest_sha256']:
        raise ValueError('Registered downloadable source manifest changed')
    return load_bundle(bundle, profile['pipeline_id'], profile['species'], profile['native_manifest_sha256'],
        required=required, optional=optional, reference_revision=profile['reference_revision'],
        bundle_complete_sha256=profile['bundle_complete_sha256'], digest=digest)


def completed_example(root, entry, *, digest=sha):
    """Reject pending or stale example receipts; never fall back to a legacy cache."""
    example = entry['example']
    if not example['native_complete'] or example['execution_status'] != COMPLETE_EXECUTION:
        raise ValueError('Registered example has not completed native FASTQ execution')
    run = local(root, example['path'], file=False)
    for path, expected in [(run/'execution.json', example['execution_sha256']),
                           (run/'execution-config.json', example['config_sha256']),
                           (run/'cohort/complete.json', example['cohort_sha256']),
                           (local(root, example['samples_path']), example['samples_sha256'])]:
        if digest(path) != expected:
            raise ValueError('Registered example inputs changed; rebuild its explicit binding')
    receipt, cohort = read(run/'execution.json'), read(run/'cohort/complete.json')
    if (receipt.get('status') != COMPLETE_EXECUTION or cohort.get('status') != 'completed'
            or cohort.get('study') != entry['source_name']):
        raise ValueError('Registered example completion no longer matches its workflow')
    return run
