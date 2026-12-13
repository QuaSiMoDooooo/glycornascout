# Purpose: Extend the immutable native Web registry with independently verified AnalChem metadata packaging contracts
# Created: 2026-11-09
# Creator: Quasimodo
# Last modified: 2026-11-09
"""Versioned registry; original live acceptance drivers keep their pinned implementation.

The build contract retains every original scope, native reference and example
check. The sole added path independently proves the two AnalChem CSV-capacity
transformations; it does not waive scientific or production acceptance.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

CONTRACT_PATH = Path(__file__).resolve().with_name('metadata-template-contract.py')
SPEC = importlib.util.spec_from_file_location('registry_v2_metadata_contract', CONTRACT_PATH)
CONTRACT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CONTRACT)
BASE = CONTRACT.BASE
IMPLEMENTATION_PATHS = (CONTRACT.BASE_PATH, CONTRACT.ADAPTER_PATH, CONTRACT_PATH)
SNAPSHOT, WORKFLOWS, SPECIES = BASE.SNAPSHOT, BASE.WORKFLOWS, BASE.SPECIES
CATALOGUE_STATUS, COMPLETE_EXECUTION = BASE.CATALOGUE_STATUS, BASE.COMPLETE_EXECUTION
sha, read, local, relative = BASE.sha, BASE.read, BASE.local, BASE.relative
scope, verify_template = BASE.scope, BASE.verify_template
bind_profiles, bind_example = BASE.bind_profiles, BASE.bind_example
stage_template, prepared_sources, completed_example = BASE.stage_template, BASE.prepared_sources, BASE.completed_example


def merge_inputs(early, late):
    """A later packaging proof must never replace an earlier frozen fingerprint."""
    if any(path in early and early[path] != checksum for path, checksum in late.items()):
        raise ValueError('Versioned registry cannot rebind an earlier input fingerprint')
    return {**early, **late}


def build(root, selection_path, inventory_path, reference_selection_path, species_path, catalogue_path, *, digest=sha):
    root = Path(root).resolve()
    paths = [selection_path, inventory_path, reference_selection_path, species_path, catalogue_path]
    inputs = {str(Path(p)): digest(p) for p in [*IMPLEMENTATION_PATHS, Path(__file__), *paths]}
    if any(digest(p) != expected for p, expected in CONTRACT.DEPENDENCIES.items()):
        raise ValueError('Versioned registry dependency changed')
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
        inputs = merge_inputs(inputs, checked)
        templates = {}
        for kind in ('execution_template', 'delivery_template'):
            path = local(root, row[kind], file=False)
            provenance, checked = verify_template(path, pid, row[kind+'_revision'], digest=digest,
                frozen_samples_sha256=original['selected_samples_sha256'])
            inputs = merge_inputs(inputs, checked)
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
        packaging = None
        if differs and pid not in {'cell21', 'ev'}:
            packaging, checked = CONTRACT.verify(root, row, original, selection_path, digest=digest)
            inputs = merge_inputs(inputs, checked)
        example, checked = bind_example(root, row, original, templates['execution_template'], digest=digest)
        inputs = merge_inputs(inputs, checked)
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
        if packaging is not None:
            result[-1]['delivery_packaging_contract'] = packaging
    if any(digest(Path(p)) != expected for p, expected in inputs.items()):
        raise ValueError('Registry inputs changed during binding verification')
    return dict(schema_version=1, reference_snapshot=SNAPSHOT,
        status='verified_unified_bindings_pending_complete_production_acceptance', production_cutover=False,
        validation_scope='template payload bytes/permissions; sealed reference headers; exact example execution/sample bindings',
        source_artifact_validation='84-profile catalogue plus fresh per-use Prepared source verification',
        workflows=result, profiles=84, completed_native_examples=sum(r['example']['native_complete'] for r in result),
        inputs=inputs)
