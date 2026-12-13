# Purpose: Independently verify immutable AnalChem metadata-capacity delivery packaging against the complete executed native template
# Created: 2026-11-09
# Creator: Quasimodo
# Last modified: 2026-11-09
"""A packaging proof, not FASTQ execution, numeric parity or production acceptance."""
from __future__ import annotations

import copy
from datetime import datetime
import hashlib
import importlib.util
from pathlib import Path
import stat

ROOT = Path(__file__).resolve().parents[3]
BASE_PATH = ROOT / '03-workflow-templates/main/src/unified-workflow-registry.py'
ADAPTER_PATH = ROOT / '03-workflow-templates/main/01-build-templates/script/bind-metadata-capacity-templates.py'
DEPENDENCIES = {
    str(BASE_PATH): 'e9dc30e453a64a62e0f0366e3e4fb25185fd49c10a61eae4e180cf57581fd1e1',
    str(ADAPTER_PATH): '6b08f9d491864e37e04dee3eb8d70b40b5643165cf4ebefdb6eebd55f537404a',
}
SUPPORTED = frozenset({'spcgrna', 'tnorna'})
CHANGED = frozenset({'main/src/workflow-runtime.py', 'main/config/config.json',
                     'main/config/source-workflow.json'})
POLICY = '; AnalChem delivery CSV capacity accepts complete selected source aliases without changing native methods'


def require(value, message):
    if not value:
        raise ValueError(message)


def load(name, path):
    with path.open('rb') as stream:
        actual = hashlib.file_digest(stream, 'sha256').hexdigest()
    require(actual == DEPENDENCIES[str(path)], 'Packaging verifier dependency differs: ' + str(path))
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


BASE = load('metadata_contract_native_registry', BASE_PATH)
ADAPTER = load('metadata_contract_original_binding', ADAPTER_PATH)


def selection_link(root, row, selection_path, *, digest=BASE.sha):
    """Verify the exact parent selection and the entire two-template binding receipt."""
    root = Path(root).resolve()
    selection_path = BASE.local(root, BASE.relative(root, selection_path))
    chosen = BASE.read(selection_path)
    require(row.get('pipeline_id') in SUPPORTED, 'No metadata packaging contract for this workflow')
    revision = row['delivery_template_revision']
    require(isinstance(revision, str) and revision and all(c in 'abcdefghijklmnopqrstuvwxyz0123456789-' for c in revision)
            and revision[0] != '-' and '--' not in revision and revision[-1] != '-', 'Unsafe packaging revision')
    receipt_path = BASE.local(root,
        '03-workflow-templates/main/01-build-templates/result/metadata-capacity-' + revision + '.json')
    receipt = BASE.read(receipt_path)
    parent_path = BASE.local(root, BASE.relative(root, receipt['original_selection']))
    previous = BASE.read(parent_path)
    require(receipt.get('status') == 'complete_metadata_capacity_delivery_templates_not_production_cutover'
            and receipt.get('production_cutover') is False and receipt.get('goal_complete') is False
            and receipt.get('selection') == str(selection_path)
            and receipt.get('selection_sha256') == digest(selection_path)
            and receipt.get('original_selection_sha256') == digest(parent_path)
            and chosen.get('supersedes_selection_sha256') == digest(parent_path),
            'Metadata packaging receipt or selection linkage differs')
    before, after = previous.get('workflows', []), chosen.get('workflows', [])
    records = receipt.get('templates', [])
    require(len(before) == len(after) == 12 and len(records) == 2
            and {r['pipeline_id'] for r in records} == SUPPORTED
            and [r['pipeline_id'] for r in before] == [r['pipeline_id'] for r in after]
            and len({r['pipeline_id'] for r in before}) == 12,
            'Packaging must preserve twelve unique workflows with exactly two AnalChem delivery revisions')
    expected = copy.deepcopy(previous)
    expected['supersedes_selection_sha256'] = digest(parent_path)
    expected['policy'] = previous['policy'] + POLICY
    for prior, current in zip(expected['workflows'], after, strict=True):
        if prior['pipeline_id'] in SUPPORTED:
            require(prior['execution_template'] == prior['delivery_template']
                    and prior['execution_template_revision'] == prior['delivery_template_revision'],
                    'Metadata parent must be the executed native template')
            record = next(r for r in records if r['pipeline_id'] == prior['pipeline_id'])
            parent = BASE.local(root, prior['execution_template'], file=False)
            destination = parent.parent.parent / revision / parent.name
            require(record['template'] == str(destination) and record['revision'] == revision,
                    'Metadata delivery path differs from the binding contract')
            prior.update(delivery_template=BASE.relative(root, destination), delivery_template_revision=revision)
    require(chosen == expected and row == next(r for r in after if r['pipeline_id'] == row['pipeline_id']),
            'Packaging changed native execution, references, samples or other selection content')
    pins = {str(selection_path): digest(selection_path), str(parent_path): digest(parent_path),
            str(receipt_path): digest(receipt_path)}
    return receipt, pins


def verify(root, row, original, selection_path, *, digest=BASE.sha):
    """Reject self-sealed method changes; recompute the permitted transformation."""
    pins = dict(DEPENDENCIES)
    require(all(digest(path) == expected for path, expected in pins.items()),
            'Metadata packaging verifier implementation dependency changed')
    receipt, checked = selection_link(root, row, selection_path, digest=digest)
    pins.update(checked)
    pid = row['pipeline_id']
    require(original['pipeline_id'] == pid, 'Metadata packaging inventory workflow differs')
    parent = BASE.local(root, row['execution_template'], file=False)
    child = BASE.local(root, row['delivery_template'], file=False)
    reports = []
    inventories = []
    for path, revision in [(parent, row['execution_template_revision']), (child, row['delivery_template_revision'])]:
        report, inputs = BASE.verify_template(path, pid, revision, digest=digest,
            frozen_samples_sha256=original['selected_samples_sha256'])
        pins.update(inputs)
        reports.append(report)
        inventories.append(inputs)
    before, after = reports
    parent_members = {r['path']: r for r in before['payload']}
    child_members = {r['path']: r for r in after['payload']}
    require(parent_members.keys() == child_members.keys(), 'Metadata packaging added or removed payload files')
    changed = set()
    for name, item in parent_members.items():
        actual = child_members[name]
        require(actual['executable'] == item['executable']
                and stat.S_IMODE((parent / name).stat().st_mode) == stat.S_IMODE((child / name).stat().st_mode),
                'Metadata packaging changed file permissions: ' + name)
        if actual['sha256'] != item['sha256']:
            changed.add(name)
        else:
            require(actual == item, 'Metadata packaging changed unchanged-member metadata: ' + name)
    require(changed == CHANGED, 'Metadata packaging changed unexpected payload files')
    require((child / ADAPTER.RUNTIME).read_bytes()
            == ADAPTER.runtime_capacity((parent / ADAPTER.RUNTIME).read_bytes().decode('utf-8')).encode('utf-8'),
            'Metadata runtime differs from the exact capacity-only transformation')
    for name in ('main/config/config.json', 'main/config/source-workflow.json'):
        require(BASE.read(child / name) == ADAPTER.rebase(BASE.read(parent / name), parent, child),
                'Metadata packaging changed configuration beyond template path rebasing: ' + name)
    source = BASE.read(child / 'main/config/source-workflow.json')
    require(source.get('source') == source.get('source_resolved') == str(child / 'source'),
            'Metadata source manifest does not identify its complete task source')
    source_names = []
    for item in source['files']:
        path = BASE.local(child / 'source', str(Path(item['path']).relative_to(child / 'source')))
        require(digest(path) == item['sha256'], 'Metadata source manifest fingerprint differs')
        source_names.append(str(path.relative_to(child)))
    require(len(source_names) == len(set(source_names))
            and set(source_names) == {n for n in child_members if n.startswith('source/')},
            'Metadata source manifest does not cover the complete native source')
    expected = copy.deepcopy(before)
    expected.update(template_revision=row['delivery_template_revision'], created_at=after['created_at'],
        parent_template=dict(path=str(parent), provenance_sha256=digest(parent / 'snapshot-provenance.json')),
        metadata_field_capacity=dict(bytes=ADAPTER.LIMIT, reason='complete source alias metadata; unchanged native analysis AST'))
    require(datetime.fromisoformat(after['created_at']).tzinfo is not None, 'Packaging creation time must include a timezone')
    expected.setdefault('build_adapters', []).append(dict(adapter='native-runtime-csv-field-capacity',
        field_limit_bytes=ADAPTER.LIMIT, native_method_ast_unchanged=True, affected_entry_points=['quantify', 'cohort']))
    expected.setdefault('builder_sources', {})[str(ADAPTER_PATH)] = DEPENDENCIES[str(ADAPTER_PATH)]
    for item in expected['files']:
        item['snapshot_sha256'] = digest(child / item['snapshot'])
    expected['payload'] = after['payload']
    require(after == expected, 'Metadata provenance changed beyond the explicit capacity packaging contract')
    record = next(r for r in receipt['templates'] if r['pipeline_id'] == pid)
    expected_record = dict(pipeline_id=pid, template=str(child), revision=row['delivery_template_revision'],
        inputs=inventories[0], outputs=inventories[1], changed_payload=[r['path'] for r in before['payload'] if r['path'] in CHANGED],
        native_method_ast_unchanged=True, references_unchanged=True, parameters_unchanged=True, source_scripts_unchanged=True)
    require(record == expected_record, 'Metadata binding receipt differs from independently verified complete payloads')
    pins[str(Path(__file__).resolve())] = digest(__file__)
    require(all(digest(path) == expected for path, expected in pins.items()), 'Metadata packaging inputs changed during verification')
    return dict(contract='analchem-csv-field-capacity-v1', pipeline_id=pid,
        execution_template=str(parent), delivery_template=str(child), field_limit_bytes=ADAPTER.LIMIT,
        complete_payload_files=len(parent_members), changed_payload=sorted(CHANGED),
        native_method_ast_unchanged=True, references_unchanged=True, parameters_unchanged=True,
        source_scripts_unchanged=True, scientific_execution_accepted=False, production_cutover=False), pins
