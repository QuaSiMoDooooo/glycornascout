#!/usr/bin/env python3
# Purpose: Validate a persistent unified workflow selection before starting Flask
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-11-08
"""Read non-executable JSON configuration; never select a registry implicitly."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile


WORKFLOWS = {'cell21', 'cell24', 'surface', 'merr', 'ont', 'amour',
             'scoops', 'rpal', 'ev', 'vegf', 'spcgrna', 'tnorna'}
SPECIES = {'human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis'}
REGISTRY_STATUS = 'verified_unified_bindings_pending_complete_production_acceptance'
CONFIG_FIELDS = {'schema_version', 'unified_root', 'registry_directory',
                 'registry_sha256', 'completion_sha256'}


def unique_object(pairs):
    value = {}
    for key, item in pairs:
        if key in value:
            raise ValueError('Duplicate JSON key: ' + key)
        value[key] = item
    return value


def read_json(path):
    raw = path.read_bytes()
    if len(raw) > 16 * 1024 * 1024:
        raise ValueError('Startup metadata exceeds 16 MiB: ' + str(path))
    value = json.loads(raw, object_pairs_hook=unique_object)
    if not isinstance(value, dict):
        raise ValueError('Startup metadata must be a JSON object: ' + str(path))
    return value, hashlib.sha256(raw).hexdigest()


def absolute_directory(value, label):
    if not isinstance(value, str) or not value or any(ord(c) < 32 for c in value):
        raise ValueError(label + ' must be an absolute directory')
    path = Path(value)
    if not path.is_absolute() or not path.is_dir():
        raise ValueError(label + ' must be an existing absolute directory')
    return path.resolve()


def child(root, value):
    if not isinstance(value, str) or not value or Path(value).is_absolute():
        raise ValueError('Registry paths must be relative to the unified root')
    path = (root / value).resolve()
    if not path.is_relative_to(root) or not path.exists():
        raise ValueError('Missing registry path or path outside the unified root: ' + value)
    return path


def sealed_json(path, expected):
    if not isinstance(expected, str) or re.fullmatch('[0-9a-f]{64}', expected) is None:
        raise ValueError('Missing or invalid SHA-256 for ' + str(path))
    value, digest = read_json(path)
    if digest != expected:
        raise ValueError('Startup metadata SHA-256 mismatch: ' + str(path))
    return value


def validate_registry(root, directory, expected=None):
    if not directory.is_relative_to(root):
        raise ValueError('The selected registry must be inside the unified root')
    registry_path, completion_path = directory / 'registry.json', directory / 'complete.json'
    registry, registry_sha = read_json(registry_path)
    completion, completion_sha = read_json(completion_path)
    if expected and (expected['registry_sha256'] != registry_sha
                     or expected['completion_sha256'] != completion_sha):
        raise ValueError('Persistent selection SHA-256 mismatch')
    if completion.get('registry_sha256') != registry_sha:
        raise ValueError('Registry and completion receipt SHA-256 differ')
    for value in (registry, completion):
        if (value.get('status') != REGISTRY_STATUS or value.get('production_cutover') is not False
                or type(value.get('profiles')) is not int or value['profiles'] != 84
                or type(value.get('completed_native_examples')) is not int
                or value['completed_native_examples'] != 12):
            raise ValueError('Startup requires 84 profiles and all 12 completed native examples/templates')
    staged = registry.get('staged_templates')
    if (type(completion.get('staged_templates')) is not int or completion['staged_templates'] != 12
            or not isinstance(staged, list) or len(staged) != 12
            or any(not isinstance(row, dict) for row in staged)
            or {row.get('pipeline_id') for row in staged} != WORKFLOWS):
        raise ValueError('Startup requires all twelve staged delivery templates')
    staged_paths = {row['pipeline_id']: absolute_directory(row.get('path'), 'staged template') for row in staged}
    if any(not path.is_relative_to(directory) for path in staged_paths.values()):
        raise ValueError('Staged delivery templates must belong to the selected registry')
    rows = registry.get('workflows')
    if (not isinstance(rows, list) or len(rows) != 12
            or any(not isinstance(row, dict) for row in rows)
            or {row.get('pipeline_id') for row in rows} != WORKFLOWS
            or rows[0].get('pipeline_id') != 'cell21' or completion.get('workflows') != 12
            or registry.get('schema_version') != 1
            or not isinstance(registry.get('reference_snapshot'), str)
            or not registry['reference_snapshot'].startswith('unified-')):
        raise ValueError('Startup requires the complete site-first twelve-workflow registry')
    snapshot = registry['reference_snapshot']
    for row in rows:
        pid, example = row['pipeline_id'], row.get('example', {})
        if (not isinstance(row.get('workflow_name'), str) or ' ' in row['workflow_name']
                or row.get('demo_job_id') != row['workflow_name'] + '-demo'
                or row.get('route') != ('site' if pid == 'cell21' else 'rna')
                or example.get('native_complete') is not True or example.get('species') not in SPECIES
                or type(example.get('samples')) is not int or example['samples'] < 1):
            raise ValueError('Incomplete workflow identity/example: ' + pid)
        if staged_paths[pid].name != row['workflow_name']:
            raise ValueError('Staged template name differs from the public workflow: ' + pid)
        for key in ('execution_template', 'delivery_template'):
            if not child(root, row.get(key, {}).get('path')).is_dir():
                raise ValueError('Missing selected template directory: ' + pid)
        execution = sealed_json(child(root, example.get('path')) / 'execution.json',
                                example.get('execution_sha256'))
        identity = execution.get('identity', {})
        if (identity.get('pipeline_id') != pid or execution.get('exit_code') != 0
                or execution.get('status') != 'native_execution_complete_pending_category_comparison'
                or identity.get('samples') != example['samples']):
            raise ValueError('Native execution receipt differs from the selected example: ' + pid)
        references = row.get('references')
        if not isinstance(references, dict) or set(references) != SPECIES:
            raise ValueError('Each workflow requires all seven species: ' + pid)
        for species, profile in references.items():
            manifest = sealed_json(child(root, profile.get('source_bundle')) / 'web-reference.json',
                                   profile.get('source_manifest_sha256'))
            if (profile.get('pipeline_id') != pid or profile.get('species') != species
                    or profile.get('reference_snapshot') != snapshot
                    or manifest.get('pipeline_id') != pid or manifest.get('species') != species
                    or manifest.get('reference_snapshot') != snapshot):
                raise ValueError('Prepared source identity differs: ' + pid + '/' + species)
    return dict(unified_root=str(root), registry_directory=str(directory),
                registry_sha256=registry_sha, completion_sha256=completion_sha,
                reference_snapshot=snapshot, workflows=12, profiles=84, completed_native_examples=12)


def selection(server, environment):
    explicit = 'GLYCO_WORKFLOW_SELECTION' in environment
    selected = environment.get('GLYCO_WORKFLOW_SELECTION')
    if explicit and (not selected or not Path(selected).is_absolute()):
        raise ValueError('GLYCO_WORKFLOW_SELECTION must name an absolute JSON file')
    path = Path(selected) if explicit else server / 'workflow/active-unified-reference.json'
    if explicit or path.exists() or path.is_symlink():
        config, config_sha = read_json(path)
        if set(config) != CONFIG_FIELDS or type(config.get('schema_version')) is not int or config['schema_version'] != 1:
            raise ValueError('Invalid persistent workflow selection schema')
        root = absolute_directory(config['unified_root'], 'unified_root')
        directory = absolute_directory(config['registry_directory'], 'registry_directory')
        for name, value in [('GLYCO_UNIFIED_ROOT', root), ('GLYCO_UNIFIED_REGISTRY', directory)]:
            if name in environment and absolute_directory(environment[name], name) != value:
                raise ValueError('Persistent selection conflicts with ' + name)
        result = validate_registry(root, directory, config)
        result.update(mode='unified', selection_source='file', selection_path=str(path.resolve()),
                      selection_sha256=config_sha)
        return result
    directory = environment.get('GLYCO_UNIFIED_REGISTRY')
    if directory:
        pipeline = Path(environment.get('GLYCO_PIPELINE_ROOT') or server.parents[2] / 'GlycoRNA_pipeline')
        root = absolute_directory(environment.get('GLYCO_UNIFIED_ROOT') or
                                  str(pipeline / 'test/multi-species-pipeline-unified-version'), 'GLYCO_UNIFIED_ROOT')
        result = validate_registry(root, absolute_directory(directory, 'GLYCO_UNIFIED_REGISTRY'))
        result.update(mode='unified', selection_source='environment')
        return result
    if 'GLYCO_UNIFIED_ROOT' in environment or 'GLYCO_UNIFIED_REGISTRY' in environment:
        raise ValueError('A unified root requires an explicitly selected registry')
    return dict(mode='legacy', selection_source='none')


def save_receipt(runtime, result):
    runtime.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix='.startup-selection-', suffix='.json', dir=runtime)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            json.dump(dict(schema_version=1, verified_at=datetime.now(timezone.utc).isoformat(),
                           pid=os.getpid(), **result), stream, indent=2, sort_keys=True)
            stream.write(chr(10))
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, runtime / 'startup-selection.json')
    finally:
        if os.path.exists(name):
            os.unlink(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--server-root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--check', action='store_true', help='Validate selection without starting or writing runtime')
    args = parser.parse_args()
    try:
        server = args.server_root.resolve()
        result = selection(server, os.environ)
        if args.check:
            print(json.dumps(result, indent=2, sort_keys=True))
            return 0
        if result['mode'] == 'unified':
            os.environ.update(GLYCO_UNIFIED_ROOT=result['unified_root'],
                              GLYCO_UNIFIED_REGISTRY=result['registry_directory'])
        save_receipt(Path(os.environ.get('GLYCO_RUNTIME') or server / 'runtime'), result)
        os.chdir(server)
        os.execv(sys.executable, [sys.executable, str(server / 'manage.py')])
    except (OSError, ValueError, TypeError, KeyError) as error:
        print('Workflow startup selection failed: ' + str(error), file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
