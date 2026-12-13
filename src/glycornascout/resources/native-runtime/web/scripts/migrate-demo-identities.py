#!/usr/bin/env python3
"""Migrate public demo task records with the web service and workers stopped."""

import argparse
import fcntl
import os
from pathlib import Path
import socket
import sys

from bson import json_util


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from glycoserver.result_locations import resolve_directory
from glycoserver.store import JobStore
from glycoserver.unified_demo_refresh import ready
from glycoserver.workflow_identity import IDENTITIES, demo_job_id, workflow_name


def alias_record(pid, old_id):
    return {'_id': old_id, 'job_id': demo_job_id(pid), 'pipeline_id': pid}


def renamed_record(pid, original):
    return dict(original, _id=demo_job_id(pid), demo_generation_source_id=original['_id'],
                workflow_name=workflow_name(pid))


def insert_if_absent(collection, record):
    fields = {key: value for key, value in record.items() if key != '_id'}
    collection.update_one({'_id': record['_id']}, {'$setOnInsert': fields}, upsert=True)


def check_record(record, pid, ident):
    design = (record or {}).get('design', {})
    if (not record or record.get('_id') != ident or record.get('state') != 'completed'
            or record.get('permanent') is not True or record.get('kind') != 'example'
            or design.get('pipeline_id') != pid or design.get('sample_source') != 'literature-validation'
            or design.get('example_mode') != 'quick-demo' or not record.get('demo_generation')):
        raise ValueError(f'{pid} has no matching completed, frozen Quick demo at {ident}')


def preflight(store, runtime, backup=None):
    """Check every source, target and alias before changing the first record."""
    ids = {ident.casefold(): ident for ident in store.collection.distinct('_id') if isinstance(ident, str)}
    old_ids = [identity['legacy_demo_id'] for identity in IDENTITIES.values()]
    for collection, key in ((store.structures, 'job_id'), (store.collection, 'dispatch.source_job_id')):
        if collection.find_one({key: {'$in': old_ids}}, {'_id': 1}):
            raise ValueError(f'Task references in {collection.name}.{key} require migration')
    if store.collection.find_one({'state': {'$in': ['queued', 'validating', 'running']}}, {'_id': 1}):
        raise ValueError('Analysis jobs are active')
    tools = store.collection.database.tool_dispatch
    if tools.find_one({'dispatch.state': {'$in': ['waiting', 'claimed', 'started']}}, {'_id': 1}):
        raise ValueError('Tool jobs are active')
    if tools.find_one({'$or': [{'job_id': {'$in': old_ids}}, {'target_source.job_id': {'$in': old_ids}}]}, {'_id': 1}):
        raise ValueError('A tool job references a demo ID that requires migration')
    tombstones = runtime / 'expired-job-ids.txt'
    expired = set(tombstones.read_text(encoding='ascii', errors='ignore').splitlines()) if tombstones.exists() else set()
    originals = {}
    for pid, identity in IDENTITIES.items():
        old_id, new_id = identity['legacy_demo_id'], identity['demo_id']
        original = store.get(old_id)
        stored_target = store.get(new_id)
        stored_alias = store.aliases.find_one({'_id': old_id})
        saved = backup.get(pid) if backup is not None else original
        check_record(saved, pid, old_id)
        if original is not None and original != saved:
            raise ValueError(f'Source record changed after backup: {old_id}')
        target = renamed_record(pid, saved)
        if stored_target is not None and stored_target != target:
            raise ValueError(f'Target task ID is already in use: {new_id}')
        if original is None and stored_target is None:
            raise ValueError(f'Both records are absent: {pid}')
        alias = alias_record(pid, old_id)
        if (stored_alias is not None and stored_alias != alias) or store.aliases.find_one(
                {'job_id': new_id, '_id': {'$ne': old_id}}, {'_id': 1}):
            raise ValueError(f'Conflicting demo alias: {old_id}')
        if ids.get(new_id.casefold(), new_id) != new_id or new_id in expired:
            raise ValueError(f'Target collides with a registered or expired ID: {new_id}')
        for name in ('jobs', 'uploads', 'job-id-reservations', 'deleting'):
            path = runtime / name / new_id
            if path.exists() or path.is_symlink():
                raise ValueError(f'Target has an existing runtime path: {path}')
        old_directory = resolve_directory(runtime, old_id, saved)
        new_directory = resolve_directory(runtime, new_id, target)
        if old_directory != new_directory:
            raise ValueError(f'Demo generation path changed: {pid}')
        ready(new_directory, target, target['example_revision'])
        originals[pid] = saved
    return originals


def save_backup(path, records):
    """Keep complete MongoDB documents in a private, exclusive backup file."""
    descriptor = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(descriptor, 'w', encoding='utf-8') as handle:
        handle.write(json_util.dumps(records))
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())


def publish(store, originals):
    store.aliases.create_index('job_id', unique=True)
    for pid, original in originals.items():
        old_id = original['_id']
        target = renamed_record(pid, original)
        new_id = target['_id']
        insert_if_absent(store.collection, target)
        if store.get(new_id) != target:
            raise RuntimeError(f'Target record differs from verified source: {new_id}')
        alias = alias_record(pid, old_id)
        insert_if_absent(store.aliases, alias)
        if store.aliases.find_one({'_id': old_id}) != alias:
            raise RuntimeError(f'Alias publication failed: {old_id}')
        store.collection.delete_one({'_id': old_id, 'state': 'completed',
                                     'updated_at': original.get('updated_at'), 'demo_generation': original['demo_generation']})
        if store.get(old_id) is not None:
            raise RuntimeError(f'Source changed during migration: {old_id}')


def rollback(store, originals):
    for pid, original in originals.items():
        old_id, new_id = original['_id'], demo_job_id(pid)
        insert_if_absent(store.collection, original)
        if store.get(old_id) != original:
            raise RuntimeError(f'Could not restore the source record: {old_id}')
        store.aliases.delete_one(alias_record(pid, old_id))
        store.collection.delete_one({'_id': new_id, 'state': 'completed',
                                     'updated_at': original.get('updated_at'), 'demo_generation': original['demo_generation']})
        if store.get(new_id) is not None:
            raise RuntimeError(f'Could not remove the migrated record: {new_id}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    operation = parser.add_mutually_exclusive_group()
    operation.add_argument('--apply', action='store_true')
    operation.add_argument('--rollback', action='store_true')
    parser.add_argument('--backup', type=Path, help='Private rollback file under the WebServer runtime')
    args = parser.parse_args()
    runtime = Path(os.environ.get('GLYCO_RUNTIME') or ROOT / 'runtime').resolve()
    if (args.apply or args.rollback) and not args.backup:
        parser.error('--backup is required when changing records')
    backup_path = args.backup.resolve() if args.backup else None
    if backup_path and not backup_path.is_relative_to(runtime):
        parser.error('--backup must be inside the WebServer runtime')
    backup = None
    if backup_path and backup_path.exists():
        if backup_path.stat().st_mode & 0o077:
            parser.error('--backup must have mode 0600')
        backup = json_util.loads(backup_path.read_text(encoding='utf-8'))
    if args.rollback and backup is None:
        parser.error('--rollback requires an existing backup')
    store = JobStore(os.environ.get('GLYCO_MONGO_URI', 'mongodb://127.0.0.1:27026/'),
                     os.environ.get('GLYCO_MONGO_DB', 'glycorna_webserver'), initialize_email_indexes=False)
    if args.apply or args.rollback:
        with (runtime/'workflow-id-migration.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
                if probe.connect_ex(('127.0.0.1', int(os.environ.get('GLYCO_PORT', '1327')))) == 0:
                    raise ValueError('Stop the WebServer before changing demo records')
            originals = preflight(store, runtime, backup)
            if args.apply:
                if backup is None:
                    save_backup(backup_path, originals)
                publish(store, originals)
            else:
                rollback(store, originals)
    else:
        originals = preflight(store, runtime, backup)
    result = 'migrated' if args.apply else 'restored' if args.rollback else 'verified'
    for pid, record in originals.items():
        print(f'{result}: {record["_id"]} -> {demo_job_id(pid)}')


if __name__ == '__main__':
    main()
