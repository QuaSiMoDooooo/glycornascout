# Purpose: Dispatch persisted analysis and tool jobs inside a shared systemd resource group
# Created: 2026-11-30
# Creator: Quasimodo
# Last modified: 2026-12-03
"""Single-host FIFO dispatch. MongoDB stores admission, systemd owns process lifetimes."""
from __future__ import annotations

from contextlib import contextmanager
from datetime import datetime, timedelta, timezone
import fcntl
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import runpy
import subprocess
import sys
import tempfile
import time
import traceback
import uuid

from pymongo import ReturnDocument
from pymongo.errors import AutoReconnect, DuplicateKeyError

from .store import JobStore

LIMITS = {'analyze': 4, 'blast': 12, 'motif': 12, 'secondary': 12, 'structure': 2}
TOOL_DIRECTORIES = {'blast': 'blast-jobs', 'motif': 'motif-jobs', 'secondary': 'secondary-jobs'}
ACTIVE = ('claimed', 'started')
CPU_LIMIT = 144
MEMORY_LIMIT = 600 * 1024**3
STARTUP_RETRY_DELAYS = (2, 4, 8)
STARTUP_RETRY_LIMIT = 3
ROOT = Path(__file__).resolve().parents[1]
LOG = logging.getLogger(__name__)


def user_manager_environment():
    environment = os.environ.copy()
    directory = f'/run/user/{os.getuid()}'
    environment.setdefault('XDG_RUNTIME_DIR', directory)
    environment.setdefault('DBUS_SESSION_BUS_ADDRESS', f'unix:path={directory}/bus')
    return environment


def utcnow():
    return datetime.now(timezone.utc).isoformat()


class JobQueue:
    def __init__(self, runtime, store):
        self.runtime = Path(runtime).resolve()
        self.store = store
        self.prefix = 'glycorna' + hashlib.sha256(os.fsencode(self.runtime)).hexdigest()[:12]
        self.slice = self.prefix + '.slice'
        self.directory = self.runtime / 'job-queue'

    def collection(self, kind):
        if kind == 'analyze':
            return self.store.collection
        return self.store.collection.database.tool_dispatch

    @contextmanager
    def lock(self):
        self.directory.mkdir(mode=0o700, parents=True, exist_ok=True)
        with (self.directory / 'dispatch.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            yield

    @staticmethod
    def waiting(kind, **payload):
        return dict(kind=kind, state='waiting', **payload)

    def enqueue(self, kind, ident, expires_at, **payload):
        document = dict(_id=ident, created_at=utcnow(), expires_at=expires_at,
                        dispatch=self.waiting(kind, **payload))
        try:
            self.collection(kind).insert_one(document)
        except DuplicateKeyError:
            if kind != 'structure':
                raise
            return False
        return True

    def unit(self, kind, ident):
        if kind not in LIMITS or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,78}', ident):
            raise ValueError('Invalid queued task identity')
        return f'{self.prefix}-{kind}-{ident}.service'

    def tool_directory(self, kind, ident, dispatch):
        if kind in TOOL_DIRECTORIES:
            return self.runtime / TOOL_DIRECTORIES[kind] / ident
        directory = Path(dispatch['directory']).resolve()
        if not directory.is_relative_to(self.runtime / 'jobs' / dispatch['parent']):
            raise ValueError('RNA structure directory leaves its analysis')
        return directory

    @staticmethod
    def service(*args, check=True):
        return subprocess.run(['systemctl', '--user', *args], check=check, capture_output=True,
                              text=True, timeout=20, env=user_manager_environment())

    def properties(self, unit):
        result = self.service('show', unit, '-p', 'LoadState', '-p', 'ActiveState',
                              '-p', 'Result', '-p', 'ControlGroup', '-p', 'ExecMainStatus', check=False)
        properties = dict(line.split('=', 1) for line in result.stdout.splitlines() if '=' in line)
        if 'LoadState' not in properties or 'ActiveState' not in properties:
            raise RuntimeError('Cannot read the user systemd unit state')
        return properties

    def enforce_limits(self):
        self.service('start', self.slice)
        self.service('set-property', '--runtime', self.slice, f'CPUQuota={CPU_LIMIT * 100}%',
                     f'MemoryMax={MEMORY_LIMIT}')
        self.check_limits()

    def check_limits(self):
        group = self.properties(self.slice).get('ControlGroup', '')
        if not group.startswith('/') or not group.endswith('/' + self.slice):
            raise RuntimeError('The analysis resource group is unavailable')
        path = Path('/sys/fs/cgroup') / group.lstrip('/')
        quota, period = (path / 'cpu.max').read_text().split()
        memory = (path / 'memory.max').read_text().strip()
        if quota == 'max' or int(quota) != CPU_LIMIT * int(period) or memory != str(MEMORY_LIMIT):
            raise RuntimeError('The analysis resource group lacks its configured CPU or memory limit')

    def start(self, kind, ident):
        unit = self.unit(kind, ident)
        subprocess.run(
            ['systemd-run', '--user', '--quiet', f'--unit={unit}', f'--slice={self.slice}',
             '--service-type=exec', '--property=KillMode=control-group', '--property=OOMPolicy=kill',
             '--property=TimeoutStopSec=8s', f'--working-directory={ROOT}',
             sys.executable, '-c', 'from glycoserver.job_queue import main; main()',
             str(self.runtime), kind, ident],
            check=True, capture_output=True, text=True, timeout=20, env=user_manager_environment(),
        )

    def stop(self, kind, ident):
        unit = self.unit(kind, ident)
        properties = self.properties(unit)
        if properties['ActiveState'] not in ('inactive', 'failed'):
            self.service('stop', unit)
            properties = self.properties(unit)
        if properties['ActiveState'] not in ('inactive', 'failed'):
            raise RuntimeError('The job process group is still stopping')
        group = properties.get('ControlGroup', '')
        if group:
            events = Path('/sys/fs/cgroup') / group.lstrip('/') / 'cgroup.events'
            if events.exists() and dict(row.split() for row in events.read_text().splitlines())['populated'] != '0':
                raise RuntimeError('The job process group is still stopping')
        if properties['ActiveState'] == 'failed':
            self.service('reset-failed', unit, check=False)

    def _cancel(self, kind, ident):
        collection = self.collection(kind)
        job = collection.find_one({'_id': ident}, {'dispatch': 1})
        dispatch = (job or {}).get('dispatch')
        if dispatch and dispatch['kind'] == kind:
            if dispatch['state'] in (*ACTIVE, 'stopping'):
                collection.update_one({'_id': ident}, {'$set': {'dispatch.state': 'stopping'}})
                self.stop(kind, ident)
            if kind == 'analyze':
                collection.update_one({'_id': ident}, {'$set': {'dispatch.state': 'cancelled'}})
            else:
                collection.delete_one({'_id': ident})
        return dispatch is not None

    def cancel_tool(self, kind, ident):
        with self.lock():
            return self._cancel(kind, ident)

    def cancel_analysis(self, ident):
        if not hasattr(self.store, 'collection'):
            return False
        with self.lock():
            self.store.collection.update_one({'_id': ident}, {'$set': {'queue_deleting': True}})
            children = self.collection('structure').find(
                {'dispatch.kind': 'structure', 'dispatch.parent': ident}, {'_id': 1})
            for child in children:
                self._cancel('structure', child['_id'])
            return self._cancel('analyze', ident)

    def prepare_analysis_deletion(self, ident):
        try:
            self.cancel_analysis(ident)
        except (OSError, subprocess.SubprocessError, RuntimeError) as error:
            LOG.warning('Analysis job could not be stopped: %s', error)
            return False
        return True

    @staticmethod
    def is_active(properties):
        return properties['ActiveState'] not in ('inactive', 'failed')

    def fail(self, kind, job, result):
        ident, dispatch = job['_id'], job['dispatch']
        error = ('This job exceeded the shared memory limit.' if result == 'oom-kill' else
                 'The worker stopped before completion. Submit the input again.')
        if kind == 'analyze':
            if result == 'database-unavailable':
                error = 'The worker could not connect to the job database after several attempts. See the workflow log.'
            self.store.collection.update_one(
                {'_id': ident, 'state': {'$in': ['queued', 'validating', 'running']}},
                {'$set': dict(state='failed', failure_stage='worker', error=error, updated_at=utcnow())},
            )
            return
        directory = self.tool_directory(kind, ident, dispatch)
        if kind == 'structure':
            from .structures import read_status, write_status
            if read_status(directory).get('status') in {'queued', 'running'}:
                write_status(directory, 'failed', error=error)
            return
        path = directory / 'status.json'
        if path.is_file():
            from .secondary_analysis import save_json
            state = json.loads(path.read_text())
            if state['state'] in {'queued', 'running'}:
                save_json(path, dict(state, state='failed', stage='Analysis failed', error=error))

    def reconcile(self, kind):
        collection = self.collection(kind)
        query = {'dispatch.kind': kind, 'dispatch.state': {'$in': [*ACTIVE, 'stopping']}}
        active = 0
        for job in collection.find(query):
            ident, dispatch = job['_id'], job['dispatch']
            properties = self.properties(self.unit(kind, ident))
            if dispatch['state'] == 'stopping':
                # A previous stop failed and the API or expiration cleanup owns its retry.
                active += int(self.is_active(properties))
                continue
            if self.is_active(properties):
                active += 1
                continue
            if dispatch['state'] == 'claimed' and properties['LoadState'] == 'not-found':
                # The wrapper marks entry before any scientific work.
                collection.update_one({'_id': ident, 'dispatch.state': 'claimed'},
                                      {'$set': {'dispatch.state': 'waiting'}})
                continue
            self.stop(kind, ident)
            result = properties.get('Result')
            if (kind == 'analyze' and result == 'exit-code' and properties.get('ExecMainStatus') == str(os.EX_TEMPFAIL)):
                result = 'database-unavailable'
                attempts = dispatch.get('startup_failures', 0) + 1
                if attempts < STARTUP_RETRY_LIMIT:
                    retry_at = datetime.now(timezone.utc) + timedelta(seconds=30 * attempts)
                    collection.update_one(
                        {'_id': ident, 'dispatch.state': dispatch['state']},
                        {'$unset': {'dispatch.worker_claim': ''},
                         '$set': {'dispatch.state': 'waiting', 'dispatch.startup_failures': attempts,
                                  'dispatch.retry_at': retry_at.isoformat()}},
                    )
                    continue
            if kind == 'analyze' and job['state'] in ('queued', 'validating', 'running'):
                from .worker import log_step
                directory = self.runtime / 'jobs' / ident
                if directory.is_dir():
                    status = properties.get('ExecMainStatus') or 'unknown'
                    try:
                        log_step(directory, f'Worker exited: systemd result={result or "unknown"}, status={status}')
                    except OSError:
                        LOG.exception('Could not record worker exit for %s', ident)
            self.fail(kind, job, result)
            if kind == 'analyze':
                collection.update_one({'_id': ident}, {'$unset': {'dispatch': ''}})
            else:
                collection.delete_one({'_id': ident})
        return active

    def tick(self):
        with self.lock():
            self.check_limits()
            now = utcnow()
            for kind, limit in LIMITS.items():
                active = self.reconcile(kind)
                collection = self.collection(kind)
                for _ in range(max(0, limit - active)):
                    query = {'dispatch.kind': kind, 'dispatch.state': 'waiting', 'expires_at': {'$gt': now},
                             'queue_deleting': {'$ne': True},
                             '$or': [{'dispatch.retry_at': {'$exists': False}}, {'dispatch.retry_at': {'$lte': now}}]}
                    job = collection.find_one_and_update(
                        query, {'$set': {'dispatch.state': 'claimed'}},
                        sort=[('created_at', 1), ('_id', 1)], return_document=ReturnDocument.AFTER,
                    )
                    if job is None:
                        break
                    self.start(kind, job['_id'])

    def run(self):
        for kind in ('analyze', 'blast'):
            self.collection(kind).create_index([('dispatch.kind', 1), ('dispatch.state', 1), ('created_at', 1), ('_id', 1)])
        needs_setup = True
        while True:
            try:
                if needs_setup:
                    self.enforce_limits()
                self.tick()
                needs_setup = False
            except (OSError, subprocess.SubprocessError, RuntimeError, AutoReconnect) as error:
                LOG.warning('Dispatch paused: %s', error)
                needs_setup = True
            time.sleep(5 if needs_setup else 1)

    def claim_worker(self, kind, ident):
        claim = uuid.uuid4().hex
        # A connection can drop after MongoDB accepted the transition.
        query = {'_id': ident, 'dispatch.kind': kind, '$or': [
            {'dispatch.state': 'claimed'},
            {'dispatch.state': 'started', 'dispatch.worker_claim': claim},
        ]}
        update = {'$set': {'dispatch.state': 'started', 'dispatch.worker_claim': claim}}
        for delay in (*STARTUP_RETRY_DELAYS, None):
            try:
                return self.collection(kind).find_one_and_update(
                    query, update, return_document=ReturnDocument.AFTER,
                )
            except AutoReconnect:
                if kind != 'analyze':
                    raise
                detail = ('The job database is unavailable after startup retries.'
                          if delay is None else f'The job database is unavailable. Retrying in {delay} seconds.')
                from .worker import log_step
                log_step(self.runtime / 'jobs' / ident, detail)
                if delay is None:
                    raise SystemExit(os.EX_TEMPFAIL)
                time.sleep(delay)

    def work(self, kind, ident):
        self.check_limits()
        group = Path('/proc/self/cgroup').read_text().strip().split('::', 1)[-1]
        if f'/{self.slice}/{self.unit(kind, ident)}' not in group:
            raise RuntimeError('The worker is outside the managed resource group')
        job = self.claim_worker(kind, ident)
        if job is None:
            return
        dispatch = job['dispatch']
        directory = (self.runtime / 'jobs' / ident if kind == 'analyze' else
                     self.tool_directory(kind, ident, dispatch))
        log_name = 'worker-stdout.log' if kind == 'analyze' else 'worker.log'
        with (directory / log_name).open('a') as stream:
            os.dup2(stream.fileno(), 1)
            os.dup2(stream.fileno(), 2)
        if kind == 'analyze':
            from .worker import execute
            execute(ident, self.runtime, os.environ['GLYCO_MONGO_URI'], os.environ['GLYCO_MONGO_DB'],
                    store=self.store, job=job)
            return
        if kind == 'structure':
            from .api import generate_queued_structure
            generate_queued_structure(self.store, dispatch, directory)
            return
        module = {'blast': 'blast_worker', 'motif': 'motif_worker', 'secondary': 'secondary_worker'}[kind]
        sys.argv = [module, str(directory), *dispatch['arguments']]
        runpy.run_module(f'glycoserver.{module}', run_name='__main__')

    def supervisor(self):
        """Keep the user service available when the logind user manager returns."""
        self.directory.mkdir(mode=0o700, parents=True, exist_ok=True)
        env = {key: value for key, value in os.environ.items()
               if key.startswith(('GLYCO_', 'CONDA_', 'LC_')) or key in {
                   'PATH', 'LANG', 'TZ', 'SALMON_NO_VERSION_CHECK', 'LD_LIBRARY_PATH',
               }}
        env['GLYCO_RUNTIME'] = str(self.runtime)
        env['GLYCO_JOB_CORES'] = str(min(32, int(env.get('GLYCO_JOB_CORES', '32'))))
        with tempfile.NamedTemporaryFile(mode='w', dir=self.directory, delete=False) as stream:
            json.dump(env, stream)
            path = Path(stream.name)
        path.replace(self.directory / 'environment.json')
        unit = self.prefix + '-scheduler.service'
        while True:
            try:
                if not self.is_active(self.properties(unit)):
                    subprocess.run(
                        ['systemd-run', '--user', '--quiet', '--collect', f'--unit={unit}', '--service-type=exec',
                         '--property=Restart=on-failure', '--property=RestartSec=3s', f'--working-directory={ROOT}',
                         sys.executable, '-c', 'from glycoserver.job_queue import main; main()',
                         str(self.runtime)],
                        check=True, capture_output=True, timeout=20, env=user_manager_environment(),
                    )
            except (OSError, subprocess.SubprocessError, RuntimeError) as error:
                LOG.warning('Scheduler unavailable: %s', error)
            time.sleep(10)


def current_queue():
    from flask import current_app
    return JobQueue(current_app.config['RUNTIME'], current_app.extensions['job_store'])


def stop_queued_tool(kind, ident):
    try:
        current_queue().cancel_tool(kind, ident)
    except (OSError, subprocess.SubprocessError, RuntimeError) as error:
        LOG.warning('Tool job could not be stopped: %s', error)
        return False
    return True


def main():
    runtime = Path(sys.argv[1]).resolve()
    worker = len(sys.argv) != 2
    analysis = len(sys.argv) == 4 and sys.argv[2] == 'analyze'
    logging.basicConfig(level=logging.INFO)
    try:
        os.environ.update(json.loads((runtime / 'job-queue/environment.json').read_text()))
        queue = JobQueue(runtime, JobStore(os.environ['GLYCO_MONGO_URI'], os.environ['GLYCO_MONGO_DB'],
                                         initialize_email_indexes=False))
        if worker:
            queue.work(*sys.argv[2:])
        else:
            queue.run()
    except Exception:
        if analysis and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,78}', sys.argv[3]):
            path = runtime / 'jobs' / sys.argv[3] / 'worker-error.txt'
            if path.parent.is_dir() and not path.exists():
                path.write_text(traceback.format_exc(), encoding='utf-8')
        raise


if __name__ == '__main__':
    main()
