#!/usr/bin/env python3
# Purpose: Inspect this reproduction every 15 minutes and resume downstream after verified repairs
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
import datetime
import fcntl
import json
import logging
import os
from pathlib import Path
import subprocess
import time

from recovery_gates import recovery_gate

ROOT = Path(__file__).resolve().parents[3]
RESULT = ROOT / 'main/02-align-quantify/result'
DE = ROOT / 'main/03-differential-compare'
PYTHON = '/mnt/raid/wutian/.conda/envs/glycorna/bin/python'


def stamp():
    return datetime.datetime.now().astimezone().isoformat()


def save(path, value):
    temporary = path.with_name(path.name + '.partial')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')
    temporary.replace(path)


def owned_processes():
    processes = []
    for path in Path('/proc').iterdir():
        if not path.name.isdecimal():
            continue
        try:
            arguments = (path / 'cmdline').read_bytes().split(b'\0')
            # Match exact task script paths, not shell text or other workspaces.
            if not any(arg.startswith(str(ROOT).encode() + b'/main/') for arg in arguments):
                continue
            stat = (path / 'stat').read_text()
            fields = stat[stat.rfind(')') + 2:].split()
            if fields[0] != 'Z':
                processes.append(dict(pid=int(path.name), state=fields[0], starttime=fields[19],
                                      arguments=[arg.decode(errors='replace') for arg in arguments if arg]))
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    return processes


def snapshot():
    samples = json.loads((ROOT / 'main/config/samples.json').read_text())
    libraries, stages = [], {}
    for sample in samples:
        name = sample['library_name']
        folder = RESULT / name
        if (folder / 'complete.json').exists():
            libraries.append(name)
        else:
            try:
                stage = json.loads((folder / 'status.json').read_text())['stage']
            except (FileNotFoundError, json.JSONDecodeError, KeyError):
                stage = 'not-started'
            stages[stage] = stages.get(stage, 0) + 1
    gate = recovery_gate(ROOT)
    state = dict(checked_at=stamp(), interval_seconds=900, libraries=len(libraries), expected_libraries=len(samples),
                 pileups=sum((DE / 'data/pileup' / f'{s["library_name"]}.complete.json').exists() for s in samples),
                 incomplete_stages=stages, recovery_gate=gate, processes=owned_processes())
    progress = RESULT / 'sort-collision-reprocess-progress.json'
    if progress.exists():
        try:
            details = json.loads(progress.read_text())
            state['collision_replays'] = {k: details[k] for k in ['active', 'pending', 'failed', 'updated_at']}
            state['collision_replays']['passed'] = len(details['done'])
        except (json.JSONDecodeError, KeyError):
            state['collision_replays'] = dict(status='checkpoint-being-written')
    complete = DE / 'result/workflow-complete.json'
    validation = DE / 'result/final-validation.json'
    state['workflow_complete'] = (complete.exists() and validation.exists()
                                  and json.loads(validation.read_text()).get('status') == 'PASS')
    return state


def launch_downstream(state):
    if state['recovery_gate']['status'] != 'PASS' or state['workflow_complete']:
        return []
    # Never restart an exited workflow automatically: preserve its failure for review.
    journal = RESULT / 'scheduled-monitor-jobs.json'
    jobs = json.loads(journal.read_text()) if journal.exists() else []
    commands = [
        ('pileups', ROOT / 'main/02-align-quantify/script/run-pileups.py',
         ['--watch', '--workers', '1'], DE / 'result/pileup-scheduled.log'),
        ('downstream', DE / 'script/finish-active-run.py', [], DE / 'result/workflow-scheduled.log'),
    ]
    launched = []
    for name, script, options, logfile in commands:
        if any(str(script) in row['arguments'] for row in state['processes']):
            continue
        if any(row['name'] == name for row in jobs):
            state.setdefault('attention', []).append(f'{name}: launched previously but no longer live; inspect log')
            continue
        command = [PYTHON, str(script), *options]
        environment = os.environ.copy()
        environment['PATH'] = str(Path(PYTHON).parent) + ':' + environment.get('PATH', '')
        environment['OPENBLAS_NUM_THREADS'] = environment['OMP_NUM_THREADS'] = '1'
        with logfile.open('a') as output:
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=output,
                                       stderr=subprocess.STDOUT, start_new_session=True,
                                       cwd=ROOT, env=environment)
        job = dict(name=name, pid=process.pid, command=command, started_at=stamp(), log=str(logfile.relative_to(ROOT)))
        jobs.append(job)
        save(journal, jobs)
        launched.append(job)
    return launched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--interval', type=int, default=900)
    parser.add_argument('--once', action='store_true', help='Inspect once; do not start downstream processes')
    args = parser.parse_args()
    if args.interval < 60:
        parser.error('Interval must be at least 60 seconds')
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    with (RESULT / 'scheduled-monitor.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit('Another scheduled monitor is already live')
        while True:
            state = snapshot()
            state.update(monitor_pid=os.getpid(), interval_seconds=args.interval)
            if not args.once:
                state['launched'] = launch_downstream(state)
            save(RESULT / 'scheduled-monitor-status.json', state)
            with (RESULT / 'scheduled-monitor-history.jsonl').open('a') as history:
                history.write(json.dumps(state, ensure_ascii=False) + '\n')
            logging.info('libraries=%s/%s pileups=%s repairs=%s/%s workflow_complete=%s',
                         state['libraries'], state['expected_libraries'], state['pileups'],
                         state['recovery_gate']['passed'], state['recovery_gate']['required'], state['workflow_complete'])
            if args.once or state['workflow_complete']:
                break
            time.sleep(args.interval)


if __name__ == '__main__':
    main()
