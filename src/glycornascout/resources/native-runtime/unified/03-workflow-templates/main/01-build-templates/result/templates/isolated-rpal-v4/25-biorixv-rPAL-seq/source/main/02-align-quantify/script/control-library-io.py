#!/usr/bin/env python3
# Purpose: Temporarily limit active library processes while preserving computations through STOP/CONT
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
import datetime
import json
import os
from pathlib import Path
import signal
import subprocess
import time

ROOT = Path(__file__).resolve().parents[3]
RESULT = ROOT / 'main/02-align-quantify/result'
STOP = False


def on_signal(signum, frame):
    global STOP
    STOP = True


def processes():
    rows = {}
    for path in Path('/proc').iterdir():
        if not path.name.isdecimal():
            continue
        try:
            raw = (path / 'stat').read_text()
            fields = raw[raw.rfind(')') + 2:].split()
            rows[int(path.name)] = dict(parent=int(fields[1]), state=fields[0], start=fields[19])
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    return rows


def roots():
    result = []
    paths = [ROOT / 'main/config/resume-execution.json', RESULT / 'sort-collision-reprocess-job.json',
             RESULT / '23i/hard-repair-job.json', RESULT / '30p/hard-repair-job.json',
             RESULT / 'scheduled-monitor-jobs.json']
    for path in paths:
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        if isinstance(data, list):
            candidates = [x['pid'] for x in data]
        else:
            candidates = [x['pid'] for x in data['jobs'] if x['name'] == 'libraries'] if 'jobs' in data else [data['pid']]
        for pid in candidates:
            process = Path('/proc') / str(pid)
            try:
                if str(ROOT).encode() in (process / 'cmdline').read_bytes():
                    result.append(pid)
            except (FileNotFoundError, ProcessLookupError):
                pass
    return result


def send(pid, start, signum):
    try:
        raw = (Path('/proc') / str(pid) / 'stat').read_text()
        if raw[raw.rfind(')') + 2:].split()[19] == start:
            os.kill(pid, signum)
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        pass


def written_bytes():
    for line in Path('/proc/diskstats').read_text().splitlines():
        fields = line.split()
        if fields[2] == 'md0':
            return int(fields[9]) * 512
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--slots', type=int, default=8)
    parser.add_argument('--seconds', type=int, default=300, help='0 keeps the limit until explicitly stopped')
    args = parser.parse_args()
    if args.slots < 1 or args.seconds < 0:
        parser.error('Positive slots and nonnegative duration required')
    signal.signal(signal.SIGTERM, on_signal)
    signal.signal(signal.SIGINT, on_signal)
    names = [x['library_name'] for x in json.loads((ROOT / 'main/config/samples.json').read_text())]
    started, initial_bytes = time.monotonic(), written_bytes()
    paused, selected, deprioritized = {}, set(), set()
    journal = RESULT / 'io-control-state.json'
    try:
        while not STOP and (args.seconds == 0 or time.monotonic() - started < args.seconds):
            rows = processes()
            owned = set(roots())
            while True:
                new = owned | {pid for pid, row in rows.items() if row['parent'] in owned}
                if new == owned:
                    break
                owned = new
            for pid in owned:
                identity = (pid, rows[pid]['start']) if pid in rows else None
                if identity is None or identity in deprioritized:
                    continue
                try:
                    for task in (Path('/proc') / str(pid) / 'task').iterdir():
                        os.setpriority(os.PRIO_PROCESS, int(task.name), 19)
                    subprocess.run(['ionice', '-c', '3', '-p', str(pid)],
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
                    deprioritized.add(identity)
                except (FileNotFoundError, ProcessLookupError):
                    pass
            labels = {}
            for pid in owned:
                try:
                    command = (Path('/proc') / str(pid) / 'cmdline').read_bytes().replace(b'\0', b' ').decode()
                    matches = [name for name in names if any(key in command for key in
                               [f'/data/{name}/', f'/result/{name}/', f'/data/{name}.',
                                f'--libraries {name} ', f'--library {name} '])]
                    if len(matches) == 1:
                        labels[pid] = matches[0]
                except (FileNotFoundError, ProcessLookupError):
                    pass
            for _ in range(12):
                additions = {pid: labels[row['parent']] for pid, row in rows.items()
                             if pid in owned and pid not in labels and row['parent'] in labels}
                if not additions:
                    break
                labels.update(additions)
            live_names = set(labels.values())
            selected &= live_names
            def priority(name):
                path = RESULT / name / 'status.json'
                try:
                    stage = json.loads(path.read_text())['stage']
                except (FileNotFoundError, json.JSONDecodeError):
                    stage = 'unknown'
                return ({'hard-assignment': 0, 'em': 1, 'alignment': 2, 'trimming': 3}.get(stage, 4), name)
            selected.update(sorted(live_names - selected, key=priority)[:max(0, args.slots - len(selected))])
            for pid, name in labels.items():
                row = rows[pid]
                if name in selected:
                    if pid in paused:
                        send(pid, paused.pop(pid), signal.SIGCONT)
                elif row['state'] != 'Z':
                    send(pid, row['start'], signal.SIGSTOP)
                    paused[pid] = row['start']
            elapsed = time.monotonic() - started
            state = dict(pid=os.getpid(), active=True, updated_at=datetime.datetime.now().astimezone().isoformat(),
                         slots=args.slots, selected=sorted(selected), paused=paused,
                         elapsed_seconds=elapsed, aggregate_md0_write_MBps=(written_bytes() - initial_bytes) / elapsed / 1e6)
            journal.write_text(json.dumps(state, indent=2) + '\n')
            time.sleep(15)
    finally:
        for pid, start in paused.items():
            send(pid, start, signal.SIGCONT)
        elapsed = time.monotonic() - started
        state = dict(pid=os.getpid(), active=False, restored_all_processes=True, elapsed_seconds=elapsed,
                     slots=args.slots, aggregate_md0_write_MBps=(written_bytes() - initial_bytes) / elapsed / 1e6,
                     finished_at=datetime.datetime.now().astimezone().isoformat())
        journal.write_text(json.dumps(state, indent=2) + '\n')
        print(json.dumps(state, indent=2))


if __name__ == '__main__':
    main()
