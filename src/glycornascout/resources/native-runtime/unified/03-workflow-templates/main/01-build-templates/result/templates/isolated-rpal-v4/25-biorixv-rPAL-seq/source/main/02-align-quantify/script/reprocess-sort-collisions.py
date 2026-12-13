#!/usr/bin/env python3
# Purpose: Quarantine and reprocess libraries affected by stale samtools name-sort collisions
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import concurrent.futures
import datetime
import importlib.util
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[3]
ALIGN = ROOT / 'main/02-align-quantify'
PILEUP = ROOT / 'main/03-differential-compare/data/pileup'
ENV = Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')


def utc_stamp():
    return datetime.datetime.now().astimezone().isoformat()


def replay(sample, archive):
    name = sample['library_name']
    result, work = ALIGN / 'result' / name, ALIGN / 'data' / name
    library_archive = archive / name
    library_archive.mkdir(parents=True, exist_ok=True)
    destination = Path(tempfile.mkdtemp(prefix='attempt-', dir=library_archive))
    status_file = result / 'status.json'
    if status_file.exists() and not (result / 'complete.json').exists():
        status = json.loads(status_file.read_text())
        if status['stage'] not in ['hard-assignment', 'complete']:
            original_log = (ALIGN / 'result/resume-run.log').read_text()
            if f'ERROR FAILED {name}\n' not in original_log and not (library_archive / 'original-complete.json').exists():
                raise ValueError(f'{name} is not at a terminal original stage')
    with (destination / 'reprocess.log').open('w') as log:
        for base, folder, names in [
            (result, destination / 'result', None),
            (work, destination / 'work', None),
            (PILEUP, destination / 'pileup', [f'{name}.complete.json', f'{name}.cpup.tsv.gz',
                                             f'{name}.cpup.tsv.gz.partial', f'{name}.log']),
        ]:
            folder.mkdir(exist_ok=True)
            if names is None:
                names = [p.name for p in base.iterdir()] if base.exists() else []
            for filename in names:
                path = base / filename
                if path.exists():
                    shutil.move(str(path), str(folder / filename))
        # Completed originals may have deleted trimmed FASTQ. Incomplete originals
        # retain valid trimming checkpoints; run-libraries verifies those before use.
        command = [str(ENV / 'python'), str(ALIGN / 'script/run-libraries.py'), '--libraries', name,
                   '--workers', '1', '--threads', '4']
        log.write(json.dumps(command) + '\n')
        log.flush()
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    complete = json.loads((result / 'complete.json').read_text())
    outcome = dict(status='PASS', library=name, finished_at=utc_stamp(),
                   raw_reads=complete['raw_reads'], umi_groups=complete['umi_groups'],
                   reason='Prior name-sort logged stale temporary-file collisions; alignment and downstream repeated.',
                   archive=str(destination.relative_to(ROOT)))
    (result / 'sort-collision-reprocess.json').write_text(json.dumps(outcome, indent=2) + '\n')
    return outcome


def main():
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    os.environ['PATH'] = str(ENV) + os.pathsep + os.environ['PATH']
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['OMP_NUM_THREADS'] = '1'
    samples = {s['library_name']: s for s in json.loads((ROOT / 'main/config/samples.json').read_text())}
    affected = json.loads((ALIGN / 'result/sort-collision-affected-libraries.json').read_text())
    names = {r['library'] for r in affected if r['stage'] == 'namesort'}
    names |= {'42h', 'e1p', 'dVA3p'}
    source = json.loads((ROOT / 'main/config/resume-execution.json').read_text())
    original_pid = next(x['pid'] for x in source['jobs'] if x['name'] == 'libraries')
    archive = ALIGN / 'data/sort-collision-quarantine'
    archive.mkdir(exist_ok=True)
    already_complete = set()
    already_replayed = []
    # Remove affected completion markers immediately so a later downstream watcher
    # cannot mistake an original completion for a reprocessed library.
    for name in names:
        replay_status = ALIGN / 'result' / name / 'sort-collision-reprocess.json'
        if replay_status.exists() and json.loads(replay_status.read_text()).get('status') == 'PASS':
            already_replayed.append(json.loads(replay_status.read_text()))
            continue
        marker = ALIGN / 'result' / name / 'complete.json'
        if (archive / name / 'original-complete.json').exists():
            already_complete.add(name)
        if marker.exists():
            destination = archive / name
            destination.mkdir(exist_ok=True)
            if not (destination / 'original-complete.json').exists():
                shutil.copyfile(marker, destination / 'original-complete.json')
            marker.unlink()
            already_complete.add(name)
    pending, active, done, failed = set(names) - {r['library'] for r in already_replayed}, {}, already_replayed, []
    logging.info('REPROCESS %d affected libraries, max 4 concurrent', len(names))
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        while pending or active:
            root = Path('/proc') / str(original_pid)
            original_live = root.exists() and str(ROOT).encode() in (root / 'cmdline').read_bytes()
            for name in sorted(list(pending)):
                if len(active) >= 4:
                    break
                status_file = ALIGN / 'result' / name / 'status.json'
                stage = json.loads(status_file.read_text())['stage'] if status_file.exists() else None
                complete = (ALIGN / 'result' / name / 'complete.json').exists() or name in already_complete
                terminal_failure = False
                log = ALIGN / 'result/resume-run.log'
                if log.exists():
                    terminal_failure = f'ERROR FAILED {name}\n' in log.read_text()
                if original_live and not complete and stage != 'complete' and not terminal_failure:
                    continue
                # A terminal status can precede completion logging during cleanup.
                work = ALIGN / 'data' / name
                if original_live and name not in already_complete and not terminal_failure and work.exists() and any(work.iterdir()):
                    continue
                pending.remove(name)
                active[pool.submit(replay, samples[name], archive)] = name
                logging.info('START REPLAY %s', name)
            for future in [f for f in active if f.done()]:
                name = active.pop(future)
                try:
                    outcome = future.result()
                    done.append(outcome)
                    logging.info('PASS REPLAY %s', name)
                except Exception as error:
                    logging.exception('FAILED REPLAY %s', name)
                    failed.append(dict(library=name, error=str(error)))
            checkpoint = dict(started_libraries=sorted(names), pending=sorted(pending),
                              active=sorted(active.values()), done=done, failed=failed, updated_at=utc_stamp())
            (ALIGN / 'result/sort-collision-reprocess-progress.json').write_text(json.dumps(checkpoint, indent=2) + '\n')
            if pending or active:
                time.sleep(30)
    if failed:
        raise RuntimeError(f'{len(failed)} collision replays failed')
    checkpoint['status'] = 'PASS'
    (ALIGN / 'result/sort-collision-reprocess-progress.json').write_text(json.dumps(checkpoint, indent=2) + '\n')
    logging.info('ALL REPLAYS COMPLETE; restart pileup and downstream watchers')


if __name__ == '__main__':
    main()
