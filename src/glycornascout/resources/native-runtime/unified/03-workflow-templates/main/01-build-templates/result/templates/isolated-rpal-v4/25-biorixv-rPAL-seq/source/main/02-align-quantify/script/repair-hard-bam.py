#!/usr/bin/env python3
# Purpose: Replay hard assignments into a file and verify conservation through an isolated sort
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
import argparse
import contextlib
import datetime
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import tempfile

import pysam

ROOT = Path(__file__).resolve().parents[3]
ALIGN = ROOT / 'main/02-align-quantify'
ENV = Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')


def fingerprint(path):
    count = total = xor = 0
    with pysam.AlignmentFile(path, 'rb') as handle:
        for record in handle:
            value = int.from_bytes(hashlib.sha256(record.to_string().encode()).digest(), 'big')
            count += 1
            total = (total + value) % (1 << 256)
            xor ^= value
    return dict(records=count, SAM_sha256_sum=f'{total:064x}', SAM_sha256_xor=f'{xor:064x}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', required=True)
    args = parser.parse_args()
    matches = [s for s in json.loads((ROOT / 'main/config/samples.json').read_text()) if s['library_name'] == args.library]
    if len(matches) != 1:
        parser.error('Unknown library')
    name = args.library
    result, work = ALIGN / 'result' / name, ALIGN / 'data' / name
    if (result / 'complete.json').exists():
        raise ValueError('Refusing to replace a completed library')
    meta = json.loads((result / 'em-meta.json').read_text())
    expected = int(meta['usable_groups'])
    source = ALIGN / 'script/umi-em-dedup.py'
    spec = importlib.util.spec_from_file_location('rpal_em', source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    temporary = Path(tempfile.mkdtemp(prefix='isolated-hard-repair-', dir=work))
    direct, ordered = temporary / 'hard.unsorted.bam', temporary / 'hard.coordinate.bam'
    databases = [str(work / 'em.state-marker.state' / f'assign.{i:03d}.dbm') for i in range(int(meta['shards']))]
    report = dict(library=name, started_at=datetime.datetime.now().astimezone().isoformat(),
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), expected_groups=expected,
                  input_qname_bam=str(work / f'{name}.qname.bam'), io_threads=0,
                  assignment_dbm_reused=True, em_counts_recomputed=False)
    report['failed_coordinate_fingerprint'] = fingerprint(result / 'hard.coord.bam')
    with (result / 'hard-repair.log').open('w') as log:
        with contextlib.redirect_stderr(log):
            module.write_hard_bam(str(work / f'{name}.qname.bam'), str(direct), databases,
                                  'qname', '_', 12, 255, None, 0, threads=0,
                                  set_tags=False, n_shards=int(meta['shards']))
        before = fingerprint(direct)
        if before['records'] != expected:
            raise ValueError(f'Direct hard BAM has {before["records"]}, expected {expected}')
        command = [str(ENV / 'samtools'), 'sort', '-@', '2', '-m', '512M', '-T', str(temporary / 'sort'),
                   '-o', str(ordered), str(direct)]
        log.write(json.dumps(command) + '\n')
        log.flush()
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        after = fingerprint(ordered)
        if before != after:
            raise ValueError('Record count or order-independent complete SAM fingerprint changed during sort')
        subprocess.run([str(ENV / 'samtools'), 'quickcheck', '-v', str(ordered)], check=True, stdout=log, stderr=log)
        subprocess.run([str(ENV / 'samtools'), 'index', '-@', '2', str(ordered)], check=True, stdout=log, stderr=log)
        report.update(direct_fingerprint=before, sorted_fingerprint=after, isolated_sort_command=command)
        report['status'] = 'coordinate_bam_verified'
        (result / 'hard-repair-verification.json').write_text(json.dumps(report, indent=2) + '\n')
        original = result / 'hard.coord.bam'
        backup = result / 'hard.coord.failed-before-repair.bam'
        if backup.exists():
            raise ValueError('A previous recovery backup already exists; review it before another replay')
        original.replace(backup)
        if Path(str(original) + '.bai').exists():
            Path(str(original) + '.bai').replace(Path(str(backup) + '.bai'))
        ordered.replace(original)
        Path(str(ordered) + '.bai').replace(Path(str(original) + '.bai'))
        command = [str(ENV / 'python'), str(ALIGN / 'script/run-libraries.py'), '--libraries', name, '--workers', '1', '--threads', '4']
        log.write(json.dumps(command) + '\n')
        log.flush()
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    complete = json.loads((result / 'complete.json').read_text())
    if complete['umi_groups'] != expected or complete['hard_bam_reads'] != expected:
        raise ValueError('Library completion does not match replayed group count')
    report.update(status='PASS', finished_at=datetime.datetime.now().astimezone().isoformat())
    (result / 'hard-repair-verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
