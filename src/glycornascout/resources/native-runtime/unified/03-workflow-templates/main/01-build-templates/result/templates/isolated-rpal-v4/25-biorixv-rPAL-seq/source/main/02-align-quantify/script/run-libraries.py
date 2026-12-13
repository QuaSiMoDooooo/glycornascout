#!/usr/bin/env python3
# Purpose: Reproduce rPAL-seq trimming, alignment, UMI EM and hard-assigned BAMs
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-23
"""Run author parameters on complete GEO libraries, merging technical runs first."""
import argparse
import concurrent.futures
import csv
import datetime
import json
import logging
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[3]
ENV = Path('/mnt/raid/wutian/.conda/envs/glycorna')
os.environ['PATH'] = str(ENV / 'bin') + os.pathsep + os.environ['PATH']
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
PARAM = json.loads((ROOT / 'main/config/parameters.json').read_text())
PRE = ROOT / 'main/01-preprocess'
ALIGN = ROOT / 'main/02-align-quantify'


def stamp():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()


def command(cmd, log):
    log.write('\nCOMMAND ' + json.dumps([str(x) for x in cmd]) + '\n')
    log.flush()
    subprocess.run([str(x) for x in cmd], check=True, stdout=log, stderr=log)


def pipeline(left, right, outlog, errlog):
    outlog.write('\nPIPELINE ' + json.dumps([[str(x) for x in left], [str(x) for x in right]]) + '\n')
    outlog.flush()
    log_offset = Path(outlog.name).stat().st_size
    a = subprocess.Popen([str(x) for x in left], stdout=subprocess.PIPE, stderr=errlog)
    b = subprocess.Popen([str(x) for x in right], stdin=a.stdout, stdout=outlog, stderr=outlog)
    a.stdout.close()
    rb = b.wait()
    ra = a.wait()
    if rb or ra:
        raise RuntimeError(f'Pipeline failed: left={ra}, right={rb}')
    if 'sort' in [str(x) for x in right]:
        # samtools 1.24 can return zero after a temporary-file collision.
        outlog.flush()
        with Path(outlog.name).open('rb') as recorded:
            recorded.seek(log_offset)
            diagnostics = recorded.read().lower()
        if b'file exists' in diagnostics or b'failed to create' in diagnostics:
            raise RuntimeError('samtools sort reported a temporary-file failure despite exit zero')


def reusable_fastq(path, metadata, expected_input, log):
    """Accept interrupted-run FASTQ checkpoints only after report and gzip checks."""
    if not path.is_file():
        return False
    valid = False
    try:
        counts = json.loads(metadata.read_text())['read_counts']
        valid = counts['input'] == expected_input and 0 <= counts['output'] <= counts['input']
    except (FileNotFoundError, json.JSONDecodeError, KeyError):
        pass
    if valid:
        valid = subprocess.run(['pigz', '-t', str(path)], stdout=subprocess.DEVNULL, stderr=log).returncode == 0
    if not valid:
        log.write(f'RECOVERY discard incomplete FASTQ checkpoint {path}\n')
        path.unlink()
        if metadata.exists():
            metadata.unlink()
    return valid


def reusable_bam(path, log, expected_records=None):
    if not path.is_file():
        return False
    valid = subprocess.run(['samtools', 'quickcheck', '-v', str(path)], stdout=log, stderr=log).returncode == 0
    if valid and expected_records is not None:
        records = int(subprocess.check_output(['samtools', 'view', '-c', str(path)], text=True))
        valid = records == expected_records
    if not valid:
        log.write(f'RECOVERY discard incomplete BAM checkpoint {path}\n')
        path.unlink()
        index = Path(str(path) + '.bai')
        if index.exists():
            index.unlink()
    return valid


def process(sample, threads, keep_work):
    name = sample['library_name']
    result = ALIGN / 'result' / name
    result.mkdir(parents=True, exist_ok=True)
    done = result / 'complete.json'
    if done.is_file():
        return json.loads(done.read_text())
    started = time.monotonic()
    work = ALIGN / 'data' / name
    work.mkdir(parents=True, exist_ok=True)
    pref = PRE / 'result' / name
    pref.mkdir(parents=True, exist_ok=True)
    logs = result / 'commands.log'
    with logs.open('a', buffering=1) as log:
        status = dict(sample=name, species=sample['species'], group=sample['experiment_group'], started=stamp())
        (result / 'status.json').write_text(json.dumps({**status, 'stage': 'trimming'}))
        trimmed = PRE / 'data' / f'{name}.trimmed.fastq.gz'
        first = PRE / 'data' / f'{name}.pass1.fastq.gz'
        expected_reads = int(sample['expected_reads'])
        first_meta, second_meta = pref / 'pass1.json', pref / 'pass2.json'
        if trimmed.is_file():
            try:
                expected_second = json.loads(first_meta.read_text())['read_counts']['output']
            except (FileNotFoundError, json.JSONDecodeError, KeyError):
                expected_second = -1
            reusable_fastq(trimmed, second_meta, expected_second, log)
        if first.is_file() and not trimmed.is_file():
            reusable_fastq(first, first_meta, expected_reads, log)
        if not trimmed.is_file():
            if not first.is_file():
                with (pref / 'pass1.log').open('w') as plog:
                    pipeline(['pigz', '-dc', *sample['fastq_paths']],
                             ['cutadapt', '-j', str(threads), *PARAM['cutadapt_pass1'],
                              '--json', pref / 'pass1.json', '-o', first, '-'], plog, log)
            with (pref / 'pass2.log').open('w') as plog:
                command(['cutadapt', '-j', str(threads), *PARAM['cutadapt_pass2'],
                         '--json', pref / 'pass2.json', '-o', trimmed, first], plog)
            first.unlink()
        c1 = json.loads((pref / 'pass1.json').read_text())
        c2 = json.loads((pref / 'pass2.json').read_text())
        status['raw_reads'] = c1['read_counts']['input']
        status['trimmed_reads'] = c2['read_counts']['output']
        if status['raw_reads'] != int(sample['expected_reads']):
            raise ValueError(f'{name}: FASTQ read total differs from ENA: {status["raw_reads"]} vs {sample["expected_reads"]}')
        (result / 'status.json').write_text(json.dumps({**status, 'stage': 'alignment'}))
        qname = work / f'{name}.qname.bam'
        if qname.is_file():
            blog = result / 'bowtie2.log'
            aligner_finished = blog.is_file() and bool(re.search(r'overall alignment rate', blog.read_text()))
            if not aligner_finished:
                log.write(f'RECOVERY discard BAM without completed aligner report {qname}\n')
                qname.unlink()
            else:
                reusable_bam(qname, log)
        if not qname.is_file():
            name_sort = Path(tempfile.mkdtemp(prefix='namesort-', dir=work))
            with (result / 'bowtie2.log').open('w') as blog:
                pipeline(['bowtie2', *PARAM['bowtie2'], '-p', str(threads),
                          '-x', ALIGN / 'data/reference' / sample['species'], '-U', trimmed],
                         ['samtools', 'sort', '-n', '-@', '2', '-m', '512M',
                          '-T', name_sort / 'sort', '-o', qname, '-'], log, blog)
            command(['samtools', 'quickcheck', '-v', qname], log)
        marker = work / 'em.state-marker'
        counts = result / 'counts.tsv'
        state = Path(str(marker) + '.state')
        em = ALIGN / 'script/umi-em-dedup.py'
        common = ['--out-counts', counts, '--tempdb', marker, '--umi-from', 'qname',
                  '--qname-umi-split', '_', '--umi-length', '12', '--weight-mode', 'AS',
                  '--beta', '0.1', '--gamma', '1.0', '--min-mapq', '0',
                  '--max-iters', '30', '--tol', '1e-3', '--perread-delta-as', '2',
                  '--perread-topk', '0', '--shards', '64', '--tmpdir', work]
        (result / 'status.json').write_text(json.dumps({**status, 'stage': 'em'}))
        if not marker.is_file() or not counts.is_file():
            # A previous failed ingest cannot be reused as a complete shard set.
            if state.exists():
                shutil.rmtree(state)
            with (result / 'em.log').open('w') as elog:
                command(['python', em, qname, '--phase', 'em', *common], elog)
        meta = json.loads((state / 'meta.json').read_text())
        shutil.copyfile(state / 'meta.json', result / 'em-meta.json')
        status['umi_groups'] = int(meta['usable_groups'])
        with counts.open() as f:
            values = [float(x['count']) for x in csv.DictReader(f, delimiter='\t')]
        status['count_sum'] = sum(values)
        if abs(status['count_sum'] - status['umi_groups']) > 0.02:
            raise ValueError(f'{name}: EM count conservation failure')
        (result / 'status.json').write_text(json.dumps({**status, 'stage': 'hard-assignment'}))
        hard = result / 'hard.coord.bam'
        if hard.is_file():
            reusable_bam(hard, log, status['umi_groups'])
        if not hard.is_file():
            coordinate_sort = Path(tempfile.mkdtemp(prefix='coordsort-', dir=work))
            with (result / 'hard-assignment.log').open('w') as hlog:
                pipeline(['python', em, qname, '--phase', 'dedup', *common,
                          '--out-bam', '-', '--assigned-mapq', '255', '--no-tags',
                          '--assign-workers', '2', '--io-threads', '2'],
                         ['samtools', 'sort', '-@', '2', '-m', '512M', '-T', coordinate_sort / 'sort',
                          '-o', hard, '-'], log, hlog)
        command(['samtools', 'quickcheck', '-v', hard], log)
        command(['samtools', 'index', '-@', '2', hard], log)
        nhard = int(subprocess.check_output(['samtools', 'view', '-c', str(hard)], text=True))
        status['hard_bam_reads'] = nhard
        if nhard != status['umi_groups']:
            raise ValueError(f'{name}: hard BAM groups {nhard} != EM groups {status["umi_groups"]}')
        status['seconds'] = round(time.monotonic() - started, 2)
        status['finished'] = stamp()
        status['stage'] = 'complete'
        done.write_text(json.dumps(status, indent=2))
        (result / 'status.json').write_text(json.dumps(status))
        if not keep_work:
            shutil.rmtree(work)
            trimmed.unlink()
    logging.info('COMPLETE %s raw=%d UMI=%d %.1f minutes', name, status['raw_reads'], status['umi_groups'], status['seconds'] / 60)
    return status


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers', type=int, default=24)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--libraries', nargs='*')
    ap.add_argument('--exclude', nargs='*', default=[])
    ap.add_argument('--keep-work', action='store_true')
    ap.add_argument('--resume-first', action='store_true', help='Schedule incomplete existing library checkpoints before new libraries')
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    samples = json.loads((ROOT / 'main/config/samples.json').read_text())
    if args.libraries:
        selected = set(args.libraries)
        samples = [s for s in samples if s['library_name'] in selected]
        if len(samples) != len(selected):
            raise ValueError('Unknown library requested')
    samples = [s for s in samples if s['library_name'] not in set(args.exclude)]
    # Finish manageable complete groups first, and retain deterministic order.
    samples.sort(key=lambda s: (s['experiment_group'] != '293T', s['experiment_group'], int(s['replicate']), s['condition']))
    if args.resume_first:
        samples.sort(key=lambda s: not ((ALIGN / 'result' / s['library_name'] / 'status.json').is_file()
                                       and not (ALIGN / 'result' / s['library_name'] / 'complete.json').is_file()))
    failed = []
    logging.info('START %d libraries, %d workers, %d threads per aligner', len(samples), args.workers, args.threads)
    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        futures = {pool.submit(process, s, args.threads, args.keep_work): s for s in samples}
        for future in concurrent.futures.as_completed(futures):
            sample = futures[future]
            try:
                future.result()
            except Exception as exc:
                logging.exception('FAILED %s', sample['library_name'])
                failed.append({'library': sample['library_name'], 'error': str(exc)})
    (ALIGN / 'result/failures.json').write_text(json.dumps(failed, indent=2))
    logging.info('FINISH failures=%d', len(failed))
    return bool(failed)


if __name__ == '__main__':
    sys.exit(main())
