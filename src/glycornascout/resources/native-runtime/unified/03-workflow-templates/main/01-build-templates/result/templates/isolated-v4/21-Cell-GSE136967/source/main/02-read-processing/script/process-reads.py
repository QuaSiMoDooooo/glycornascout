#!/usr/bin/env python3
# Purpose: Process all original FASTQs and run the seven-stage unmasked cascade without historical result inputs
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import logging
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import ARCHIVE, BOWTIE, CONFIG, POLICY, PROJECT, READS, REF, SAMPLES, read, save_json, sha, write

ADAPTER = 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG'
TOOLS = Path(sys.executable).parent
CORE_PATH = ARCHIVE / 'workflow/scripts/cascade_core.py'
CONVERTER = ARCHIVE / 'workflow/scripts/fasta_to_fastq.pl'


def run_pipeline(commands, output, log):
    processes = []
    with Path(output).open('wb') as out, Path(log).open('ab') as errors:
        previous = None
        for index, command in enumerate(commands):
            process = subprocess.Popen(command, stdin=previous,
                                       stdout=out if index == len(commands)-1 else subprocess.PIPE,
                                       stderr=errors)
            if previous is not None:
                previous.close()
            processes.append(process)
            previous = process.stdout
        codes = [process.wait() for process in processes]
    if any(codes):
        raise RuntimeError(f'Pipeline failed: {codes}; see {log}')


def fastq_count(path):
    count = int(subprocess.check_output(['wc', '-l', str(path)], text=True).split()[0])
    assert count % 4 == 0
    return count // 4


def preprocess(sample, metadata):
    run = sample['run']
    folder = READS / 'data/preprocess' / run
    folder.mkdir(parents=True, exist_ok=True)
    source = PROJECT / 'rawdata/GSE136967' / (run+'.fastq.gz')
    output = folder / 'f18.fastq'
    checkpoint = folder / 'complete.json'
    signature = {'raw_path': str(source), 'raw_bytes': source.stat().st_size,
                 'policy_sha256': sha(POLICY), 'converter_sha256': sha(CONVERTER),
                 'preprocessing': 'Q33_q25_p80_collapse_before_adapter_l32_first18_weight1'}
    if checkpoint.exists():
        state = json.loads(checkpoint.read_text())
        assert state['signature'] == signature and sha(output) == state['output_sha256']
        logging.info('%s verified preprocessing checkpoint', run)
        return state
    logging.info('%s preprocessing original FASTQ', run)
    started = time.time()
    digest, md5 = hashlib.sha256(), hashlib.md5()
    with source.open('rb') as handle:
        for block in iter(lambda: handle.read(8*1024*1024), b''):
            digest.update(block); md5.update(block)
    assert md5.hexdigest() == metadata['fastq_md5'], (run, 'official FASTQ MD5 mismatch')
    quality = folder / 'quality.fastq'
    collapsed = folder / 'collapsed.fasta'
    run_pipeline([['gzip', '-dc', str(source)],
                  [str(TOOLS / 'fastq_quality_filter'), '-v', '-Q33', '-q25', '-p80']],
                 quality, folder / 'quality.log')
    quality_count = fastq_count(quality)
    with (folder / 'collapse.log').open('wb') as log:
        subprocess.run([str(TOOLS / 'fastx_collapser'), '-v', '-Q33', '-i', str(quality), '-o', str(collapsed)],
                       stderr=log, stdout=log, check=True)
    with collapsed.open('rb') as handle:
        unique_count = sum(line.startswith(b'>') for line in handle)
    run_pipeline([['perl', str(CONVERTER), str(collapsed)],
                  [str(TOOLS / 'fastx_clipper'), '-v', '-n', '-l32', '-Q33', '-a', ADAPTER],
                  [str(TOOLS / 'fastx_trimmer'), '-f18', '-Q33']], output, folder / 'trim.log')
    count = fastq_count(output)
    assert 0 < count <= unique_count <= quality_count <= int(metadata['read_count'])
    state = {'status': 'PASS', 'run': run, 'signature': signature,
             'raw_sha256': digest.hexdigest(), 'raw_md5': md5.hexdigest(),
             'raw_reads_official_metadata': int(metadata['read_count']), 'quality_pass_reads': quality_count,
             'collapsed_unique_records': unique_count, 'processed_records': count,
             'output': str(output), 'output_sha256': sha(output), 'elapsed_seconds': time.time()-started,
             'temporary_files_removed': ['quality.fastq', 'collapsed.fasta']}
    save_json(checkpoint, state)
    quality.unlink(); collapsed.unlink()
    logging.info('%s preprocessing done: %s records', run, count)
    return state


def map_sample(sample, core, threads, reference_manifest_sha):
    run = sample['run']
    folder = READS / 'data/mapping' / run
    folder.mkdir(parents=True, exist_ok=True)
    reads = READS / 'data/preprocess' / run / 'f18.fastq'
    root = ARCHIVE / 'resources/references'
    indexes = [('DV', root / 'viral/DV'), ('ZV', root / 'viral/ZV'), ('HCV_JFH1', root / 'viral/HCV_JFH1'),
               ('repeat', REF / 'data/index/repeat'), ('retroviral', root / 'GRCh38/retroviral/retro_spaced'),
               ('trna', REF / 'data/index/trna'), ('genome', root / 'GRCh38/GRCh38_bowtie/GRCh38')]
    stages = []
    for name, index in indexes:
        assert core.index_exists(index), index
        output, unaligned = folder / (name+'.signal.json.gz'), folder / (name+'.unaligned.fastq.gz')
        checkpoint = folder / (name+'.complete.json')
        signature = {'input_sha256': sha(reads), 'index_manifest_sha256': reference_manifest_sha,
                     'core_sha256': sha(CORE_PATH), 'policy_sha256': sha(POLICY),
                     'index': str(index), 'threads': threads, 'masker': None, 'weight': 1}
        if checkpoint.exists():
            state = json.loads(checkpoint.read_text())
            assert state['signature'] == signature and sha(output) == state['output_sha256'] and sha(unaligned) == state['unaligned_sha256']
            with gzip.open(output, 'rt') as handle:
                payload = json.load(handle)
        else:
            logging.info('%s %s starting', run, name)
            started = time.time()
            stats, signal = core.run_stage(name, index, reads, unaligned, folder / (name+'.bowtie2.log'),
                                           threads, None, None, str(BOWTIE), 'gzip', aligner_args=None,
                                           signal_weight='molecule', rtstop_rule=CONFIG['rtstop_rule'])
            assert stats['conservation_ok']
            payload = {'run': run, 'stage': name, 'stats': stats, 'signal': signal}
            save_json(output, payload)
            save_json(checkpoint, {'status': 'PASS', 'signature': signature, 'output_sha256': sha(output),
                                  'unaligned_sha256': sha(unaligned), 'elapsed_seconds': time.time()-started})
            logging.info('%s %s done: input=%s MAPQ30_RT=%s', run, name, stats['input_reads'], stats['mapq30_rtstops_before_mask'])
        stages.append({**sample, 'stage': name, **payload['stats']})
        reads = unaligned
    save_json(folder / 'run-manifest.json', {'run': run, 'stages': stages})
    return stages


def await_and_map(sample, core, threads, reference_manifest_sha, preprocessing_pid):
    checkpoint = READS / 'data/preprocess' / sample['run'] / 'complete.json'
    while not checkpoint.exists():
        try:
            os.kill(preprocessing_pid, 0)
        except ProcessLookupError as error:
            raise RuntimeError('Preprocessing ended without checkpoint: '+sample['run']) from error
        time.sleep(10)
    state = json.loads(checkpoint.read_text())
    assert state['status'] == 'PASS' and state['signature']['policy_sha256'] == sha(POLICY)
    assert sha(state['output']) == state['output_sha256']
    return map_sample(sample, core, threads, reference_manifest_sha)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=['preprocess', 'map', 'all'], default='all')
    parser.add_argument('--jobs', type=int, default=8)
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--wait-preprocessing-pid', type=int)
    args = parser.parse_args()
    os.environ['PATH'] = str(TOOLS)+os.pathsep+os.environ.get('PATH', '')
    samples = read(SAMPLES)
    metadata = {r['run_accession']: r for r in read(PROJECT / 'test/replication_26_09_15/config/samples-human.tsv')}
    if args.mode in {'preprocess', 'all'}:
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(preprocess, sample, metadata[sample['run']]) for sample in samples]
            states = [future.result() for future in as_completed(futures)]
        write(READS / 'result/preprocessing-counts.tsv', [{k: v for k, v in row.items() if k not in {'signature', 'temporary_files_removed'}} for row in sorted(states, key=lambda x: x['run'])])
        save_json(READS / 'result/preprocessing-complete.json', {'status': 'PASS', 'runs': 8, 'input': 'original_FASTQ_not_archived_processed_reads'})
    if args.mode in {'map', 'all'}:
        assert json.loads((REF / 'result/reference-complete.json').read_text())['status'] == 'PASS'
        if args.wait_preprocessing_pid is None:
            assert json.loads((READS / 'result/preprocessing-complete.json').read_text())['status'] == 'PASS'
        spec = importlib.util.spec_from_file_location('cascade_core', CORE_PATH)
        core = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(core)
        manifest_sha = sha(REF / 'result/index-manifest.tsv')
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = [pool.submit(await_and_map, sample, core, args.threads, manifest_sha, args.wait_preprocessing_pid)
                       if args.wait_preprocessing_pid is not None else pool.submit(map_sample, sample, core, args.threads, manifest_sha)
                       for sample in samples]
            rows = [row for future in as_completed(futures) for row in future.result()]
        assert json.loads((READS / 'result/preprocessing-complete.json').read_text())['status'] == 'PASS'
        columns = list(dict.fromkeys(k for row in rows for k in row))
        write(READS / 'result/cascade-accounting.tsv', sorted(rows, key=lambda x: (x['run'], x['stage'])), columns)
        save_json(READS / 'result/mapping-complete.json', {'status': 'PASS', 'runs': 8, 'stages': len(rows),
                  'all_accounting_conserved': all(row['conservation_ok'] for row in rows), 'genome_mask': False,
                  'policy_sha256': sha(POLICY), 'source_core_sha256': sha(CORE_PATH), 'raw_fastq_preprocessed_fresh': True})


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    main()
