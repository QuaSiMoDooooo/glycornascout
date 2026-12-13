#!/usr/bin/env python3
# Purpose: Reproduce all 14 MERR HRP-seq libraries from immutable paired FASTQs
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-28
import argparse
import csv
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import subprocess
import time
import fcntl
from functools import wraps
from concurrent.futures import ThreadPoolExecutor
from importlib.machinery import SourceFileLoader

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT.parents[1] / 'rawdata/newdata-ER-RNA/23-AcsBiochem-MERR-HRP-seq'
PRE = ROOT / 'main/01-preprocess'
ALIGN = ROOT / 'main/02-align-count'
REF = ROOT / 'reference'
BIN = Path('/mnt/raid/wutian/.conda/envs/glycorna/bin')
os.environ['PATH'] = str(BIN) + os.pathsep + os.environ['PATH']
if not (BIN / 'hisat2').exists():
    os.environ['PATH'] = '/mnt/raid/wutian/miniconda3/pkgs/hisat2-2.2.1-h503566f_8/bin' + os.pathsep + os.environ['PATH']
os.environ['LD_LIBRARY_PATH'] = str(BIN.parent / 'lib') + os.pathsep + os.environ.get('LD_LIBRARY_PATH','')
os.environ['OMP_NUM_THREADS'] = '1'
PARAMS = json.loads((ROOT / 'main/config/parameters.json').read_text())
SAMPLES = list(csv.DictReader((ROOT / 'main/config/samples.tsv').open(), delimiter=chr(9)))
DIRECT = SourceFileLoader('direct_io', str(ROOT / 'main/src/direct-io.py')).load_module()

def stage_lock(stage):
    def decorate(function):
        @wraps(function)
        def locked(item):
            key=item['run'] if isinstance(item,dict) else item
            with (ROOT/'logs'/f'{key}.{stage}.lock').open('a') as handle:
                fcntl.flock(handle.fileno(),fcntl.LOCK_EX)
                return function(item)
        return locked
    return decorate

def execute(cmd, log, stdout=None, env=None):
    logging.info('RUN %s', ' '.join(map(str, cmd)))
    with Path(log).open('a') as err:
        err.write(json.dumps(list(map(str, cmd))) + chr(10))
        err.flush()
        subprocess.run(list(map(str, cmd)), stdout=stdout or err, stderr=err, check=True,env=env)

def audit_sample(s):
    rows = []
    for mate, expected_md5, expected_size in zip([1, 2], s['fastq_md5'].split(';'), s['fastq_bytes'].split(';')):
        f = SOURCE / 'GSE227266/fastq' / (s['run'] + '_' + str(mate) + '.fastq.gz')
        digest = hashlib.md5()
        sha = hashlib.sha256()
        with f.open('rb') as handle:
            for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
                digest.update(block)
                sha.update(block)
        assert f.stat().st_size == int(expected_size), f'Size mismatch: {f}'
        assert digest.hexdigest() == expected_md5, f'MD5 mismatch: {f}'
        motif_count = 0
        with gzip.open(f, 'rt') as handle:
            for i in range(10000):
                assert handle.readline().startswith('@')
                seq = handle.readline().strip()
                assert handle.readline().startswith('+')
                qual = handle.readline().strip()
                assert len(seq) == len(qual) == 150
                motif_count += 'AGATCGGAAGAGC' in seq
        rows.append({'run': s['run'], 'mate': mate, 'bytes': f.stat().st_size, 'md5': digest.hexdigest(), 'sha256': sha.hexdigest(), 'md5_pass': True, 'adapter_in_first_10000': motif_count})
    return rows

def trim_sample(s):
    run = s['run']
    marker = PRE / 'result' / (run + '.trim.done.json')
    if marker.exists():
        return run
    raw = [SOURCE / 'GSE227266/fastq' / f'{run}_{i}.fastq.gz' for i in [1, 2]]
    out = [PRE / 'data' / f'{run}_{i}.trim.fastq.gz' for i in [1, 2]]
    fifos = [PRE / 'data' / f'{run}_{i}.pipe.fastq.gz' for i in [1,2]]
    for fifo in fifos:
        if fifo.exists():
            fifo.unlink()
        os.mkfifo(fifo)
    def consume(fifo,destination):
        with fifo.open('rb') as source:
            return DIRECT.copy_stream(source,destination,block_size=16*1024*1024)
    try:
        with ThreadPoolExecutor(2) as pool:
            futures=[pool.submit(consume,fifo,destination) for fifo,destination in zip(fifos,out)]
            cmd = ['cutadapt', '-j', '8', '-a', PARAMS['cutadapt']['adapter_r1'], '-A', PARAMS['cutadapt']['adapter_r2'], '-e', '0.1', '-O', '3', '--json', PRE / 'result' / (run + '.cutadapt.json'), '-o', fifos[0], '-p', fifos[1], *raw]
            execute(cmd, ROOT / 'logs' / (run + '.cutadapt.log'))
            for future in futures:
                future.result()
    finally:
        for fifo in fifos:
            fifo.unlink(missing_ok=True)
    marker.write_text(json.dumps({'run': run, 'completed': time.time(), 'outputs': list(map(str, out))}))
    return run

def build_reference(species):
    marker = REF / (species + '.index.done.json')
    if marker.exists():
        return
    fasta = 'GRCh38.primary_assembly.genome.fa' if species == 'human' else 'Rattus_norvegicus.Rnor_6.0.dna.toplevel.fa'
    gtf = 'gencode.v38.annotation.gtf' if species == 'human' else 'Rattus_norvegicus.Rnor_6.0.104.chr.gtf'
    for name in [fasta, gtf]:
        if not (REF / name).exists():
            partial=REF / (name+'.decompress-partial')
            with gzip.open(REF / (name + '.gz'),'rb') as source:
                DIRECT.copy_stream(source,partial,block_size=16*1024*1024)
            partial.replace(REF / name)
        validation=REF/(name+'.gz.validated.json')
        if validation.exists():
            expected=json.loads(validation.read_text())['decompressed_bytes']
            assert (REF/name).stat().st_size==expected, f'Incomplete decompressed reference: {name}'
    idx = REF / (species + '-hisat2')
    idx.mkdir(exist_ok=True)
    env=os.environ.copy()
    shim=ALIGN/'result/memory-index.so'
    if not shim.exists() and (ROOT/'main/src/memory-index.c').exists():
        with (ROOT/'logs/index-shim.lock').open('a') as handle:
            fcntl.flock(handle.fileno(),fcntl.LOCK_EX)
            if not shim.exists():
                partial=shim.with_suffix('.partial.so')
                execute(['gcc','-shared','-fPIC','-O2','-Wall','-Wextra','-o',partial,ROOT/'main/src/memory-index.c','-ldl','-lpthread'],ROOT/'logs/compile-memory-index.log')
                partial.replace(shim)
    if shim.exists():
        env['MERR_MEMORY_INDEX_PREFIX']=str(idx/'genome')
        # LD_PRELOAD splits spaces even in quoted absolute paths; inherited FD has no spaces.
        with shim.open('rb') as library, (ROOT/'logs'/(species+'.index.log')).open('a') as log:
            fd=library.fileno()
            env['LD_PRELOAD']=f'/proc/self/fd/{fd}'
            subprocess.run(['hisat2-build','-p','20',str(REF/fasta),str(idx/'genome')],env=env,pass_fds=(fd,),stdout=log,stderr=log,check=True)
    else:
        execute(['hisat2-build', '-p', '20', REF / fasta, idx / 'genome'], ROOT / 'logs' / (species + '.index.log'))
    assert all((idx / f'genome.{i}.ht2').stat().st_size > 0 for i in range(1, 9))
    marker.write_text(json.dumps({'species': species, 'genome': fasta, 'annotation': gtf, 'completed': time.time()}))

@stage_lock('align')
def align_sample(s):
    run = s['run']
    bam = ALIGN / 'data' / (run + '.name.bam')
    marker = ALIGN / 'result' / (run + '.align.done.json')
    if marker.exists():
        return run
    species = 'rat' if s['cohort'] == 'rat_small' else 'human'
    # HISAT2's Perl wrapper splits whitespace in option paths internally.
    # Relative paths from the exact workspace avoid changing any scientific option.
    index=os.environ.get('MERR_'+species.upper()+'_INDEX',str(Path('reference') / (species+'-hisat2')/'genome'))
    cmd = ['hisat2', '-p', '20', '-x', index, '-1', Path('main/01-preprocess/data') / (run + '_1.trim.fastq.gz'), '-2', Path('main/01-preprocess/data') / (run + '_2.trim.fastq.gz')]
    with (ROOT / 'logs' / (run + '.hisat2.log')).open('w') as hlog, (ROOT / 'logs' / (run + '.sort.log')).open('w') as slog:
        hlog.write(json.dumps(list(map(str, cmd))) + chr(10)); hlog.flush()
        align = subprocess.Popen(list(map(str, cmd)), stdout=subprocess.PIPE, stderr=subprocess.PIPE,cwd=ROOT)
        def record_alignment_log():
            warnings={}
            for raw_line in iter(align.stderr.readline,b''):
                line=raw_line.decode(errors='replace')
                if line.startswith('Warning: skipping mate'):
                    category='too_short' if 'characters long' in line else 'seed_mismatches'
                    warnings[category]=warnings.get(category,0)+1
                    if warnings[category]<=5:
                        hlog.write(line)
                else:
                    hlog.write(line)
            hlog.write('Operational repeated-warning totals: '+json.dumps(warnings)+chr(10))
            hlog.flush()
        log_pool=ThreadPoolExecutor(1)
        log_future=log_pool.submit(record_alignment_log)
        sort = subprocess.Popen(['samtools', 'sort', '-n', '-@', '2', '-m', '16G', '-T', str(ALIGN / 'data' / (run + '.sorttmp')), '-O', 'BAM', '-o', '-', '-'], stdin=align.stdout, stdout=subprocess.PIPE, stderr=slog)
        align.stdout.close()
        DIRECT.copy_stream(sort.stdout,bam,block_size=16*1024*1024)
        sort.stdout.close()
        sort_code = sort.wait()
        align_code = align.wait()
        log_future.result()
        log_pool.shutdown()
        assert align_code == sort_code == 0, f'Alignment failed: {run}, hisat2={align_code}, sort={sort_code}'
    execute(['samtools', 'quickcheck', '-v', bam], ROOT / 'logs' / (run + '.sort.log'))
    with (ALIGN / 'result' / (run + '.flagstat.txt')).open('w') as out:
        execute(['samtools', 'flagstat', '-@', '2', bam], ROOT / 'logs' / (run + '.sort.log'), out)
    marker.write_text(json.dumps({'run': run, 'bam': str(bam), 'completed': time.time()}))
    return run

@stage_lock('count')
def count_sample(s):
    run = s['run']
    marker = ALIGN / 'result' / (run + '.count.done.json')
    if marker.exists():
        return run
    assert (ALIGN/'result'/(run+'.align.done.json')).exists(), f'Alignment checkpoint is incomplete: {run}'
    gtf = 'Rattus_norvegicus.Rnor_6.0.104.chr.gtf' if s['cohort'] == 'rat_small' else 'gencode.v38.annotation.gtf'
    output = ALIGN / 'result' / (run + '.counts.tsv')
    temp = output.with_suffix('.partial')
    with temp.open('w') as out:
        execute(['python', ALIGN/'script/htseq-safe-quality.py', '-s', 'no', '-r', 'name', '-f', 'bam', '-m', 'union', '-t', 'exon', '-i', 'gene_id', '-a', '10', '--nonunique', 'none', ALIGN / 'data' / (run + '.name.bam'), REF / gtf], ROOT / 'logs' / (run + '.htseq.log'), out)
    assert temp.stat().st_size > 10000
    temp.replace(output)
    marker.write_text(json.dumps({'run': run, 'counts': str(output), 'completed': time.time()}))
    return run

def qc():
    dest = PRE / 'result/fastqc'
    dest.mkdir(exist_ok=True)
    raw = [SOURCE / 'GSE227266/fastq' / f'{s["run"]}_{i}.fastq.gz' for s in SAMPLES for i in [1, 2]]
    trimmed = [PRE / 'data' / f'{s["run"]}_{i}.trim.fastq.gz' for s in SAMPLES for i in [1, 2]]
    execute(['fastqc', '-t', '12', '--memory', '512', '-o', dest, *raw, *trimmed], ROOT / 'logs/fastqc.log')
    execute(['multiqc', '-f', '--fullnames', '-m','fastqc', '-o', PRE / 'result/multiqc', dest], ROOT / 'logs/multiqc.log')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['audit', 'trim', 'reference', 'align', 'count', 'qc', 'all'])
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s')
    if args.stage in ['audit', 'all']:
        with ThreadPoolExecutor(args.workers) as pool:
            rows = [row for result in pool.map(audit_sample, SAMPLES) for row in result]
        with (PRE / 'result/input-audit.tsv').open('w') as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter=chr(9), lineterminator=chr(10)); writer.writeheader(); writer.writerows(rows)
    for stage, fun in [('trim', trim_sample), ('reference', build_reference), ('align', align_sample), ('count', count_sample)]:
        if args.stage in [stage, 'all']:
            items = ['human', 'rat'] if stage == 'reference' else SAMPLES
            with ThreadPoolExecutor(args.workers if stage != 'reference' else 2) as pool:
                for result in pool.map(fun, items): logging.info('COMPLETE %s %s', stage, result)
    if args.stage in ['qc', 'all']:
        qc()

if __name__ == '__main__':
    main()
