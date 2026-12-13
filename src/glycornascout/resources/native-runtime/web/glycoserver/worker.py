"""Detached worker for one general Snakemake job."""
from __future__ import annotations

import os
import multiprocessing
import subprocess
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

import yaml
from .api import validate_files
from .store import JobStore
from .mouse_results import prepare_mouse_results
from .workflow import ARCHIVE, MOUSE_SNAKEFILE, SNAKEFILE, manifest, sha256
from .references import prepare as prepare_references, reference_keys
from .fastq_validation import inspect_fastq


def log_step(job_dir, message):
    """Append a timestamped preparation event visible in workflow.log."""
    timestamp = datetime.now().astimezone().isoformat(timespec='seconds')
    with (job_dir / 'workflow.log').open('a', encoding='utf-8') as log:
        log.write(f'[{timestamp}] {message}\n')


def workflow_failure(job_dir, mouse, exit_code):
    lines = (job_dir / 'workflow.log').read_text(errors='replace').splitlines()[-80:]
    reason = next((line.strip() for line in reversed(lines) if any(marker in line for marker in
                   ('ValueError:', 'RuntimeError:', 'FileNotFoundError:', 'Error in rule'))), '')
    if not reason or 'CalledProcessError' in reason:
        base = job_dir / ('analysis/mouse/logs' if mouse else 'analysis/mapping')
        stage_logs = list(base.rglob('*.log'))
        if stage_logs:
            latest = max(stage_logs, key=lambda path: path.stat().st_mtime)
            detail = next((line.strip() for line in reversed(latest.read_text(errors='replace').splitlines()[-20:])
                           if line.strip() and not line.startswith(('Time loading', 'Time searching'))), '')
            if detail:
                reason = f'{latest.stem}: {detail}'
    return f'Workflow exited with code {exit_code}: {reason or "inspect workflow.log and stage logs"}'


def prepare_queued_configuration(job, directory, store):
    from flask import Flask
    from .raw_references import defer_configuration
    from .workflow import make_config

    dispatch = job['dispatch']
    store.update(job['_id'], state='validating', validation_progress={'phase': 'configuration'})
    log_step(directory, 'Preparing analysis configuration')
    app = Flask(__name__)
    app.config.update(dispatch['selection'])
    with app.app_context():
        for filename, expected in dispatch['pins'].items():
            if sha256(Path(filename)) != expected:
                raise ValueError('The submitted workflow or reference selection changed before dispatch.')
        if not defer_configuration(directory, job['design'], dispatch['paths']):
            make_config(directory, job['design'], dispatch['paths'])


def execute(job_id, runtime, mongo_uri, mongo_db, *, store=None, job=None):
    if store is None:
        store = JobStore(mongo_uri, mongo_db)
    if job is None:
        job = store.get(job_id)
    if not job:
        raise ValueError('unknown job')
    job_dir = Path(runtime) / 'jobs' / job_id
    if job.get('dispatch', {}).get('kind') == 'analyze':
        try:
            prepare_queued_configuration(job, job_dir, store)
        except Exception as error:
            log_step(job_dir, f'Configuration preparation failed: {error}')
            (job_dir / 'worker-error.txt').write_text(traceback.format_exc())
            store.update(job_id, state='failed', failure_stage='configuration',
                         error='Could not prepare the selected inputs and reference. See the workflow log.')
            raise
    if job['design'].get('pipeline_id'):
        from .literature_worker import execute as execute_native
        return execute_native(job,job_dir,store)
    output = job_dir / 'analysis/result/candidates.tsv'
    mouse = job['design']['protocol'] == 'rna_enrichment'
    snakefile = MOUSE_SNAKEFILE if mouse else SNAKEFILE
    command = ['snakemake', '-s', str(snakefile), '--configfile', str(job_dir / 'config.yaml'),
               '--cores', str(int(os.environ.get('GLYCO_JOB_CORES', '32'))), '--rerun-incomplete', '--quiet', 'progress']
    phase = 'configuration'
    current_file = None
    try:
        log_step(job_dir, 'Loading job configuration started')
        cfg = yaml.safe_load((job_dir / 'config.yaml').read_text())
        paths = cfg['files']
        log_step(job_dir, 'Loading job configuration completed')
        phase = 'input_validation'
        store.update(job_id, state='validating', validation_progress=dict(completed=0, total=len(paths), phase='format'))
        log_step(job_dir, 'Input file and format checks started')
        # Validate each sequencing run separately so the status page can report progress.
        fmt = job['design']['input_format']
        meta = dict(job['input_files'])
        checked = 0
        def report_file(key, done):
            nonlocal checked, current_file
            current_file = key
            log_step(job_dir, f'Input file check {"completed" if done else "started"}: {key}')
            if done:
                checked += 1
            store.update(job_id, validation_progress=dict(completed=checked, total=len(paths),
                                                         phase='format', current_file=key))
        # FASTQ integrity and SHA-256 are checked together below, in one full
        # read of each input. Other formats and references keep their validators.
        validate_files(job['design'], paths, on_file=report_file, fastq_full=fmt != 'fastq')
        log_step(job_dir, 'Input file and format checks completed')
        current_file = None
        samples = job['design']['samples'] if fmt != 'count_table' else [None]
        if fmt == 'fastq':
            phase = 'full_fastq_validation'
            store.update(job_id, validation_progress=dict(completed=0, total=len(samples), phase=phase))
            log_step(job_dir, 'Full FASTQ integrity and checksum checks started')
            with ProcessPoolExecutor(max_workers=min(4, len(samples)),
                                     mp_context=multiprocessing.get_context('spawn')) as pool:
                futures = {}
                for sample in samples:
                    key = sample['file_key']
                    log_step(job_dir, f'Full FASTQ check started: {key}')
                    futures[pool.submit(inspect_fastq, paths[key], full=True,
                                        expected_sha256=meta.get(key, {}).get('sha256'))] = key
                for index, future in enumerate(as_completed(futures), 1):
                    key = futures[future]
                    current_file = key
                    try:
                        checked = future.result()
                    except Exception as error:
                        raise ValueError(f'{key}: full FASTQ validation failed: {error}') from error
                    meta[key] = dict(meta[key], sha256=checked['sha256'], validation='fully_verified',
                                     full_validation_seconds=checked['seconds'], reads=checked['reads'])
                    log_step(job_dir, f'Full FASTQ check completed: {key}; {checked["reads"]} reads')
                    store.update(job_id, input_files=meta, validation_progress=dict(
                        completed=index, total=len(samples), phase=phase, current_file=key))
            log_step(job_dir, 'Full FASTQ integrity and checksum checks completed')
            current_file = None
        for index, sample in enumerate(samples, 1):
            keys = [sample['file_key']] if sample else ['matrix']
            if fmt == 'bam': keys.append(sample['file_key'] + '_bai')
            if fmt == 'fastq':
                continue
            current_file = keys[0]
            log_step(job_dir, f'File checksum check started: {keys[0]}')
            store.update(job_id, validation_progress=dict(completed=index-1, total=len(job['design']['samples']) if sample else 1,
                                                         phase='format_and_checksum', current_file=keys[0]))
            for key in keys:
                meta[key] = dict(meta[key], sha256=sha256(paths[key]), validation='passed')
            log_step(job_dir, f'File checksum check completed: {keys[0]}')
            store.update(job_id, input_files=meta, validation_progress=dict(completed=index,
                         total=len(job['design']['samples']) if sample else 1, phase='format_and_checksum', current_file=keys[0]))
        job['input_files'] = meta
        if job['design'].get('reference_source') in {'catalog', 'custom'}:
            phase = 'reference_preparation'
            current_file = None
            log_step(job_dir, 'Reference preparation started')
            store.update(job_id, validation_progress=dict(completed=len(job['design']['samples']),
                         total=len(job['design']['samples']), phase='reference_preparation'))
            info = prepare_references(job_dir, job['design'], paths)
            for key in reference_keys(job['design']):
                meta[key] = dict(meta[key], sha256=sha256(paths[key]), validation='passed')
            if mouse and job['design'].get('reference_source') == 'custom':
                cfg['references']['ncrna_sha256'] = sha256(info['rna_fasta'])
                (job_dir / 'config.yaml').write_text(yaml.safe_dump(cfg, allow_unicode=True, sort_keys=False))
            from .review import configuration
            job['configuration'] = configuration(job['design'], meta, info['manifest'])
            (job_dir / 'configuration.json').write_text(__import__('json').dumps(job['configuration'], indent=2) + '\n')
            store.update(job_id, configuration=job['configuration'], input_files=meta)
            log_step(job_dir, 'Reference preparation completed')
        else:
            from .review import configuration
            job['configuration'] = configuration(job['design'], meta)
            (job_dir / 'configuration.json').write_text(__import__('json').dumps(job['configuration'], indent=2) + '\n')
            store.update(job_id, configuration=job['configuration'], input_files=meta)
        log_step(job_dir, 'Analysis manifest preparation started')
        manifest(job_dir, job)
        log_step(job_dir, 'Analysis manifest preparation completed')
        phase = 'workflow'
        current_file = None
        store.update(job_id, state='running', command=command)
        log_step(job_dir, 'Snakemake analysis started')
        with (job_dir / 'workflow.log').open('a', encoding='utf-8') as log:
            result = subprocess.run(command, cwd=snakefile.parent, stdout=log, stderr=subprocess.STDOUT,
                                    check=False, text=True)
        log_step(job_dir, f'Snakemake analysis exited with code {result.returncode}')
        if result.returncode:
            raise RuntimeError(workflow_failure(job_dir, mouse, result.returncode))
        phase = 'result_conversion'
        if mouse:
            output = prepare_mouse_results(job_dir, job['design'])
        if not output.is_file():
            raise RuntimeError('Workflow finished without candidates.tsv')
        manifest(job_dir, job, output)
        store.update(job_id, state='completed', candidate_sha256=sha256(output),
                     result_files={p.name:dict(bytes=p.stat().st_size,sha256=sha256(p)) for p in output.parent.iterdir() if p.is_file()},
                     candidate_rows=max(0, sum(1 for _ in output.open())-1))
    except Exception as error:
        log_step(job_dir, f'{phase} failed' + (f' ({current_file})' if current_file else '') + f': {error}')
        (job_dir / 'worker-error.txt').write_text(traceback.format_exc())
        detail = f'{phase}' + (f' ({current_file})' if current_file else '') + f': {error}'
        store.update(job_id, state='failed', failure_stage=phase, error=detail)
        raise


if __name__ == '__main__':
    execute(sys.argv[1], os.environ['GLYCO_RUNTIME'], os.environ['GLYCO_MONGO_URI'],
            os.environ['GLYCO_MONGO_DB'])
