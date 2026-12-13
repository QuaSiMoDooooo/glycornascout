"""Run an isolated published workflow with complete FASTQ and pairing validation."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import tempfile
import traceback
from itertools import zip_longest
from pathlib import Path

import yaml

from . import group_runtime
from .fastq_validation import inspect_fastq
from .literature_results import convert
from .workflow import PIPELINE, manifest, sha256


RPAL_CPUP = Path('bin/rpal-cpup-source/cpup')
RPAL_CPUP_SHA256 = '6011886caf36559b5f131cc27d01c41d02cdea0df338c2f135b73cbd7513aff7'


def prepare_rpal_cpup(directory, config):
    """Stage the verified executable at the path consumed by the saved rPAL template."""
    source = PIPELINE / RPAL_CPUP
    project = Path(config['project_root']).resolve()
    if project not in (directory.resolve(), PIPELINE.resolve()):
        raise ValueError('The rPAL workflow has an unexpected runtime root.')
    executable = project / RPAL_CPUP
    if project != PIPELINE.resolve():
        if not executable.parent.resolve().is_relative_to(project):
            raise ValueError('The rPAL dependency path leaves the task directory.')
        payload = source.read_bytes()
        if hashlib.sha256(payload).hexdigest() != RPAL_CPUP_SHA256:
            raise ValueError('The registered rPAL cpup executable checksum changed.')
        executable.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=executable.parent, delete=False) as stream:
            temporary = Path(stream.name)
            try:
                stream.write(payload)
                stream.flush()
                temporary.chmod(0o700)
                temporary.replace(executable)
            finally:
                temporary.unlink(missing_ok=True)
    elif sha256(executable) != RPAL_CPUP_SHA256:
        raise ValueError('The registered rPAL cpup executable checksum changed.')
    probe = subprocess.run([str(executable)], input=b'', capture_output=True, timeout=10, check=True)
    if probe.stdout != b'chr\tpos\tref_base\n':
        raise ValueError('The rPAL cpup executable returned an unexpected output header.')
    return source, executable


def read_names(paths):
    for path in paths:
        opener=gzip.open if str(path).endswith('.gz') else open
        with opener(path,'rt') as handle:
            while header:=handle.readline():
                name=header.split()[0].removeprefix('@')
                yield name.removesuffix('/1').removesuffix('/2')
                handle.readline();handle.readline();handle.readline()


def check_pairs(design,paths):
    for sample in design['samples']:
        if sample['read2_keys']:
            left=read_names([paths[k] for k in sample['read1_keys']]);right=read_names([paths[k] for k in sample['read2_keys']])
            for index,(a,b) in enumerate(zip_longest(left,right),1):
                if a is None or b is None or a!=b:
                    raise ValueError(f"{sample['sample_id']}: R1/R2 read names or counts differ at record {index}")


def execute(job, directory, store):
    from .worker import log_step
    directory=Path(directory);phase='configuration'
    try:
        cfg=yaml.safe_load((directory/'config.yaml').read_text());meta=job['input_files']
        quick=(job['design'].get('sample_source')=='literature-validation' and
               job['design'].get('example_mode','quick-demo')=='quick-demo')
        if cfg.get('raw_reference_pending'):
            phase='reference_source_compilation'
            store.update(job['_id'],state='validating',validation_progress=dict(phase=phase))
            log_step(directory,'Compile native reference files from uploaded original database sources')
            from .raw_references import finish_configuration
            finish_configuration(directory,cfg,meta.get('reference_bundle',{}).get('sha256'))
            cfg=yaml.safe_load((directory/'config.yaml').read_text())
            log_step(directory,'Original database reference compilation completed')
        if job['design'].get('pipeline_id') == 'rpal' and not quick:
            phase = 'workflow_dependencies'
            source, executable = prepare_rpal_cpup(directory, cfg)
            log_step(directory, f'rPAL cpup verified: {source} -> {executable} (SHA-256 {RPAL_CPUP_SHA256})')
            phase = 'configuration'
        paths=cfg['files']
        from .task_reference_sources import consumer
        bound=consumer(directory,cfg)
        fast_paths={key:path for key,path in paths.items() if key!='reference_bundle'}
        if (job['design'].get('reference_source') != 'custom' and
                job['design'].get('example_mode') != 'de-novo'):
            phase='prepared_reference_annotation_validation'
            store.update(job['_id'],state='validating',validation_progress=dict(phase=phase))
            from .reference_contracts import prepared_sources
            # Preparation validates all source-library IDs, not just sample hits.
            if bound is not None:bound.sources(job['design'])
            else:prepared_sources(job['design']['pipeline_id'], job['design']['species'])
        if job['design'].get('reference_source')=='custom':
            phase='custom_reference_validation'
            from .reference_uploads import stage_bundle
            expected=meta.get('reference_bundle',{}).get('sha256')
            conversion_path = next((path for path in [directory/'original-file-conversion/complete.json', directory/'raw-reference-conversion/complete.json',
                directory/'reference-input-conversion/complete.json'] if path.is_file()),
                directory/'reference-input-conversion/complete.json')
            conversion = json.loads(conversion_path.read_text()) if conversion_path.is_file() else None
            original = conversion.get('input_path', paths['reference_bundle']) if conversion else paths['reference_bundle']
            if expected and sha256(original)!=expected:
                raise ValueError('Reference ZIP checksum changed after upload')
            if conversion and sha256(paths['reference_bundle']) != conversion['output_sha256']:
                raise ValueError('Expanded reference ZIP changed after source conversion')
            reference,report=(bound.stage_upload(job['design']) if bound is not None else
                              stage_bundle(directory,job['design'],paths['reference_bundle']))
            phase='custom_reference_build'
            store.update(job['_id'],state='validating',validation_progress=dict(phase=phase))
            log_step(directory,'Build reference indexes from uploaded source files')
            from .reference_builders import build_reference
            report=build_reference(reference,report['manifest'],cfg,int(os.environ.get('GLYCO_JOB_CORES','32')))
            store.update(job['_id'],reference_build=report)
        if (job['design'].get('sample_source')=='literature-validation' and
                job['design'].get('example_mode')=='de-novo'):
            phase='example_reference_build'
            store.update(job['_id'],state='validating',validation_progress=dict(phase=phase))
            from .literature_examples import stage_example_reference
            reference,profile=(bound.stage_example(job['design']) if bound is not None else
                               stage_example_reference(directory,job['design']))
            from .reference_builders import build_reference
            log_step(directory,'Build reference indexes from Prepared reference source files')
            report=build_reference(reference,profile,cfg,int(os.environ.get('GLYCO_JOB_CORES','32')))
            store.update(job['_id'],reference_build=report)
        phase='precomputed_validation' if quick else 'full_fastq_validation'
        store.update(job['_id'],state='validating',validation_progress=dict(
            phase=phase,completed=0,total=0 if quick else len(fast_paths)))
        for i,(key,path) in enumerate(({} if quick else fast_paths).items(),1):
            log_step(directory,f'Complete FASTQ verification: {key}')
            result=inspect_fastq(path,full=True,expected_sha256=meta[key].get('sha256'))
            meta[key].update(result)
            store.update(job['_id'],input_files=meta,validation_progress=dict(completed=i,total=len(fast_paths),phase=phase,current_file=key))
        phase='paired_read_validation'
        if not quick:
            store.update(job['_id'],validation_progress=dict(phase=phase))
            check_pairs(job['design'],fast_paths)
        phase='workflow'
        grouped = group_runtime.requires_fanout(job['design'])
        command=[str(Path(cfg['environment_prefix'])/'bin/snakemake'),'-s',str(directory/'native-template/main/Snakefile'),
                 '--configfile',str(directory/'config.yaml'),'--cores',os.environ.get('GLYCO_JOB_CORES','32'),
                 '--resources','mem_mb=128000','--rerun-incomplete','--quiet','progress']
        if quick:
            from .literature_examples import stage_quick_demo
            provenance=(bound.stage_quick_demo(job['design']) if bound is not None else
                        stage_quick_demo(directory,job['design']))
            command=['quick-demo','reuse-validated-cohort-results']
            for key in fast_paths:meta[key]['validation']='provided_for_download; analysis_reuses_validated_quantification'
            store.update(job['_id'],precomputed_inputs=provenance)
        from .literature import configuration
        job['input_files']=meta
        if bound is not None:
            # Preserve the exact method/reference selection saved at submission.
            job['configuration']=dict(job['configuration'],input_files=meta,
                reference_source_binding=cfg['web_source_binding'], reference_source_runtime=cfg['web_source_runtime'])
        else:job['configuration']=configuration(job['design'],meta)
        (directory/'configuration.json').write_text(json.dumps(job['configuration'],indent=2)+'\n')
        store.update(job['_id'],configuration=job['configuration'],input_files=meta)
        manifest(directory,job)
        store.update(job['_id'],state='running',command=command)
        if quick:
            log_step(directory,'Quick demo: loaded validated preprocessing and alignment outputs')
            log_step(directory,'Quick demo: loaded validated cohort statistics and candidate inputs')
        elif grouped:
            phase='workflow_group'
            log_step(directory,'Native literature groups will run independently from the root task snapshot')
            def convert_group(job_directory, group_design, native, output):
                if bound is not None:
                    return bound.convert(group_design,native=native,output=output,finalize=False)
                return convert(job_directory,group_design,native=native,output=output,finalize=False)
            def finish_groups(native, complete_design):
                if bound is not None:
                    return bound.finish(directory,native,complete_design)
                from .literature_results import finish
                return finish(directory,native,complete_design)
            output=group_runtime.execute(
                directory,job['design'],job['_id'],store,
                converter=convert_group,finisher=finish_groups,logger=log_step,
            )
        else:
            log_step(directory,'Native literature workflow started from FASTQ')
            environment=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
            environment['PATH']=str(Path(cfg['environment_prefix'])/'bin')+os.pathsep+environment.get('PATH','')
            with (directory/'workflow.log').open('a') as log:
                result=subprocess.run(command,cwd=directory,stdout=log,stderr=subprocess.STDOUT,check=False,env=environment)
            if result.returncode:raise RuntimeError(f'Native workflow exited with {result.returncode}; inspect workflow.log and native stage logs')
        if not grouped:
            phase='result_conversion'
            output=bound.convert(job['design']) if bound is not None else convert(directory,job['design'])
        if job['design']['pipeline_id'] == 'cell21':
            phase = 'site_statistics'
            from .cell21_statistics import publish
            log_step(directory, 'Test RT-stop enrichment within each group')
            publish(directory, job['design'], rscript=Path(cfg['environment_prefix'])/'bin/Rscript')
        from .result_alignment import save as save_alignment
        try:
            save_alignment(directory, job['design'])
        except (OSError, ValueError, TypeError) as error:
            log_step(directory, f'Alignment summary unavailable: {type(error).__name__}')
        import sqlite3
        from .screening_overview import publish as publish_screening
        try:
            publish_screening(directory, job['design'])
        except (OSError, ValueError, TypeError, KeyError, sqlite3.Error) as error:
            log_step(directory, f'Screening overview unavailable: {type(error).__name__}')
        manifest(directory,job,output)
        store.update(job['_id'],state='completed',candidate_sha256=sha256(output),
                     candidate_rows=sum(1 for _ in output.open())-1,
                     result_files={p.name:dict(bytes=p.stat().st_size,sha256=sha256(p)) for p in output.parent.iterdir() if p.is_file()})
    except Exception as error:
        log_step(directory,f'{phase}: {error}')
        (directory/'worker-error.txt').write_text(traceback.format_exc())
        store.update(job['_id'],state='failed',failure_stage=phase,error=f'{phase}: {error}')
        raise
