"""Stage verified outputs for quick demos and expose alignment progress."""
from __future__ import annotations

import json
from pathlib import Path


def cache_directory(pid):
    from .literature import VALIDATION, STUDIES, root
    from .reproducibility import example_cache
    root(pid)
    if pid=='cell24':
        from .cell24_cache import validated_cache
        return validated_cache()
    return example_cache(pid) or VALIDATION/'main/03-execution/result/full-sample-validation'/STUDIES[pid]


def sample_cache_directory(pid, sample):
    base=cache_directory(pid)
    folder=base/'samples'/sample
    if pid=='cell24':
        from .cell24_cache import SAMPLES
        if sample not in SAMPLES:
            raise ValueError('Cell24 demo sample is outside the accepted PMN pair')
        # The accepted pair reuses these exact original full-FASTQ counts.
        resolved=(folder/'quantification.json').resolve().parent
        for name in ('counts.tsv','sequence-annotations.tsv'):
            if (folder/name).resolve().parent!=resolved:
                raise ValueError('Cell24 sample artifacts do not share one validation source')
        return resolved
    return folder


def locked_parameters(pid):
    from .literature import PARAMETERS
    # Quick demos present the completed cohort, including its original thresholds.
    return list(PARAMETERS[pid])


def cache_samples(design):
    from .literature import selected_rows, STUDIES, settings
    pid=design['pipeline_id'];base=cache_directory(pid)
    report=json.loads((base/'cohort/complete.json').read_text())
    if report.get('status')!='completed' or report.get('study')!=STUDIES[pid]:
        raise ValueError('Validated quantification is not complete for this workflow')
    result={}
    rows={r['sample']:r for r in selected_rows(pid,design['species'])}
    for sample in design['samples']:
        row=rows[sample['template_role']]
        folder=sample_cache_directory(pid,sample['sample_id'])
        quant=json.loads((folder/'quantification.json').read_text())
        prep=json.loads((folder/'preprocess.json').read_text())
        from .reproducibility import example_cache, VERSION
        repaired=example_cache(pid)
        reference_matches=quant.get('reference')==settings(pid)['references'][design['species']]
        if repaired:
            cfg=json.loads((base/'config/effective.json').read_text())
            reference_matches=(cfg.get('reproducibility',{}).get('version')==VERSION and
                               quant.get('reference')==cfg['references'][design['species']])
        if (quant.get('stage')!='quantification_complete' or quant.get('species')!=design['species'] or
            not reference_matches):
            raise ValueError('Cached quantification does not match the selected species/reference')
        # The full-sample acceptance run must use exactly the files now offered for download.
        expected=[str(Path(p).resolve()) for field in ('fastq1','fastq2') for p in row[field].split(';') if p]
        actual=[str(Path(p).resolve()) for p in prep.get('input_paths',[])]
        import os
        if len(actual)!=len(expected) or not all(os.path.samefile(a,b) for a,b in zip(actual,expected)):
            raise ValueError('Cached quantification input files do not match the validated example')
        if not (folder/'counts.tsv').is_file():
            raise ValueError('Missing validated counts for '+sample['sample_id'])
        result[sample['sample_id']]=folder
    return result


def stage_quantification(directory,design):
    from .workflow import sha256
    directory=Path(directory);destination=directory/'analysis/native/samples'
    destination.mkdir(parents=True,exist_ok=True)
    provenance={}
    for name,source in cache_samples(design).items():
        # Native cohort helpers may append per-sample command logs. Keep directories
        # and logs local so reusing large BAM/count files never writes into validation.
        sample_destination=destination/name
        sample_destination.mkdir()
        for original in sorted(source.rglob('*')):
            target=sample_destination/original.relative_to(source)
            if original.is_dir():target.mkdir(parents=True,exist_ok=True)
            elif original.is_file():
                target.parent.mkdir(parents=True,exist_ok=True)
                if original.name.endswith('.log'):
                    target.write_bytes(original.read_bytes())
                else:target.symlink_to(original.resolve())
        provenance[name]=dict(source=str(source),quantification_sha256=sha256(source/'quantification.json'),
                              counts_sha256=sha256(source/'counts.tsv'))
    (directory/'precomputed-inputs.json').write_text(json.dumps(provenance,indent=2)+'\n')
    return provenance


def stage_quick_demo(directory,design):
    """Link complete validated outputs into an isolated web job for presentation."""
    from .literature import STUDIES
    from .workflow import sha256
    directory=Path(directory);base=cache_directory(design['pipeline_id'])
    samples=cache_samples(design);native=directory/'analysis/native'
    provenance={}
    for sample_id,source in samples.items():
        target=native/'samples'/sample_id;target.mkdir(parents=True,exist_ok=True)
        for name in ('preprocess.json','quantification.json','counts.tsv','sequence-annotations.tsv'):
            original=source/name
            if original.is_file():
                (target/name).symlink_to(original.resolve())
        provenance[sample_id]=dict(
            source=str(source),
            quantification_sha256=sha256(source/'quantification.json'),
            counts_sha256=sha256(source/'counts.tsv'),
            preprocess_sha256=sha256(source/'preprocess.json'))
        if (source/'sequence-annotations.tsv').is_file():
            provenance[sample_id]['annotations_sha256']=sha256(source/'sequence-annotations.tsv')
    report=json.loads((base/'cohort/complete.json').read_text())
    if report.get('status')!='completed' or report.get('study')!=STUDIES[design['pipeline_id']]:
        raise ValueError('Validated cohort output is not complete for this workflow')
    cohort=native/'cohort'
    cohort.mkdir(parents=True,exist_ok=True)
    for original in sorted((base/'cohort').rglob('*')):
        relative=original.relative_to(base/'cohort');target=cohort/relative
        if original.is_dir():target.mkdir(parents=True,exist_ok=True)
        elif original.is_file():
            target.parent.mkdir(parents=True,exist_ok=True)
            if original.name.endswith('.log'):
                target.write_bytes(original.read_bytes())
            else:
                target.symlink_to(original.resolve())
    config=native/'config';config.mkdir(parents=True,exist_ok=True)
    for name in ('effective.json',):
        source=base/'config'/name
        if design['pipeline_id']=='cell24':source=base/'config.json'
        if source.is_file():(config/name).symlink_to(source.resolve())
    provenance['_cohort']=dict(source=str(base/'cohort'),complete_sha256=sha256(base/'cohort/complete.json'))
    (directory/'precomputed-inputs.json').write_text(json.dumps(provenance,indent=2)+'\n')
    return provenance


def stage_example_reference(directory, design):
    """Materialize exactly the source files distributed in Prepared reference."""
    import shutil
    from .reference_contracts import prepared_sources, source_manifest
    from .workflow import sha256
    directory=Path(directory)
    profile=source_manifest(design['pipeline_id'],design['species'])
    reference=directory/'example-reference'/profile['reference_root']
    reference.mkdir(parents=True,exist_ok=True)
    sources=prepared_sources(design['pipeline_id'],design['species'])
    inventory={}
    for item in profile['files']:
        source=sources[item['role']];target=reference/item['path']
        digest=sha256(source)
        if target.exists():
            if target.is_symlink() or sha256(target)!=digest:
                raise ValueError('Example reference source changed: '+item['role'])
        else:
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source,target)
        inventory[item['role']]=dict(path=item['path'],source=str(source),sha256=digest)
    (reference.parent/'web-reference.json').write_text(json.dumps(profile,indent=2)+'\n')
    (reference.parent/'source-provenance.json').write_text(json.dumps(inventory,indent=2)+'\n')
    return reference,profile


def _progress_report(path):
    try:
        report=json.loads(path.read_text())
    except (OSError,json.JSONDecodeError):
        return {}
    return report if isinstance(report,dict) else {}


def mapping_progress(directory,design):
    """Show actual alignment completion, including reuse of validated examples."""
    result=[]
    for sample in design['samples']:
        path=Path(directory)/'analysis/native/samples'/sample['sample_id']/'quantification.json'
        report=_progress_report(path)
        completed=report.get('stage')=='quantification_complete'
        reused=design.get('sample_source')=='literature-validation' and design.get('example_mode','quick-demo')=='quick-demo'
        qc=report.get('qc',{})
        result.append(dict(run=sample['sample_id'],stage='Alignment',
            input_reads=qc.get('input_reads',qc.get('n_processed')),
            unaligned_reads=qc.get('unaligned_reads'),
            status=('Reused validated result' if reused else 'Completed') if completed else 'Pending'))
    return result


def workflow_progress(directory, design, state):
    """Expose completed artifacts, without timed simulations of cached execution."""
    directory=Path(directory);native=directory/'analysis/native'
    quick=(design.get('sample_source')=='literature-validation' and
           design.get('example_mode','quick-demo')=='quick-demo')
    samples=[native/'samples'/sample['sample_id'] for sample in design['samples']]
    reports=[_progress_report(sample/'preprocess.json') for sample in samples]
    prep=bool(samples) and all(report.get('sample')==sample.name and isinstance(report.get('files'),list) and report['files']
                             for sample,report in zip(samples,reports))
    aligned=bool(samples) and all(_progress_report(sample/'quantification.json').get('stage')=='quantification_complete'
                                 for sample in samples)
    cohort=_progress_report(native/'cohort/complete.json').get('status')=='completed'
    built=quick and aligned
    for folder,filename in (('example-reference','web-reference.json'),('custom-reference','validated-reference.json')):
        target=directory/folder
        profile=_progress_report(target/filename)
        if folder=='custom-reference':profile=profile.get('manifest',{})
        root=profile.get('reference_root')
        if isinstance(root,str) and root:
            reference=(target/root).resolve()
            if reference.is_relative_to(target.resolve()):
                built=built or _progress_report(reference/'built/build-report.json').get('status')=='completed'
    # The existing native prepared reference path is already built for own-data jobs.
    built=built or (not quick and design.get('sample_source')!='literature-validation' and design.get('reference_source')!='custom')
    validated=state in {'running','completed'} or prep
    stages=[('Input validation',validated),('Reference preparation',built),
            ('Preprocessing',prep),('Alignment',aligned),('Identification and annotation',cohort),
            ('Results',state=='completed')]
    return [dict(stage=name,status=('Reused validated result' if quick and name!='Results' else 'Completed') if done
                 else 'Failed' if state=='failed' else 'Pending') for name,done in stages]
