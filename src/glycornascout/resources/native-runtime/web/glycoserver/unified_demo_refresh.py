# Purpose: Publish bound Quick demos from stable immutable generations without relocating sealed task paths
# Created: 2026-11-08
# Creator: Quasimodo
# Last modified: 2026-12-06
"""The caller supplies the selected unified entry; historical caches are never consulted."""
from __future__ import annotations

import copy
import fcntl
import hashlib
import json
from pathlib import Path
import re
import uuid

import yaml

from . import literature_worker, task_reference_sources
from .workflow import sha256
from .result_locations import resolve_directory
from .workflow_identity import demo_job_id, generation_source_id, workflow_name

VERSION = 'unified-bound-demo-generations-v2'
RESULTS = ('candidates.tsv', 'evidence.tsv', 'candidate-annotations.json',
           'rna-distribution.json', 'result-source-contract.json', 'native-results.tar.gz')
RESULT_PUBLISHERS = {'literature_worker.py', 'task_reference_sources.py', 'literature_results.py',
                     'result_distributions.py', 'workflow.py'}
CELL21_STATISTICS = ('cell21_statistics.py', 'cell21-site-statistics.R')


def synchronize(runtime, store):
    """Publish all examples for the activated registry before serving them."""
    from .literature import STUDIES
    from .workflow_selection import current_entry, for_submission

    entry = current_entry()
    if entry is None:
        return
    for pipeline_id in STUDIES:
        selected = entry.entry(pipeline_id)
        design = entry.template(pipeline_id, selected['example']['species'], example=True)
        job_id = demo_job_id(pipeline_id)
        try:
            # Surface's sealed Quick demo keeps its original parameter receipt.
            runner = entry if pipeline_id == 'surface' else for_submission(design)
            refresh(store.get(job_id), design, runtime, store, runner)
        except (ValueError, OSError, RuntimeError, KeyError) as error:
            raise RuntimeError(f'Could not synchronize the {pipeline_id} Quick demo: {error}') from error


def canonical_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def revision(entry, design):
    """Include the executed example, selected sources and actual result publishers."""
    design = copy.deepcopy(design)
    design['analysis_parameters'] = entry.effective(design)
    entry.validate(design)
    if (design.get('sample_source') != 'literature-validation'
            or design.get('example_mode') != 'quick-demo'
            or design.get('reference_source') == 'custom'):
        raise ValueError('Permanent unified demos require the frozen Prepared Quick demo')
    selected = entry.entry(design['pipeline_id'])
    if not selected['example']['native_complete']:
        raise ValueError('The selected native example is not complete')
    configuration = entry.configuration(design)
    if not configuration.get('reference_snapshot'):
        raise ValueError('A unified demo must identify its reference snapshot')
    implementations = {str(Path(__file__)): sha256(__file__)}
    publishers = ('literature_worker.py', 'task_reference_sources.py', 'literature_results.py',
                  'result_annotations.py', 'result_distributions.py', 'workflow.py',
                  'result_locations.py', 'api.py')
    if design['pipeline_id'] == 'cell21':
        publishers += CELL21_STATISTICS
    elif design['pipeline_id'] == 'scoops':
        publishers += ('replicate_runtime.py', 'result_groups.py')
    for name in publishers:
        path = Path(__file__).with_name(name)
        implementations[str(path)] = sha256(path)
    return dict(version=VERSION, pipeline_id=design['pipeline_id'],
                reference_snapshot=configuration['reference_snapshot'],
                reference_revision=configuration.get('reference_revision'),
                reference_manifest_sha256=configuration['reference_manifest_sha256'],
                pipeline_sha256=configuration['pipeline_sha256'], design_sha256=canonical_sha(design),
                native_example=selected['example'], publisher_sha256=implementations)


def _current_revision(saved, expected):
    """Refresh for template or scientific publisher changes, independent of view updates."""
    if not _same_template(saved, expected):
        return False

    scoped = {'cell21': CELL21_STATISTICS, 'scoops': ('replicate_runtime.py', 'result_groups.py')}
    names = RESULT_PUBLISHERS | set(scoped.get(expected.get('pipeline_id'), ()))

    def publishers(revision):
        return {Path(path).name: digest for path, digest in revision.get('publisher_sha256', {}).items()
                if Path(path).name in names}

    return publishers(saved) == publishers(expected)


def _same_template(saved, expected):
    return isinstance(saved, dict) and all(
        saved.get(key) == value for key, value in expected.items() if key != 'publisher_sha256')


def _verified_overlay(binding_path, expected_sha, artifacts):
    """Verify the original execution receipt and the separately validated Web projection."""
    binding = json.loads(binding_path.read_text())
    overlay = binding.pop('result_overlay', None)
    if overlay is None:
        return False
    original_sha = hashlib.sha256((json.dumps(binding, indent=2)+'\n').encode()).hexdigest()
    required = set(RESULTS) - {'result-source-contract.json'}
    if (not isinstance(overlay, dict) or overlay.get('mode') != 'validated_precomputed_web_result'
            or original_sha != expected_sha
            or set(overlay.get('files', {})) != required
            or any(digest != artifacts.get('analysis/result/'+name)
                   for name, digest in overlay['files'].items())):
        raise ValueError('Validated demo projection differs from its original execution or saved artifacts')
    return True


def ready(directory, job, expected):
    """Read the saved generation without rewriting any content or binding pointer."""
    directory = Path(directory).resolve()
    report = json.loads((directory/'demo-generation.json').read_text())
    if (report.get('state') != 'ready' or report.get('job_id') != generation_source_id(job)
            or report.get('directory') != str(directory) or report.get('revision') != expected
            or job.get('example_revision') != expected
            or job.get('demo_generation') != str(directory)):
        raise ValueError('Permanent demo generation identity differs from its saved task')
    config = yaml.safe_load((directory/'config.yaml').read_text())
    saved = json.loads((directory/'configuration.json').read_text())
    if (saved != job.get('configuration') or saved.get('pipeline_sha256') != expected['pipeline_sha256']
            or saved.get('reference_source_binding') != config.get('web_source_binding')
            or saved.get('reference_source_runtime') != config.get('web_source_runtime')):
        raise ValueError('Permanent demo database configuration differs from its saved generation')
    if config.get('web_design') != job['design'] or task_reference_sources.consumer(directory, config) is None:
        raise ValueError('Permanent demo lacks its exact saved source runtime')
    for key in ('web_source_binding', 'web_example_results'):
        pointer = config.get(key, {})
        name = {'web_source_binding': 'reference-source-binding.json',
                'web_example_results': 'example-result-binding.json'}[key]
        if pointer.get('path') != name:
            raise ValueError('Permanent demo source/example binding changed')
        path = directory/name
        if sha256(path) != pointer.get('sha256') and not (
                key == 'web_example_results' and _verified_overlay(path, pointer.get('sha256'), report['artifacts'])):
            raise ValueError('Permanent demo source/example binding changed')
    required = {'config.yaml', 'configuration.json', 'manifest.json',
                'reference-source-binding.json', 'example-result-binding.json',
                *('analysis/result/'+name for name in RESULTS)}
    if set(report.get('artifacts', {})) != required:
        raise ValueError('Permanent demo generation has an incomplete result contract')
    for name, expected_sha in report['artifacts'].items():
        path = directory/name
        if path.is_symlink() or not path.is_file() or sha256(path) != expected_sha:
            raise ValueError('Permanent demo saved artifact changed: '+name)
    return report


def refresh(existing, design, runtime, store, entry):
    """Build at a stable path, then publish only the database generation pointer."""
    design = copy.deepcopy(design)
    design['analysis_parameters'] = entry.effective(design)
    if design['pipeline_id'] == 'scoops':
        from .sample_schema import SCOOPS_METHOD
        design['method'] = SCOOPS_METHOD
    expected = revision(entry, design)
    pipeline_id = design['pipeline_id']
    ident = demo_job_id(pipeline_id)
    if not isinstance(ident, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,78}', ident):
        raise ValueError('Permanent demo ID must be a safe canonical workflow ID')
    if existing is not None and existing.get('_id') != ident:
        raise ValueError('Permanent demo ID differs from the selected workflow')
    runtime = Path(runtime).resolve()
    runtime.mkdir(parents=True, exist_ok=True)
    locks = runtime/'demo-refresh-locks'; locks.mkdir(exist_ok=True)
    generations = runtime/'demo-generations'
    if locks.is_symlink() or generations.is_symlink():
        raise ValueError('Permanent demo storage must stay within its runtime')
    generations.mkdir(exist_ok=True)
    with (locks/(ident+'.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        latest = store.get(ident)
        if latest is not None and (latest.get('state') != 'completed' or not latest.get('permanent')):
            raise ValueError('Only completed permanent demos may be replaced')
        jobs = runtime/'jobs'; jobs.mkdir(exist_ok=True)
        if jobs.is_symlink():
            raise ValueError('Permanent demo public directory must stay within its runtime')
        destination = jobs/ident
        if latest is not None and latest.get('demo_generation'):
            current = resolve_directory(runtime, ident, latest)
            saved_revision = latest['example_revision']
            has_overlay = 'result_overlay' in json.loads((current/'example-result-binding.json').read_text())
            if has_overlay and not _same_template(saved_revision, expected):
                raise ValueError('The updated template requires a verified demo projection before publication')
            if has_overlay or _current_revision(saved_revision, expected):
                ready(current, latest, saved_revision)
                return latest
        if latest is None and (destination.exists() or destination.is_symlink()):
            raise ValueError('Unregistered public demo directory must not be overwritten')
        generation = generations/(ident+'-'+uuid.uuid4().hex)
        generation.mkdir()
        paths = entry.example_paths(design)
        metadata = {key: dict(source=str(path), name=Path(path).name, bytes=Path(path).stat().st_size,
                              sha256=None) for key, path in paths.items()}
        configuration = entry.configuration(design, metadata)
        job = dict(_id=ident, state='queued', schema_version='2.0', permanent=True, kind='example',
                   design=copy.deepcopy(design), input_files=metadata, configuration=configuration,
                   workflow_sha256=configuration['workflow_sha256'], analysis_parameters=entry.effective(design),
                   notification_email=None, notification_state='disabled',
                   expires_at='9999-12-31T23:59:59+00:00', example_revision=expected,
                   demo_generation=str(generation), workflow_name=workflow_name(pipeline_id))
        if latest is not None:
            for name in ('token_sha256', 'created_at'):
                if name in latest: job[name] = latest[name]
        class Capture:
            def update(self, identity, **fields):
                if identity != ident: raise ValueError('Demo worker used a different task ID')
                job.update(fields)
        try:
            entry.make_config(generation, design, paths)
            (generation/'configuration.json').write_text(json.dumps(configuration, indent=2)+'\n')
            literature_worker.execute(job, generation, Capture())
            if job['state'] != 'completed':
                raise ValueError('Unified demo generation failed: '+str(job.get('error', job['state'])))
            if revision(entry, design) != expected:
                raise ValueError('Unified demo selection or publisher changed during generation')
            names = ['config.yaml', 'configuration.json', 'manifest.json',
                     'reference-source-binding.json', 'example-result-binding.json',
                     *('analysis/result/'+name for name in RESULTS)]
            report = dict(state='ready', job_id=ident, directory=str(generation), revision=expected,
                          artifacts={name: sha256(generation/name) for name in names})
            (generation/'demo-generation.json').write_text(json.dumps(report, indent=2)+'\n')
            ready(generation, job, expected)
        except BaseException as error:
            (generation/'demo-generation-failure.json').write_text(json.dumps(dict(error=str(error)))+'\n')
            raise
        # All filesystem content is complete before the single database publish.
        # Existing public paths and generations remain readable by old requests.
        # A crash or uncertain write cannot switch their content underneath them.
        reservation = None
        if latest is None:
            from .api import allocate_job_id
            allocate_job_id(runtime, store, preferred=ident)
            reservation = runtime/'job-id-reservations'/ident
        try:
            if latest is not None:
                job['previous_demo_directory'] = str(resolve_directory(runtime, ident, latest))
            resolve_directory(runtime, ident, job)
            if latest is None: store.create(job)
            elif not store.replace_completed_demo(job, latest):
                raise ValueError('Permanent demo record changed during publication')
        finally:
            if reservation is not None: reservation.unlink(missing_ok=True)
        return store.get(ident)
