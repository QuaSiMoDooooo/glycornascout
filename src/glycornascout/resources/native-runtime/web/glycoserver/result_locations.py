"""Resolve saved demo generations from one task record, independently of public aliases."""
from __future__ import annotations

import json
from pathlib import Path
import re

from .workflow import sha256
from .workflow_identity import generation_source_id


JOB_ID = re.compile(r'^(?:[a-f0-9]{32}|[A-Za-z0-9][A-Za-z0-9_-]{0,78})$')


def resolve_directory(runtime, job_id, job=None):
    """Use a saved completed generation or the unchanged historical task path.

    Callers must pass the same task record they used for authorization and result
    metadata. Keeping that record for the entire request prevents a publication
    between two database reads from mixing result generations.
    """
    if not isinstance(job_id, str) or not JOB_ID.fullmatch(job_id):
        raise ValueError('Invalid result task ID')
    if job is not None and job.get('_id') != job_id:
        raise ValueError('Result directory and saved task ID differ')
    runtime = Path(runtime).resolve()
    location = (job or {}).get('demo_generation')
    if location is None:
        return runtime/'jobs'/job_id
    if (job.get('state') != 'completed' or job.get('permanent') is not True
            or job.get('kind') != 'example' or not isinstance(location, str)):
        raise ValueError('A result generation requires a completed permanent example')
    generation = Path(location)
    storage = runtime/'demo-generations'
    source_id = generation_source_id(job)
    if (not generation.is_absolute() or generation.parent != storage
            or not re.fullmatch(re.escape(source_id)+r'-[a-f0-9]{32}', generation.name)
            or storage.is_symlink() or generation.is_symlink()
            or not generation.is_dir() or generation.resolve() != generation):
        raise ValueError('Saved result generation leaves its task storage or is missing')
    report_path = generation/'demo-generation.json'
    configuration_path = generation/'configuration.json'
    if report_path.is_symlink() or configuration_path.is_symlink():
        raise ValueError('Saved result generation metadata cannot be a symbolic link')
    report = json.loads(report_path.read_text(encoding='utf-8'))
    if (report.get('state') != 'ready' or report.get('job_id') != source_id
            or report.get('directory') != str(generation)
            or not isinstance(job.get('example_revision'), dict)
            or report.get('revision') != job['example_revision']):
        raise ValueError('Saved result generation identity differs from its task record')
    expected = report.get('artifacts', {}).get('configuration.json')
    if not expected or sha256(configuration_path) != expected:
        raise ValueError('Saved result generation configuration changed')
    configuration = json.loads(configuration_path.read_text(encoding='utf-8'))
    if (configuration != job.get('configuration')
            or configuration.get('design') != job.get('design')):
        raise ValueError('Saved result generation configuration differs from its task record')
    return generation
