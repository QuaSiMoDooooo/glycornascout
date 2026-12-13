"""Submission checks and a portable, token-free analysis configuration."""
from __future__ import annotations

import copy
import hashlib
from pathlib import Path

from .parameters import effective_parameters
from .replicate_design import comparisons
from .workflow import ARCHIVE, MOUSE_ARCHIVE, MOUSE_SNAKEFILE, SNAKEFILE, sha256, validate_design
from .references import catalogue_bundle, route as analysis_route, source as reference_source

CHECK_LABELS = ('Input files', 'Sample configuration', 'Experimental design',
                'Replicate information', 'Preprocessing', 'Analysis parameters')
_STATUS_TEXT = {
    'statistical': 'statistical',
    'read_level': 'read level',
    'threshold': 'threshold',
    'descriptive': 'descriptive',
}


def _comparison_detail(design):
    plan = comparisons(design)
    if not plan:
        return None
    public_groups = {
        group: f'Group {index}'
        for index, group in enumerate(sorted({entry['group'] for entry in plan}), 1)
    }
    details = []
    for entry in plan:
        counts = entry['condition_counts']
        total = sum(counts.values())
        count_text = ', '.join(
            f'{condition} {count}' for condition, count in counts.items()
        )
        scope = {'across_groups': 'Across groups', 'per_library': 'Per library'}.get(entry.get('scope'))
        detail = (
            f'{scope or public_groups[entry["group"]]}: {entry["name"]} '
            f'({_STATUS_TEXT[entry["status"]]}; {entry["method"]}; '
            f'{total} libraries: {count_text})'
        )
        if entry.get('reason'):
            detail += f'. {entry["reason"]}'
        details.append(detail)
    return '; '.join(details)


def review_checks(design, error=None):
    """Report the reviewed areas; a missing site-level control is informative."""
    if error is not None:
        message = str(error)
        lower = message.lower()
        if any(term in lower for term in ('file', 'fastq', 'upload', 'archive input')):
            label = CHECK_LABELS[0]
        elif 'replicate' in lower:
            label = CHECK_LABELS[3]
        elif any(term in lower for term in ('sample', 'run_id', 'condition', 'file_key')):
            label = CHECK_LABELS[1]
        elif any(term in lower for term in ('comparison', 'group', 'enriched', 'control')):
            label = CHECK_LABELS[2]
        elif any(term in lower for term in ('adapter', 'barcode', 'read_layout')):
            label = CHECK_LABELS[4]
        else:
            label = CHECK_LABELS[5]
        return [dict(label=label, status='error', detail=message)]
    checks = [dict(label=label, status='passed', detail='Validated') for label in CHECK_LABELS]
    if design.get('pipeline_id'):
        detail = _comparison_detail(design)
        if detail:
            checks[2]['detail'] = detail
        return checks
    if design['protocol'] == 'rt_stop':
        groups = {sample['group_id'] for sample in design['samples']}
        incomplete = [group for group in sorted(groups) if not {'enriched', 'input'} <=
                      {('input' if sample['condition'] == 'control' else sample['condition'])
                       for sample in design['samples'] if sample['group_id'] == group}]
        if incomplete:
            checks[2] = dict(label='Experimental design', status='warning',
                             detail='No enriched/input pair in ' + ', '.join(incomplete) + '; site-level evidence may be insufficient')
    return checks


def configuration(design, input_files=None, reference_manifest=None):
    """Describe effective settings and resource versions without access tokens."""
    from .workflow_selection import for_submission
    selected = for_submission(design)
    if selected is not None:
        return selected.configuration(copy.deepcopy(design), input_files)
    if design.get('pipeline_id'):
        from .literature import configuration as native_configuration
        return native_configuration(copy.deepcopy(design),input_files)
    validated = validate_design(copy.deepcopy(design))
    mouse = analysis_route(validated) == 'rna'
    workflow = MOUSE_SNAKEFILE if mouse else SNAKEFILE
    if reference_manifest is None:
        reference_manifest = (MOUSE_ARCHIVE if mouse else ARCHIVE) / 'validation/dependency-sha256.tsv'
        if reference_source(validated) == 'catalog':
            reference_manifest = catalogue_bundle(analysis_route(validated), validated['species'])[0]
        elif reference_source(validated) == 'custom':
            reference_manifest = None
    workflow_hash = sha256(workflow)
    code = Path(__file__).resolve().parent
    sources = [workflow, code / 'workflow.py', code / 'parameters.py', code / 'references.py', code / 'worker.py',
               *(sorted((MOUSE_SNAKEFILE.parent / 'workflow/scripts').glob('*')) if mouse
                 else [SNAKEFILE.parent / 'general.py', SNAKEFILE.parent / 'generic_site.py',
                       SNAKEFILE.parent / 'site_statistics.py'])]
    if mouse:
        sources.append(code / 'mouse_results.py')
    digest = hashlib.sha256()
    for source in sources:
        if source.is_file() and source.suffix in {'.py', '.pl', ''}:
            digest.update(str(source.relative_to(code.parent)).encode())
            digest.update(bytes.fromhex(sha256(source)))
    return dict(schema_version='1.0', analysis=validated['experiment_name'],
                route='rna' if mouse else 'site', reference=validated['reference'],
                reference_manifest_sha256=sha256(reference_manifest) if reference_manifest else None,
                pipeline_version=digest.hexdigest()[:12], pipeline_sha256=digest.hexdigest(),
                workflow_sha256=workflow_hash,
                analysis_parameters=effective_parameters(validated), design=validated,
                input_files=input_files or {})
