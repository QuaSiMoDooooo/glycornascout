"""Select new-submission workflows explicitly; stored jobs use their saved runtime."""
from __future__ import annotations

import copy
from contextlib import contextmanager
from functools import lru_cache
import importlib.util
from pathlib import Path

from flask import current_app, g, has_app_context

from .parameter_contract import SURFACE_METHOD, SURFACE_RETIRED, surface_parameters
from .workflow_identity import default_workflow_name, public_catalogue, workflow_name


@lru_cache(maxsize=8)
def _entry_class(path, modified_ns, inode):
    spec = importlib.util.spec_from_file_location('selected_unified_web_entry', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.WebEntry


def current_entry():
    """Keep one registry consumer per request/app context, never mutate literature."""
    if not has_app_context():
        return None
    if 'unified_workflow_entry' not in g:
        directory = current_app.config.get('UNIFIED_REGISTRY')
        entry = None
        if directory:
            from . import literature
            from .workflow import PIPELINE
            base = Path(current_app.config.get('UNIFIED_ROOT') or
                        PIPELINE/'test/multi-species-pipeline-unified-version').resolve()
            path = base/'03-workflow-templates/main/src/unified-web-entry.py'
            version = path.stat()
            entry = _entry_class(path, version.st_mtime_ns, version.st_ino)(base, directory, literature)
        g.unified_workflow_entry = entry
    return g.unified_workflow_entry


@contextmanager
def _group_aware_validation(entry):
    """Use group-scoped rules while the native entry builds one task config.

    The selected entry still exposes its legacy task-scoped validator for old
    callers. New submissions replace only that callable so multiple independent
    EV/VEGF groups are not rejected as multiple cohorts in one task.
    """
    from . import sample_schema

    if not hasattr(entry, 'validate_groups'):
        yield
        return
    original = entry.validate_groups

    def validate_native_groups(pid, samples):
        if pid == 'scoops':
            samples = [dict(sample, condition=sample_schema.scoops_condition(sample['condition']))
                       for sample in samples]
        elif pid in sample_schema.SMALL_RNA_WORKFLOWS:
            condition = sample_schema.small_rna_condition(pid)
            samples = [dict(sample, condition=condition) for sample in samples]
        return sample_schema.validate_groups(pid, samples)

    entry.validate_groups = validate_native_groups
    try:
        yield
    finally:
        entry.validate_groups = original


class _SubmissionEntry:
    """Preserve the unified entry API while applying the WebServer sample contract."""

    def __init__(self, entry):
        self.raw = entry

    def __getattr__(self, name):
        return getattr(self.raw, name)

    def template(self, *args, **kwargs):
        return self.raw.template(*args, **kwargs)

    def validate(self, design):
        return validate(design)

    def effective(self, design):
        values = self.raw.effective(design)
        return surface_parameters(values) if design['pipeline_id'] == 'surface' else values

    def configuration(self, design, input_files=None):
        if design.get('sample_source') == 'literature-validation':
            result = self.raw.configuration(copy.deepcopy(design), input_files)
            if design['pipeline_id'] == 'surface':
                result.update(design=public_example_design(result['design']),
                              analysis_parameters=surface_parameters(result['analysis_parameters']))
            return result
        with _group_aware_validation(self.raw):
            result = self.raw.configuration(_reference_method_design(_native_role_design(design, self.raw), self.raw), input_files)
        result.update(analysis=design.get('experiment_name', ''), design=copy.deepcopy(design))
        if design['pipeline_id'] == 'surface':
            result['analysis_parameters'] = surface_parameters(result['analysis_parameters'])
        return result

    def make_config(self, directory, design, paths):
        if design.get('sample_source') == 'literature-validation':
            return self.raw.make_config(directory, copy.deepcopy(design), paths)
        with _group_aware_validation(self.raw):
            return self.raw.make_config(directory, _reference_method_design(_native_role_design(design, self.raw), self.raw), paths)


def _native_role_design(design, entry=None):
    """Supply legacy labels required by the sealed configuration builder."""
    adapted = copy.deepcopy(design)
    if 'experiment_name' in adapted and not adapted['experiment_name']:
        adapted['experiment_name'] = adapted['project_name']
    if design['pipeline_id'] in {'spcgrna', 'tnorna'}:
        rows = _source_rows(design['pipeline_id'], design['species'], entry or current_entry())
        role_conditions = {row.get('sample'): row.get('condition') for row in rows}
        for sample in adapted['samples']:
            condition = role_conditions.get(sample.get('template_role'))
            if not condition:
                raise ValueError(f'{sample.get("sample_id", "Sample")}: native sample role is unavailable')
            sample['condition'] = condition
        return adapted
    if design['pipeline_id'] != 'scoops':
        return adapted
    from .sample_schema import SCOOPS_CONDITIONS
    for sample in adapted['samples']:
        if sample['condition'] in SCOOPS_CONDITIONS:
            # The suffix selects a sealed assay role. Group labels do not select assay roles.
            sample['condition'] += '_WT'
    return adapted


def _reference_method_design(design, entry):
    """Bind custom Cell21 human inputs to the selected versioned reference method."""
    if (design.get('pipeline_id') != 'cell21' or design.get('species') != 'human'
            or design.get('reference_source') != 'custom' or entry is None):
        return design
    profile = entry.entry(design['pipeline_id'])['references']['human']
    if not profile.get('reference_schema'):
        return design
    design['reference_snapshot'] = profile.get('reference_snapshot')
    design['reference_revision'] = profile.get('reference_revision')
    design['reference_schema'] = profile.get('reference_schema')
    return design


def public_example_design(design):
    from .result_groups import comparison_plan, public_samples
    from .sample_schema import SMALL_RNA_WORKFLOWS, schema

    pid = design.get('pipeline_id')
    if design.get('sample_source') != 'literature-validation':
        return design
    if pid == 'surface':
        return dict(design, method=SURFACE_METHOD,
                    analysis_parameters=surface_parameters(design.get('analysis_parameters', {})))
    if pid not in {*SMALL_RNA_WORKFLOWS, 'scoops'}:
        return design
    public = dict(design, samples=public_samples(design), sample_schema=schema(pid),
                  comparison_plan=comparison_plan(design))
    if pid == 'scoops':
        from .sample_schema import SCOOPS_METHOD, scoops_parameters
        public.update(method=SCOOPS_METHOD, analysis_parameters=scoops_parameters(design['analysis_parameters']))
    return public


def for_submission(design):
    """An activated unified entry cannot silently accept an old/generic template."""
    entry = current_entry()
    if entry is not None:
        if not isinstance(design, dict) or not design.get('pipeline_id'):
            raise ValueError('Select one of the twelve unified literature workflows')
        entry.entry(design['pipeline_id'])
        return _SubmissionEntry(entry)
    elif isinstance(design, dict) and (design.get('reference_snapshot') or '').startswith('unified-'):
        raise ValueError('Unified submissions require their explicitly selected workflow registry')
    return entry


def call(name, *args, **kwargs):
    entry = current_entry()
    if entry is not None:
        return getattr(entry, name)(*args, **kwargs)
    from . import literature
    return getattr(literature, name)(*args, **kwargs)


def catalogue():
    rows = public_catalogue(call('catalogue'))
    for row in rows:
        if row['id'] == 'surface':
            row['method'] = SURFACE_METHOD
            row['precomputed_locked_parameters'] = [key for key in row['precomputed_locked_parameters']
                                                     if key not in SURFACE_RETIRED]
        elif row['id'] == 'scoops':
            from .sample_schema import SCOOPS_METHOD, SCOOPS_PARAMETERS
            row['method'] = SCOOPS_METHOD
            row['precomputed_locked_parameters'] = [key for key in row['precomputed_locked_parameters']
                                                     if key in SCOOPS_PARAMETERS]
    return rows


def root(pid):
    return call('root', pid)


def template(pid, species=None, example=False):
    from . import sample_schema

    result = call('template', pid, species, example)
    sample_schema.schema(pid)
    if example:
        public = public_example_design(result)
        paths = call('example_paths', copy.deepcopy(result))
        return dict(public, project_name=workflow_name(pid), experiment_name=workflow_name(pid),
                    sample_schema=sample_schema_for_profile(pid, result['species']),
                    example_files={key: Path(path).name for key, path in paths.items()})
    result = copy.deepcopy(result)
    result.update(samples=[sample_schema.blank_sample(pid)], project_name=workflow_name(pid), experiment_name='', sample_source=None,
                  example_mode=None, example_start='fastq')
    result['sample_schema'] = sample_schema_for_profile(pid, result['species'])
    if pid == 'surface':
        result.update(method=SURFACE_METHOD, analysis_parameters=surface_parameters(result['analysis_parameters']))
    if pid == 'scoops':
        from .sample_schema import SCOOPS_METHOD, scoops_parameters
        result.update(method=SCOOPS_METHOD, analysis_parameters=scoops_parameters(result['analysis_parameters']))
    return result


def _source_rows(pid, species, entry):
    """Read internal representative rows without exposing them in a template."""
    if entry is not None and hasattr(entry, 'selected_rows'):
        rows = entry.selected_rows(pid, species, roles=True)
        if not rows:
            example = entry.entry(pid).get('example') or {}
            fallback = example.get('species')
            if fallback:
                rows = entry.selected_rows(pid, fallback, roles=True)
        return list(rows)
    from . import literature
    fallback = 'mouse' if pid in {'cell24', 'amour'} else 'human'
    return list(literature.selected_rows(pid, species, roles=True)
                or literature.selected_rows(pid, fallback, roles=True))


def sample_schema_for_profile(pid, species, *, rows=None):
    """Offer only conditions the selected workflow can bind to native roles."""
    from . import sample_schema

    contract = sample_schema.schema(pid)
    if rows is None:
        entry = current_entry()
        if entry is not None and species not in entry.entry(pid)['references']:
            raise ValueError('Select a species supported by this workflow')
        rows = _source_rows(pid, species, entry)
    if pid == 'amour' or pid in sample_schema.SMALL_RNA_WORKFLOWS:
        return contract
    role_conditions = {row.get('condition') for row in rows}
    if pid == 'scoops':
        role_conditions = {sample_schema.scoops_condition(condition) for condition in role_conditions}
    available = [condition for condition in contract['conditions'] if condition in role_conditions]
    if not available:
        raise ValueError('The selected workflow and species have no usable library conditions')
    contract['conditions'] = available
    sample_schema.configure_sequencing(contract)
    condition_field = next(field for field in contract['fields'] if field['key'] == 'condition')
    condition_field['options'] = available
    if pid == 'surface':
        condition_field['description'] = 'Supply paired-end Test and Control libraries for every group.'
    elif pid == 'cell24' and 'WGA' in available:
        condition_field['description'] = (
            'Compare each capture condition with Input from the same group. '
            'WGA is wheat germ agglutinin capture.'
        )
    elif pid == 'merr' and set(available) == {'label_enriched', 'label_input', 'control_enriched'}:
        condition_field['description'] = (
            'Pair Label enriched with Label input or Control enriched within each group.'
        )
    elif pid == 'scoops':
        condition_field['description'] = 'Supply Input and SCOOPS libraries for every group.'
        group_field = next(field for field in contract['fields'] if field['key'] == 'group_id')
        group_field['description'] = (
            'All libraries contribute to normalization. Each group uses its own Input for candidate selection.'
        )
    elif pid == 'rpal':
        condition_field['description'] = 'Supply Input and IP for site analysis. Add matched Control libraries for RNA enrichment.'
    return contract


def _assign_source_roles(pid, samples, rows):
    """Attach opaque native row roles selected by condition/assay/library."""
    from . import sample_schema

    if not rows:
        raise ValueError(f'No native source row is available for {pid}')
    native_samples = (samples if pid in {'spcgrna', 'tnorna'} else
                      _native_role_design({'pipeline_id': pid, 'samples': samples})['samples'])
    for index, (sample, native) in enumerate(zip(samples, native_samples, strict=True), 1):
        if pid in sample_schema.SMALL_RNA_WORKFLOWS:
            # These assay roles share one capture chemistry; Group has no role in binding it.
            candidates = list(rows)
        else:
            candidates = [row for row in rows
                          if row.get('condition', 'surface' if pid == 'amour' else '') == native['condition']]
        if pid == 'amour' and not candidates:
            candidates = list(rows)
        if pid == 'surface':
            candidates = [row for row in candidates if row.get('assay') in ('', None, sample['assay'])]
        elif pid == 'ev':
            libraries = {
                row.get('library_structure') for row in candidates
                if row.get('library_structure') in {'linker', 'illumina'}
            }
            if not sample.get('library_structure'):
                if len(libraries) != 1:
                    raise ValueError(
                        f'{sample["sample_id"]}: EV condition does not resolve one native library structure'
                    )
                sample['library_structure'] = next(iter(libraries))
            candidates = [row for row in candidates
                          if row.get('library_structure') in ('', None, sample['library_structure'])]
        if not candidates:
            raise ValueError(
                f'{sample["sample_id"]}: no native source row matches its workflow fields'
            )
        assays = {row.get('assay') for row in candidates if row.get('assay')}
        if not sample.get('assay') and len(assays) == 1:
            sample['assay'] = next(iter(assays))
        structures = {
            row.get('library_structure') for row in candidates
            if row.get('library_structure')
        }
        if not sample.get('library_structure') and len(structures) == 1:
            sample['library_structure'] = next(iter(structures))
        elif not sample.get('library_structure') and len(structures) > 1:
            raise ValueError(
                f'{sample["sample_id"]}: native source rows disagree on library structure'
            )
        sample['template_role'] = candidates[0]['sample']
        sample['run_id'] = sample['sample_id']
        sample['slot_id'] = index
        from .sample_schema import refresh_sample_key
        refresh_sample_key(sample)
    return samples


def validate(design):
    """Validate and normalize a literature design through the WebServer contract."""
    if not isinstance(design, dict) or not design.get('pipeline_id'):
        raise ValueError('Select one of the twelve literature workflows')
    pid = design['pipeline_id']
    entry = current_entry()
    design = _reference_method_design(design, entry)
    example = design.get('sample_source') == 'literature-validation'
    if pid == 'surface':
        design.update(method=SURFACE_METHOD, analysis_parameters=surface_parameters(design.get('analysis_parameters', {})))
    if pid == 'scoops' and isinstance(design.get('analysis_parameters'), dict):
        from .sample_schema import SCOOPS_METHOD, scoops_parameters
        design.update(method=SCOOPS_METHOD, analysis_parameters=scoops_parameters(design['analysis_parameters']))
    if example:
        design.pop('example_files', None)
        from .sample_schema import SMALL_RNA_WORKFLOWS
        if pid in {*SMALL_RNA_WORKFLOWS, 'scoops'}:
            original = call('template', pid, design.get('species'), True)
            if design.get('samples') == public_example_design(original)['samples']:
                # The sealed binding still verifies every original sample and file key.
                design['samples'] = copy.deepcopy(original['samples'])
            design.pop('comparison_plan', None)
        design.pop('sample_schema', None)
        if entry is not None:
            validated = entry.validate(design)
        else:
            from . import literature
            validated = literature.validate(design)
        if pid == 'surface':
            validated['analysis_parameters'] = surface_parameters(validated['analysis_parameters'])
        from .result_groups import comparison_plan
        if validated.get('sample_source') != 'literature-validation':
            validated.pop('comparison_plan', None)
            validated['comparison_plan'] = comparison_plan(validated)
        return validated

    from . import sample_schema
    template_species = 'custom' if design.get('reference_source') == 'custom' else design.get('species')
    expected = call('template', pid, template_species, False)
    if not design.get('species'):
        design['species'] = expected.get('species')
    if design.get('protocol') != expected.get('protocol') or design.get('input_format') != 'fastq':
        raise ValueError('Use raw FASTQ and the protocol declared by the selected workflow')
    if design.get('sample_source') not in (None, ''):
        raise ValueError('Unknown example source')
    if design.get('reference_source') == 'custom':
        if design.get('reference') != 'custom' or not isinstance(design.get('assembly'), str) \
                or not 1 <= len(design['assembly']) <= 120:
            raise ValueError('Uploaded references require their own manifest assembly')
    else:
        keys = ('reference', 'assembly')
        if entry is not None:
            keys += ('reference_snapshot', 'reference_revision', 'reference_schema')
        if design.get('reference_source') != expected.get('reference_source') or \
                any(design.get(key) != expected.get(key) for key in keys):
            raise ValueError('Use the exact selected workflow reference or a complete reference ZIP')

    design = sample_schema.normalize_design(design)
    design['project_name'] = default_workflow_name(pid, design.get('project_name'))
    rows = _source_rows(pid, design['species'], entry)
    contract = sample_schema_for_profile(pid, design['species'], rows=rows)
    for sample in design['samples']:
        if sample['condition'] not in contract['conditions']:
            allowed = ', '.join(contract['conditions'])
            raise ValueError(f'{sample["sample_id"]}: condition must be one of: {allowed}')
        sample_schema.validate_read_layout(sample, contract)
    design['sample_schema'] = contract
    _assign_source_roles(pid, design['samples'], rows)
    sample_schema.validate_groups(pid, design['samples'])
    sample_schema.validate_resolved_library_structures(pid, design['samples'])
    design['read_layout'] = (
        'paired_end' if any(sample.get('read2_keys') for sample in design['samples'])
        else 'single_end'
    )
    design['analysis_parameters'] = effective(design)
    from .replicate_design import comparisons
    design.update(example_mode=None, example_start='fastq', comparison_plan=comparisons(design))
    return design


def example_paths(design):
    for_submission(design)
    return call('example_paths', copy.deepcopy(design) if design['pipeline_id'] == 'surface' else design)


def effective(design):
    entry = for_submission(design)
    if entry is not None:
        return entry.effective(design)
    values = call('effective', design)
    return surface_parameters(values) if design['pipeline_id'] == 'surface' else values


def reference(pid, species):
    result = call('reference', pid, species)
    if species == 'custom':
        return result
    from . import raw_references
    entry = current_entry()
    if entry is not None and raw_references.enabled():
        native = entry.source_manifest(pid,species)
        if native.get('reference_snapshot') == 'unified-2026-11-07-v1':
            originals = raw_references.original_files(pid,species,entry.reference_files(pid,species))
            files = raw_references.original_download_rows(pid,species,originals)
            from .rna_types import supported
            from . import source_zip
            return dict(result,required_files=source_zip.requirements(pid,species),
                        supported_rna_types=supported(pid,species),files=files+[r for r in result.get('files',[]) if r.get('category')=='Raw FASTQ'],
                        input_schema=source_zip.SCHEMA)
    manifest, paths = _public_reference(pid, species)
    from .literature_downloads import describe
    files = []
    for index, row in enumerate(manifest['files']):
        value = describe(row['role'], paths[row['role']],
                         f'/api/pipelines/{pid}/reference/{species}/asset/{index}')
        value.update(row, name=row['path'])
        if row['role'] == 'source_provenance':
            value.update(description='Optional source attribution supplied with this example; not needed to construct a custom reference.',
                         category='Optional provenance')
        if manifest.get('input_schema') == 'raw-database-reference-v1':
            value.update(category='Database source files', group=row.get('label') or row['role'],
                         description=row.get('label') or row['role'])
        files.append(value)
    return dict(result, files=files+[r for r in result.get('files', []) if r.get('category') == 'Raw FASTQ'],
                input_schema=manifest.get('input_schema', 'source-reference-v3'))


def reference_files(pid, species):
    return _public_reference(pid, species)[1]


def _public_reference(pid, species):
    entry = current_entry()
    if entry is not None:
        manifest, paths = entry.source_manifest(pid, species), entry.reference_files(pid, species)
    else:
        from . import literature
        manifest, paths = literature.reference_input_manifest(pid, species), literature.reference_files(pid, species)
    from .compact_references import public_export
    return public_export(manifest, paths)


def reference_input_manifest(pid, species):
    return _public_reference(pid, species)[0]


def inspect_bundle(path, design=None):
    from . import source_zip
    if source_zip.selected(design):
        return source_zip.inspect(path, design)
    from . import raw_references
    if raw_references.peek(path, design):
        return raw_references.inspect(path, design)
    from .compact_references import peek, inspect
    if peek(path):
        return inspect(path, design)
    entry = current_entry()
    if entry is not None:
        return entry.inspect_bundle(path, design)
    from .reference_uploads import inspect_bundle as historical
    manifest = historical(path, design)
    if (manifest.get('reference_snapshot') or '').startswith('unified-'):
        raise ValueError('Unified uploads require their explicitly selected workflow registry')
    return manifest
