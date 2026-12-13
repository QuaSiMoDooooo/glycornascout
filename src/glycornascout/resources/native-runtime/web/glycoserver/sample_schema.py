"""Canonical sample fields, filename parsing, and workflow grouping rules.

This module is the single source of truth shared by the Analyze form, temporary
FASTQ uploads, submission validation, and the results sample projection.
"""
from __future__ import annotations

# Purpose: Define workflow sample fields, FASTQ filename parsing, and validation
# Created: 2026-12-03
# Creator: Quasimodo
# Last modified: 2026-12-08

import copy
import re
from collections import defaultdict


WORKFLOW_IDS = (
    'surface', 'cell21', 'merr', 'spcgrna', 'cell24', 'ont',
    'rpal', 'tnorna', 'scoops', 'amour', 'ev', 'vegf',
)

SCOOPS_CONDITIONS = ('Input', 'SCOOPS')
SCOOPS_LEGACY_CONDITIONS = ('Input_WT', 'Input_KO', 'SCOOPS_WT', 'SCOOPS_KO')
SMALL_RNA_WORKFLOWS = frozenset(('spcgrna', 'tnorna'))
SMALL_RNA_CONDITIONS = {'spcgrna': 'N-glycoRNA', 'tnorna': 'O-glycoRNA'}
SMALL_RNA_NATIVE_GROUPS = frozenset(('cancerous', 'paracancerous'))
SMALL_RNA_GROUP_ALIASES = {
    'case': 'cancerous', 'control': 'paracancerous',
}


SCOOPS_METHOD = 'Kallisto / shared library normalization / SCOOPS vs Input within each group'
SCOOPS_PARAMETERS = frozenset({'log2fc', 'replicate_count'})


def scoops_parameters(values):
    return {key: value for key, value in values.items() if key in SCOOPS_PARAMETERS}


def scoops_parameter_specs(specs):
    active = scoops_parameters(specs)
    text = {
        'log2fc': ('SCOOPS log2 fold threshold',
                   'Require log2(mean normalized SCOOPS / (mean normalized Input + 1)) above this value within the group.',
                   'Raise to select stronger capture enrichment.'),
        'replicate_count': ('Minimum normalized SCOOPS abundance',
                            'Every SCOOPS library in the group must exceed this normalized count.',
                            'Raise to require stronger support in each capture library.'),
    }
    if set(active) != SCOOPS_PARAMETERS:
        return active
    for key, (label, purpose, adjustment) in text.items():
        spec = active[key]
        active[key] = dict(spec, label=label, help=dict(spec['help'], purpose=purpose, adjustment=adjustment))
    return active


def scoops_condition(condition):
    if condition in SCOOPS_LEGACY_CONDITIONS:
        return condition.split('_', 1)[0]
    return condition


def scoops_group_roles(samples):
    """Use explicit genotype labels, with an optional group suffix."""
    roles = {}
    for group in dict.fromkeys(row['group_id'] for row in samples):
        genotype = re.split(r'[-_.]', group.upper(), maxsplit=1)[0]
        if genotype in {'WT', 'KO'}:
            roles[group] = genotype
    return roles


def scoops_genotype_pair(samples):
    return set(scoops_group_roles(samples).values()) == {'WT', 'KO'}


def scoops_public_sample(sample):
    """Project a saved four-condition sample without changing its native design."""
    condition = sample.get('condition')
    if condition not in SCOOPS_LEGACY_CONDITIONS:
        return sample
    assay, genotype = condition.rsplit('_', 1)
    return dict(sample, condition=assay, group_id=genotype)


CONDITIONS = {
    'surface': ('Control', 'Test'),
    'cell21': ('Input', 'Enriched'),
    'merr': ('label_enriched', 'control_enriched', 'label_input', 'HRP_ER', 'no_HRP_ER'),
    'spcgrna': (SMALL_RNA_CONDITIONS['spcgrna'],),
    'cell24': ('Input', 'WGA', 'Bio', 'BioPNG'),
    'ont': ('IP', 'negCtrl'),
    'rpal': ('Input', 'IP', 'Control'),
    'tnorna': (SMALL_RNA_CONDITIONS['tnorna'],),
    'scoops': SCOOPS_CONDITIONS,
    'amour': ('surface',),
    'ev': ('input', 'enriched'),
    'vegf': ('input', 'vegf', 'control'),
}

CONDITION_ALIASES = {
    'spcgrna': {
        'n-glycorna': SMALL_RNA_CONDITIONS['spcgrna'], 'sample': SMALL_RNA_CONDITIONS['spcgrna'],
        'cancerous': SMALL_RNA_CONDITIONS['spcgrna'], 'paracancerous': SMALL_RNA_CONDITIONS['spcgrna'],
        'case': SMALL_RNA_CONDITIONS['spcgrna'], 'control': SMALL_RNA_CONDITIONS['spcgrna'],
    },
    'tnorna': {
        'o-glycorna': SMALL_RNA_CONDITIONS['tnorna'], 'sample': SMALL_RNA_CONDITIONS['tnorna'],
        'cancerous': SMALL_RNA_CONDITIONS['tnorna'], 'paracancerous': SMALL_RNA_CONDITIONS['tnorna'],
        'case': SMALL_RNA_CONDITIONS['tnorna'], 'control': SMALL_RNA_CONDITIONS['tnorna'],
    },
    'scoops': {'input': 'Input', 'scoops': 'SCOOPS'},
}

# Biological libraries can be labelled in the filename or on the form.
REQUIRED_REPLICATES = frozenset()

REPLICATE_NUMBER = 'replicate_number'
RESULT_COLUMNS = {
    pid: ('sample_id', 'group_id', REPLICATE_NUMBER) if pid == 'amour' else
         ('sample_id', 'group_id', 'condition', REPLICATE_NUMBER)
    for pid in WORKFLOW_IDS
}

LABELS = {
    'sample_id': 'Sample',
    'group_id': 'Group',
    'condition': 'Condition',
    'replicate_id': 'Replicate',
    REPLICATE_NUMBER: 'Replicate',
    'assay': 'Assay',
    'library_structure': 'Library structure',
}

IDENT = re.compile(r'[A-Za-z0-9._-]{1,100}\Z')
READ = re.compile(r'(SE|R1|R2)\Z')
FASTQ_SUFFIXES = ('.fastq.gz', '.fastq', '.fq.gz', '.fq')


def _field(key, label, required=False, *, options=None, default=None, description=''):
    return {
        'key': key,
        'label': label,
        'required': required,
        'visible_in_results': False,
        'options': list(options or ()),
        'default': default,
        'description': description,
        'placeholder': '',
    }


def _columns_for(pid):
    return [dict(key=key, label=LABELS[key]) for key in RESULT_COLUMNS[pid]]


def fields(pid):
    """Return editable biological fields for one workflow."""
    _check_workflow(pid)
    values = [
        _field('sample_id', 'Sample', True, description='Unique submitted sample identifier.'),
        _field('group_id', 'Group', True,
               description='Independent experimental cohort or material group.'),
    ]
    if pid != 'amour':
        fixed = SMALL_RNA_CONDITIONS.get(pid)
        condition = _field('condition', 'Condition', fixed is None, options=CONDITIONS[pid],
                           default=fixed, description='Workflow condition used by the native analysis.')
        if fixed:
            condition.update(readonly=True, description='Fixed capture condition. Use Group for each independent cohort.')
        values.append(condition)
    values.append(_field(
        'replicate_id', 'Replicate', default='auto',
        description=('Use the same label on matched Input, IP and Control libraries within a group.'
                     if pid == 'rpal' else 'Each submitted sample row is one replicate within its group and condition.'
                     if pid == 'cell21' else 'Optional label for this biological library.'),
    ))
    visible = set(RESULT_COLUMNS[pid])
    for value in values:
        value['visible_in_results'] = value['key'] in visible
    return values


READ_TOKENS = {
    'single_end': ('SE',),
    'paired_end': ('R1', 'R2'),
    'ont': ('SE',),
    'r1_only': ('R1', 'SE'),
}


def sequencing_contract(pid, conditions):
    layout = {'surface': 'paired_end', 'merr': 'paired_end', 'scoops': 'paired_end',
              'ont': 'ont', 'amour': 'r1_only'}
    return {'layout': layout.get(pid, 'single_end')}


def configure_sequencing(contract):
    """Add the read requirements and filename tokens for the bindable conditions."""
    sequencing = sequencing_contract(contract['pipeline_id'], contract['conditions'])
    contract['sequencing'] = sequencing
    layouts = [sequencing['layout']] if 'layout' in sequencing else sequencing['by_condition'].values()
    allowed = {token for layout in layouts for token in READ_TOKENS[layout]}
    tokens = '|'.join(token for token in ('SE', 'R1', 'R2') if token in allowed)
    contract['filename_pattern'] = re.sub(r'read=<[^>]+>', f'read=<{tokens}>', contract['filename_pattern'])


def sample_read_layout(contract, condition):
    sequencing = contract.get('sequencing') or {}
    return sequencing.get('layout') or sequencing.get('by_condition', {}).get(condition)


def schema(pid):
    """Return the complete serializable sample contract for one workflow."""
    _check_workflow(pid)
    editable = fields(pid)
    required_names = [field['key'] for field in editable if field['required']]
    optional_names = [field['key'] for field in editable if not field['required']]
    filename_fields = ['sample_id', 'group_id']
    if pid != 'amour':
        filename_fields.append('condition')
    filename_fields.extend(['replicate_id', 'run_id', 'read'])
    if pid == 'amour':
        pattern = ('sample=<sample_id>__group=<group_id>'
                   '[__replicate=<replicate_id>][__run=<run_id>]__read=<SE|R1|R2>'
                   '.(fastq.gz|fastq|fq.gz|fq)')
    else:
        pattern = ('sample=<sample_id>__group=<group_id>__condition=<condition>'
                   '[__replicate=<replicate_id>][__run=<run_id>]__read=<SE|R1|R2>'
                   '.(fastq.gz|fastq|fq.gz|fq)')
    contract = {
        'pipeline_id': pid,
        'fields': editable,
        'required_fields': required_names,
        'optional_fields': optional_names,
        'filename_pattern': (
            'sample=<sample_id>__group=<group_id>[__condition=<condition>]'
            '[__replicate=<replicate_id>][__run=<run_id>]__read=<SE|R1|R2>'
            '.(fastq.gz|fastq|fq.gz|fq)'
            if pid in SMALL_RNA_WORKFLOWS else pattern
        ),
        'fields_in_filename': filename_fields,
        'library_key_fields': [
            'sample_id', 'group_id', 'condition', 'replicate_id',
            'assay', 'library_structure',
        ],
        'result_columns': _columns_for(pid),
        'conditions': list(CONDITIONS[pid]),
        'derived_fields': (
            ['condition=surface'] if pid == 'amour'
            else ['assay'] if pid == 'surface'
            else ['library_structure'] if pid == 'ev'
            else []
        ),
    }
    if pid == 'amour':
        contract['defaults'] = {'condition': 'surface'}
    elif pid in SMALL_RNA_WORKFLOWS:
        contract['defaults'] = {'condition': small_rna_condition(pid)}
        contract['derived_fields'] = [f'condition={small_rna_condition(pid)}']
    if pid == 'ev':
        contract['library_structures'] = ['linker', 'illumina']
    configure_sequencing(contract)
    return contract


def blank_sample(pid):
    """Return one schema-shaped editable row for a new workflow form."""
    _check_workflow(pid)
    sample = {field['key']: '' for field in fields(pid)}
    sample.update(
        slot_id=1,
        run_id='',
        file_key='',
        read1_keys=[],
        read2_keys=[],
        paired_end=False,
        assay='',
        library_structure='',
    )
    if pid == 'amour':
        sample['condition'] = 'surface'
    elif pid in SMALL_RNA_WORKFLOWS:
        sample['condition'] = small_rna_condition(pid)
    return sample


def generic_schema():
    """Strict filename contract for workflows outside the twelve native pipelines."""
    return {
        'pipeline_id': None,
        'fields': [
            _field('sample_id', 'Sample', True),
            _field('group_id', 'Group', True),
            _field('condition', 'Condition', True, options=('input', 'control', 'enriched')),
            _field('replicate_id', 'Replicate', False, default='auto'),
        ],
        'filename_pattern': ('sample=<sample_id>__group=<group_id>__condition=<condition>'
                             '[__replicate=<replicate_id>][__run=<run_id>]__read=<SE|R1|R2>'
                             '.(fastq.gz|fastq|fq.gz|fq)'),
        'fields_in_filename': ['sample_id', 'group_id', 'condition', 'replicate_id', 'run_id', 'read'],
        'library_key_fields': [
            'sample_id', 'group_id', 'condition', 'replicate_id', 'assay', 'library_structure',
        ],
        'result_columns': [dict(key='sample_id', label='Sample'), dict(key='group_id', label='Group'),
                           dict(key='condition', label='Condition'),
                           dict(key=REPLICATE_NUMBER, label='Replicate')],
        'conditions': ['input', 'control', 'enriched'],
        'derived_fields': [],
    }


def _check_workflow(pid):
    if pid not in WORKFLOW_IDS:
        raise ValueError('Unknown literature workflow: '+str(pid))


def _safe(value, label):
    if not isinstance(value, str) or not IDENT.fullmatch(value) or value in {'.', '..'}:
        raise ValueError(f'{label}: use 1-100 letters, digits, dots, underscores or hyphens')
    return value


def _condition(pid, value):
    allowed = CONDITIONS[pid] if pid is not None else tuple(generic_schema()['conditions'])
    if isinstance(value, str):
        value = CONDITION_ALIASES.get(pid, {}).get(value.lower(), value)
    if value not in allowed:
        raise ValueError(f'condition must be one of: {", ".join(allowed)}')
    return value


def small_rna_condition(pid):
    """Return the single capture condition exposed by an abundance workflow."""
    return SMALL_RNA_CONDITIONS[pid]


def public_sample(pid, sample, *, frozen_example=False):
    """Project small-RNA samples as tissue groups with one fixed condition."""
    if pid not in SMALL_RNA_WORKFLOWS:
        return sample
    result = dict(sample)
    condition = str(sample.get('condition') or '').casefold()
    group = sample.get('group_id') or sample.get('group') or sample.get('cohort') or ''
    tissue = SMALL_RNA_GROUP_ALIASES.get(condition, condition)
    if frozen_example and tissue in SMALL_RNA_NATIVE_GROUPS:
        group = tissue
    result['group_id'] = group
    result['condition'] = small_rna_condition(pid)
    return result


def _surface_assay(condition):
    if condition not in CONDITIONS['surface']:
        raise ValueError('Surface requires Test and Control conditions')
    return 'surface-fishseq'



def _sample_key(sample):
    return '|'.join((
        sample['sample_id'], sample['group_id'], sample.get('condition') or '',
        sample.get('replicate_id') or '', sample.get('assay') or '',
        sample.get('library_structure') or '',
    ))


def refresh_sample_key(sample):
    """Recompute the public technical-run grouping key after derived metadata."""
    sample['sample_key'] = _sample_key(sample)
    return sample['sample_key']


def parse_filename(filename, workflow):
    """Parse one strict workflow-aware FASTQ filename.

    ``workflow`` may be a workflow ID, a serialized schema, or ``None`` for the
    generic Web workflow. Any non-canonical filename is rejected so arbitrary
    names cannot reach the quick FASTQ validator.
    """
    if not isinstance(filename, str) or not filename or len(filename) > 255:
        raise ValueError('FASTQ filename must contain 1-255 characters')
    if filename != filename.rsplit('/', 1)[-1] or filename != filename.rsplit('\\', 1)[-1]:
        raise ValueError('FASTQ filename must not contain a path')
    if filename.startswith('.') or any(ord(character) < 32 for character in filename):
        raise ValueError('FASTQ filename must be a basename without control characters')
    suffix = next((item for item in FASTQ_SUFFIXES if filename.endswith(item)), None)
    if suffix is None:
        raise ValueError('FASTQ filename must end in .fastq.gz, .fastq, .fq.gz, or .fq')
    body = filename[:-len(suffix)]
    contract = schema(workflow) if isinstance(workflow, str) else (
        generic_schema() if workflow is None else copy.deepcopy(workflow))
    pid = contract.get('pipeline_id')
    if pid is not None:
        _check_workflow(pid)

    tokens = body.split('__')
    expected = ['sample', 'group']
    if pid != 'amour':
        expected.append('condition')
    expected.extend(['replicate', 'run', 'read'])
    position = 0
    parsed_tokens = {}
    while position < len(tokens):
        token = tokens[position]
        if '=' not in token:
            raise ValueError(f'Invalid FASTQ filename field: {token}')
        key, value = token.split('=', 1)
        if key not in expected:
            raise ValueError(f'Unexpected FASTQ filename field: {key}')
        if key in parsed_tokens:
            raise ValueError(f'Duplicate FASTQ filename field: {key}')
        if position < len(tokens) - 1:
            remaining_keys = [item.split('=', 1)[0] for item in tokens[position + 1:]]
            next_index = expected.index(key) + 1
            allowed_after = expected[next_index:]
            if not remaining_keys or remaining_keys[0] not in allowed_after:
                if remaining_keys and remaining_keys[0] not in expected:
                    raise ValueError(f'Unexpected FASTQ filename field: {remaining_keys[0]}')
                raise ValueError('FASTQ filename fields must use the documented order')
        parsed_tokens[key] = value
        position += 1

    required_tokens = ['sample', 'group', 'read']
    if pid != 'amour' and pid not in SMALL_RNA_WORKFLOWS:
        required_tokens.append('condition')
    missing = [key for key in required_tokens if key not in parsed_tokens]
    if missing:
        raise ValueError('Missing FASTQ filename field(s): '+', '.join(missing))

    sample_id = _safe(parsed_tokens['sample'], 'sample')
    group_id = _safe(parsed_tokens['group'], 'group')
    if pid == 'amour':
        condition = 'surface'
    else:
        raw_condition = parsed_tokens.get(
            'condition', small_rna_condition(pid) if pid in SMALL_RNA_WORKFLOWS else ''
        )
        condition = CONDITION_ALIASES.get(pid, {}).get(raw_condition.lower(), raw_condition)
        if condition not in contract.get('conditions', ()):
            raise ValueError(
                'condition must be one of: '+', '.join(contract.get('conditions', ()))
            )
    replicate = _safe(parsed_tokens['replicate'], 'replicate') if 'replicate' in parsed_tokens else ''
    run_id = parsed_tokens.get('run') or sample_id
    run_id = _safe(run_id, 'run')
    read = parsed_tokens['read']
    if not READ.fullmatch(read):
        raise ValueError('read must be SE, R1, or R2')
    allowed_reads = READ_TOKENS.get(sample_read_layout(contract, condition))
    if allowed_reads and read not in allowed_reads:
        allowed = ' or '.join(f'read={token}' for token in allowed_reads)
        raise ValueError(f'{filename}: use {allowed} for the selected workflow and condition')
    assay = _surface_assay(condition) if pid == 'surface' else None
    # EV source roles pair one input structure with one enriched structure.
    # The source row is selected from condition during server validation.
    library_structure = None
    result = {
        'sample_id': sample_id,
        'group_id': group_id,
        'condition': condition,
        'replicate_id': replicate,
        'run_id': run_id,
        'read': read,
        'assay': assay,
        'library_structure': library_structure,
        'sample_key': _sample_key(dict(
            sample_id=sample_id, group_id=group_id, condition=condition,
            replicate_id=replicate, assay=assay, library_structure=library_structure,
        )),
        'filename_valid': True,
    }
    return suffix, result


def normalize_design(design):
    """Normalize mutable user fields and validate workflow-independent identity."""
    if not isinstance(design, dict):
        raise ValueError('design must be an object')
    pid = design.get('pipeline_id')
    _check_workflow(pid)
    experiment = design.get('experiment_name', '')
    if experiment is None:
        experiment = ''
    if not isinstance(experiment, str) or len(experiment.strip()) > 120:
        raise ValueError('Experiment name must contain at most 120 characters')
    design['experiment_name'] = experiment.strip()
    if not isinstance(design.get('project_name'), str):
        design['project_name'] = ''

    samples = design.get('samples')
    if not isinstance(samples, list) or not samples:
        raise ValueError('Sample configuration is required')
    design['sample_schema'] = schema(pid)
    reserved_replicates = {
        sample.get('replicate_id') for sample in samples
        if isinstance(sample, dict) and isinstance(sample.get('replicate_id'), str)
        and sample.get('replicate_provided') is not False
    }
    sample_ids = set()
    biological_keys = set()
    file_keys = set()
    for index, sample in enumerate(samples, 1):
        if not isinstance(sample, dict):
            raise ValueError('Each sample must be an object')
        for key in ('sample_id', 'group_id'):
            sample[key] = _safe(sample.get(key), key.removesuffix('_id'))
        if sample['sample_id'].casefold() in sample_ids:
            raise ValueError('Duplicate sample name: '+sample['sample_id'])
        sample_ids.add(sample['sample_id'].casefold())

        if pid == 'amour':
            sample['condition'] = 'surface'
        elif pid in SMALL_RNA_WORKFLOWS:
            supplied = sample.get('condition')
            sample['condition'] = _condition(pid, supplied if supplied not in (None, '') else small_rna_condition(pid))
        else:
            sample['condition'] = _condition(pid, sample.get('condition'))

        replicate = sample.get('replicate_id')
        provided = bool(replicate) and sample.get('replicate_provided') is not False
        if not provided:
            replicate = f'auto-{index}'
            while replicate in reserved_replicates:
                replicate += '-auto'
            reserved_replicates.add(replicate)
        sample['replicate_id'] = _safe(replicate, 'replicate')
        sample['replicate_provided'] = provided

        sample['run_id'] = _safe(sample.get('run_id') or sample['sample_id'], 'run')
        if pid == 'surface':
            derived = _surface_assay(sample['condition'])
            if sample.get('assay') not in (None, '', derived):
                raise ValueError(f'{sample["sample_id"]}: assay disagrees with condition')
            sample['assay'] = derived
        else:
            sample['assay'] = str(sample.get('assay') or '')
        if pid == 'ev':
            library = sample.get('library_structure') or ''
            if library not in {'linker', 'illumina'}:
                if library:
                    raise ValueError('EV library_structure must be linker or illumina')
            sample['library_structure'] = library
        else:
            sample['library_structure'] = str(sample.get('library_structure') or '')

        read1 = sample.get('read1_keys')
        read2 = sample.get('read2_keys')
        if not isinstance(read1, list) or not read1:
            raise ValueError(f'{sample["sample_id"]}: at least one R1 or single-end file is required')
        if not isinstance(read2, list):
            raise ValueError(f'{sample["sample_id"]}: read2_keys must be a list')
        if read2 and len(read1) != len(read2):
            raise ValueError(f'{sample["sample_id"]}: R1 and R2 file counts differ')
        for key in [*read1, *read2]:
            _safe(key, 'FASTQ file key')
            if key in file_keys:
                raise ValueError('Each technical FASTQ needs a unique file key')
            file_keys.add(key)
        sample['paired_end'] = bool(read2)
        sample['file_key'] = read1[0]
        sample['slot_id'] = index
        biological = (sample['group_id'], sample['condition'], sample['replicate_id'])
        if biological in biological_keys:
            raise ValueError('Group, condition, and replicate must identify one biological library')
        biological_keys.add(biological)
        sample['sample_key'] = _sample_key(sample)

    validate_groups(pid, samples)
    return design


def validate_groups(pid, samples):
    """Validate each independent group without task-wide count or cohort limits.

    Group labels identify independent cohorts. Each EV or VEGF group therefore
    contains one cohort with the complete workflow condition set, while a task
    may contain several such groups. Library counts are not fixed beyond the
    requirement that every declared condition has at least one library.
    """
    groups = defaultdict(list)
    for sample in samples:
        groups[sample['group_id']].append(sample)
    if not groups:
        raise ValueError('At least one sample group is required')
    for name, members in groups.items():
        names = {sample['condition'] for sample in members}
        if pid == 'cell24':
            captures = names & {'WGA', 'Bio', 'BioPNG'}
            if 'Input' not in names or not captures or names - set(CONDITIONS[pid]):
                raise ValueError(f'{name}: Cell24 requires Input and at least one capture condition')
        elif pid == 'surface':
            if names != set(CONDITIONS['surface']):
                raise ValueError(f'{name}: Surface requires Test and Control libraries')
        elif pid == 'merr':
            allowed = (
                {'label_enriched', 'control_enriched'},
                {'HRP_ER', 'no_HRP_ER'},
                {'label_enriched', 'label_input'},
            )
            if names not in allowed:
                raise ValueError(f'{name}: MERR requires a source-defined condition pair')
        elif pid in SMALL_RNA_WORKFLOWS:
            if names != {small_rna_condition(pid)}:
                raise ValueError(f'{name}: {pid} uses one fixed capture condition')
        elif pid == 'rpal':
            if not {'Input', 'IP'} <= names <= set(CONDITIONS[pid]):
                raise ValueError(f'{name}: rPAL requires Input and IP; include Control for RNA enrichment')
        elif names != set(CONDITIONS[pid]):
            raise ValueError(
                f'{name}: {pid} requires one or more libraries for each of '
                f'{", ".join(CONDITIONS[pid])}'
            )
        if pid == 'ev':
            for condition_name in CONDITIONS[pid]:
                structures = {sample['library_structure'] for sample in members
                              if sample['condition'] == condition_name}
                if structures != {''} and (len(structures) != 1 or '' in structures):
                    raise ValueError(f'{name}: each EV condition must resolve one library structure')
    return True


def validate_resolved_library_structures(pid, samples):
    """Require source-derived fields that must be known before native execution."""
    if pid != 'ev':
        return True
    groups = defaultdict(list)
    for sample in samples:
        groups[sample['group_id']].append(sample)
    for name, members in groups.items():
        for condition in ('input', 'enriched'):
            structures = {
                sample.get('library_structure')
                for sample in members
                if sample.get('condition') == condition
            }
            if len(structures) != 1 or next(iter(structures)) not in {'linker', 'illumina'}:
                raise ValueError(
                    f'{name}: EV {condition} libraries must each resolve one library structure'
                )
    return True


def validate_read_layout(sample, contract):
    layout = sample_read_layout(contract, sample['condition'])
    name = sample['sample_id']
    if layout == 'paired_end' and not sample.get('read2_keys'):
        raise ValueError(f'{name}: supply matching R1 and R2 FASTQ files')
    if layout and layout != 'paired_end' and sample.get('read2_keys'):
        raise ValueError(f'{name}: this workflow uses one FASTQ read stream per library')


def validate_file_assignments(samples, file_map, entries, workflow=None):
    """Validate sample identity, R1/R2 pairing, and technical runs against FASTQs."""
    contract = schema(workflow) if isinstance(workflow, str) else (workflow or {})
    assigned_sample_keys = set()
    for sample in samples:
        validate_read_layout(sample, contract)
        layout = sample_read_layout(contract, sample['condition'])
        ids = [*(sample.get('read1_keys') or []), *(sample.get('read2_keys') or [])]
        parsed = []
        for key in ids:
            value = file_map.get(key)
            identifiers = value if isinstance(value, list) else [value]
            if len(identifiers) != 1:
                raise ValueError(f'{key}: associate each FASTQ with a separate file key')
            for ident in identifiers:
                if not isinstance(ident, str):
                    raise ValueError(f'{key}: missing FASTQ association')
                entry = entries.get(ident)
                if entry is None or entry.get('role', 'fastq') != 'fastq':
                    raise ValueError(f'{key}: selected file is not a FASTQ')
                info = entry.get('parsed')
                if not isinstance(info, dict) or not info.get('filename_valid'):
                    raise ValueError(f'{entry.get("name", key)}: invalid FASTQ filename contract')
                filename = str(entry.get('name', ''))
                expected = (
                    ('sample_id', 'sample', sample.get('sample_id')),
                    ('group_id', 'group', sample.get('group_id')),
                    ('condition', 'condition', sample.get('condition')),
                )
                for field, label, value in expected:
                    if info.get(field) != value:
                        raise ValueError(
                            f'{filename or key}: filename {label} does not match '
                            'the assigned sample'
                        )
                replicate_in_name = '__replicate=' in filename
                if replicate_in_name and info.get('replicate_id') != sample.get('replicate_id'):
                    raise ValueError(
                        f'{filename or key}: filename replicate does not match '
                        'the assigned sample'
                    )
                parsed.append((key, info))
        if not parsed:
            raise ValueError(f'{sample["sample_id"]}: no FASTQ associations')
        keys = {info['sample_key'] for _, info in parsed}
        if len(keys) != 1:
            raise ValueError(f'{sample["sample_id"]}: technical files use different biological sample keys')
        sample_key = next(iter(keys))
        if sample_key in assigned_sample_keys:
            raise ValueError('Two sample rows resolve to the same biological library; merge their technical runs')
        assigned_sample_keys.add(sample_key)

        r1 = [(key, info) for key, info in parsed if key in set(sample.get('read1_keys') or [])]
        r2 = [(key, info) for key, info in parsed if key in set(sample.get('read2_keys') or [])]
        name = sample['sample_id']
        if r2:
            if (any(info['read'] != 'R1' for _, info in r1) or
                    any(info['read'] != 'R2' for _, info in r2)):
                raise ValueError(f'{name}: paired files must be named read=R1 and read=R2')
            left_runs = [info['run_id'] for _, info in r1]
            right_by_run = {info['run_id']: key for key, info in r2}
            if len(set(left_runs)) != len(r1) or len(right_by_run) != len(r2):
                raise ValueError(f'{name}: duplicate technical run ID')
            if set(left_runs) != set(right_by_run):
                raise ValueError(f'{name}: R1 and R2 technical run IDs differ')
            sample['read2_keys'] = [right_by_run[run] for run in left_runs]
        else:
            allowed = READ_TOKENS.get(layout, ('SE',))
            if any(info['read'] not in allowed for _, info in r1):
                labels = ' or '.join(f'read={token}' for token in allowed)
                raise ValueError(f'{name}: name these FASTQ files with {labels}')
            if len({info['run_id'] for _, info in r1}) != len(r1):
                raise ValueError(f'{name}: duplicate technical run ID')
    return True
