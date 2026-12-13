"""Validation and versioned configuration for site and RNA workflows."""
from __future__ import annotations

import hashlib
import json
import os
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path

import yaml
from .parameters import bowtie_args, defaults, effective_parameters

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
PIPELINE = Path(os.environ.get('GLYCO_PIPELINE_ROOT', PROJECT.parent / 'GlycoRNA_pipeline')).resolve()
ARCHIVE = PIPELINE / 'test' / 'replication_26_09_24' / 'archived' / 'human'
MOUSE_ARCHIVE = PIPELINE / 'test' / 'replication_26_09_24' / 'archived' / 'mouse'
MOUSE_SNAKEFILE = ROOT / 'workflow/mouse-profile/Snakefile'
CONFIG = ARCHIVE / 'config' / 'human.yaml'
SNAKEFILE = ROOT / 'workflow' / 'Snakefile'
FORMATS = {'fastq', 'collapsed_fasta', 'bam', 'count_table'}
MOUSE_FORMATS = {'fastq', 'prepared_fastq'}
SUBMISSION_FORMATS = {'human': {'fastq'}, 'mouse': {'fastq'}}
MOUSE_ROLES = ('HoxB8_Input', 'HoxB8_Bio', 'HoxB8_WGA', 'DiffHoxB8_Input',
               'DiffHoxB8_Bio', 'DiffHoxB8_WGA', 'DiffHoxB8_BioPNG', 'pMN_Input', 'pMN_WGA')
MOUSE_REFERENCE = 'GRCm39-45S-meisq-6273'
IDENT = re.compile(r'^[A-Za-z0-9_-]{1,60}$')
STAGES = ('DV', 'ZV', 'HCV_JFH1', 'repeat', 'retroviral', 'trna', 'genome')
RETENTION_DAYS = 7


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def archived_config():
    return yaml.safe_load(CONFIG.read_text())


def demo_design():
    original = archived_config()
    samples = []
    for group, conditions in original['groups'].items():
        for condition, runs in conditions.items():
            for index, run in enumerate(runs, 1):
                samples.append(dict(sample_id=run, group_id=group, condition=condition.lower(),
                                    replicate_id=f'{group}_{condition}_{index}', run_id=run,
                                    file_key=run, cell_tissue=group, batch='GSE136967', library_type='small_RNA'))
    return dict(project_name='GSE136967 example', experiment_name='Human RT-stop enrichment', species='human',
                reference='GRCh38-archive-2025', protocol='rt_stop', input_format='fastq',
                adapter=original['preprocess']['adapter'], read_layout='single_end',
                barcode_length=original['preprocess']['first_base']-1,
                sample_source='GSE136967', samples=samples,
                analysis_parameters=dict(defaults('site', 'fastq'), significance_filter='none'))


def mouse_design():
    samples = []
    for role in MOUSE_ROLES:
        group, condition = role.split('_', 1)
        samples.append(dict(sample_id=role, group_id=group, condition='input' if condition == 'Input' else 'enriched',
                            condition_label=condition, replicate_id=role, run_id=role, file_key=role,
                            mouse_role=role, cell_tissue=group, batch='', library_type='small_RNA'))
    return dict(project_name='Mouse archive example', experiment_name='RNA enrichment', species='mouse',
                reference=MOUSE_REFERENCE, protocol='rna_enrichment', input_format='prepared_fastq',
                read_layout='single_end', adapter='TGGAATTCTCGGGTGCCAAGG', sample_source='mouse-archive',
                analysis_parameters=defaults('rna', 'prepared_fastq'),
                samples=samples, comparisons=[dict(enriched=left, input=right) for left, right in (
                    ('pMN_WGA', 'pMN_Input'), ('HoxB8_Bio', 'HoxB8_Input'),
                    ('HoxB8_WGA', 'HoxB8_Input'), ('DiffHoxB8_Bio', 'DiffHoxB8_Input'),
                    ('DiffHoxB8_WGA', 'DiffHoxB8_Input'), ('DiffHoxB8_BioPNG', 'DiffHoxB8_Input'))])


def rna_design():
    return dict(project_name='', experiment_name='', species='mouse', reference=MOUSE_REFERENCE, reference_source='archive',
                protocol='rna_enrichment', input_format='fastq', read_layout='single_end',
                adapter='TGGAATTCTCGGGTGCCAAGG', samples=[], comparisons=[],
                analysis_parameters=defaults('rna', 'fastq'))


def site_design():
    return dict(project_name='', experiment_name='', species='human', reference='GRCh38-archive-2025',
                protocol='rt_stop', input_format='fastq', read_layout='single_end',
                adapter=archived_config()['preprocess']['adapter'], barcode_length=17, samples=[],
                analysis_parameters=defaults('site', 'fastq'))


def catalog_site_design():
    return dict(site_design(), reference_source='archive')


def rna_comparisons(design):
    """Return explicit sample pairs, with a compatibility path for queued legacy jobs."""
    if 'comparisons' in design:
        return design['comparisons']
    if [s.get('mouse_role') for s in design.get('samples', [])] == list(MOUSE_ROLES):
        roles = {s['mouse_role']: s['sample_id'] for s in design['samples']}
        archived = json.loads((MOUSE_ARCHIVE / 'config/statistics.json').read_text(encoding='utf-8'))
        return [dict(enriched=roles[left], input=roles[right]) for left, right in archived['comparisons']]
    return []


def validate_mouse_example(design):
    """Permit editing metadata without allowing an example marker to select arbitrary files."""
    if design.get('sample_source') != 'mouse-archive':
        return
    by_role = {sample.get('mouse_role'): sample for sample in design['samples']}
    if set(by_role) != set(MOUSE_ROLES) or len(design['samples']) != len(MOUSE_ROLES):
        raise ValueError('Mouse archive example requires its nine archive roles')
    original = mouse_design()
    expected = {sample['mouse_role']: sample for sample in original['samples']}
    for role, sample in by_role.items():
        group, condition = role.split('_', 1)
        if (sample['sample_id'] != expected[role]['sample_id'] or
                sample['run_id'] != expected[role]['run_id'] or
                sample['file_key'] != role or sample['group_id'] != group or
                sample['condition'] != ('input' if condition == 'Input' else 'enriched')):
            raise ValueError(f'{role}: archive sample, run, file, group and condition must match the example role')
    if rna_comparisons(design) != original['comparisons']:
        raise ValueError('Mouse archive example requires its six original comparisons')


def validate_design(design):
    if not isinstance(design, dict):
        raise ValueError('design must be an object')
    from . import source_zip
    if source_zip.selected(design):
        source_zip.requirements(design.get('pipeline_id'), design.get('species'))
        from .source_compiler.source_contract import species_spec
        design['assembly'] = species_spec(design['species'])['assembly']
    from .workflow_selection import for_submission
    selected = for_submission(design)
    if selected is not None:
        from .rna_types import validate
        validate(design)
        from .workflow_selection import validate as validate_literature_design
        return validate_literature_design(design)
    if design.get('pipeline_id'):
        from .rna_types import validate as validate_rna_types
        validate_rna_types(design)
        from .workflow_selection import validate as validate_literature_design
        return validate_literature_design(design)
    if design.get('reference_source', 'archive') == 'archive' and design.get('species') == 'mouse' and design.get('reference') != MOUSE_REFERENCE:
        raise ValueError(f'Mouse reference must be {MOUSE_REFERENCE}')
    if design.get('reference_source', 'archive') == 'archive' and design.get('species') == 'mouse' and design.get('protocol') != 'rna_enrichment':
        raise ValueError('Mouse archive requires protocol=rna_enrichment')
    if design.get('reference_source', 'archive') == 'archive' and design.get('species') == 'human' and design.get('protocol') not in {'rt_stop', 'enrichment'}:
        raise ValueError('Human archive requires protocol=rt_stop for sequencing inputs')
    effective_parameters(design)
    experiment_name = design.get('experiment_name', '')
    if experiment_name is None:
        experiment_name = ''
    if not isinstance(experiment_name, str) or len(experiment_name.strip()) > 120:
        raise ValueError('experiment_name must contain at most 120 characters')
    design['experiment_name'] = experiment_name.strip()
    if design.get('project_name') is None:
        design['project_name'] = ''
    if not isinstance(design['project_name'], str):
        raise ValueError('project_name must be a string when supplied')
    if not design['project_name'].strip():
        design['project_name'] = design['experiment_name']
    from .references import validate_selection, route as analysis_route, source as reference_source
    validate_selection(design)
    species = design.get('species')
    route = analysis_route(design)
    if reference_source(design) != 'archive':
        if design.get('protocol') not in {'rt_stop', 'rna_enrichment'}:
            raise ValueError('protocol must select a site or RNA analysis route')
    elif species == 'human':
        if design.get('reference') != 'GRCh38-archive-2025':
            raise ValueError('Human reference must be GRCh38-archive-2025')
    elif species == 'mouse':
        if design.get('reference') != MOUSE_REFERENCE:
            raise ValueError(f'Mouse reference must be {MOUSE_REFERENCE}')
    elif reference_source(design) == 'archive':
        raise ValueError('species must be human or mouse')
    fmt = design.get('input_format')
    valid_formats = MOUSE_FORMATS if route == 'rna' else FORMATS
    if fmt not in valid_formats:
        raise ValueError(f'input_format must be one of {", ".join(sorted(valid_formats))}')
    protocol = design.get('protocol')
    required_protocol = 'rna_enrichment' if route == 'rna' else ('enrichment' if fmt == 'count_table' else 'rt_stop')
    if protocol != required_protocol:
        raise ValueError(f'{species} {fmt} requires protocol={required_protocol}')
    if fmt in {'fastq', 'prepared_fastq', 'collapsed_fasta'} and design.get('read_layout') != 'single_end':
        raise ValueError('Only single-end reads are supported by the archived mapping core')
    if fmt == 'fastq' and not re.fullmatch('[ACGTNacgtn]{5,200}', str(design.get('adapter', ''))):
        raise ValueError('FASTQ requires a 5–200 nt adapter sequence (ACGTN)')
    if fmt == 'fastq' and route == 'site':
        length = design.get('barcode_length', 17)
        if type(length) is not int or not 0 <= length <= 100:
            raise ValueError('barcode_length must be an integer from 0 to 100')
    if design.get('sample_source') == 'GSE136967' and (
        design.get('adapter') != archived_config()['preprocess']['adapter'] or
        design.get('barcode_length') != 17):
        raise ValueError('GSE136967 example requires its original adapter and barcode length')
    if fmt == 'collapsed_fasta' and design.get('fasta_preprocessed') is not True:
        raise ValueError('Confirm adapter/barcode removal for collapsed FASTA before mapping')
    samples = design.get('samples')
    if not isinstance(samples, list) or not samples:
        raise ValueError('At least one sample is required')
    sample_ids, run_ids, file_keys = {}, set(), set()
    replicate_to_group = {}
    for sample in samples:
        if not isinstance(sample, dict):
            raise ValueError('Each sample must be an object')
        for key in ('sample_id', 'group_id', 'replicate_id', 'run_id', 'file_key'):
            value = sample.get(key)
            if not isinstance(value, str) or not IDENT.fullmatch(value):
                raise ValueError(f'Invalid {key}; use 1–60 letters, digits, _ or -')
        if sample.get('condition') not in {'input', 'enriched', 'control'}:
            raise ValueError('condition must be input, enriched, or control')
        label = sample.get('condition_label', sample['condition'])
        if not isinstance(label, str) or not label.strip() or len(label) > 120:
            raise ValueError('condition_label must contain 1–120 characters')
        sample['condition_label'] = label
        if sample['run_id'] in run_ids:
            raise ValueError('run_id must be unique')
        identity = (sample['group_id'], sample['condition'], sample['replicate_id'])
        if sample['sample_id'] in sample_ids and (route == 'rna' or fmt == 'count_table' or sample_ids[sample['sample_id']] != identity):
            raise ValueError('A sample_id may share multiple sequencing runs only within one group, condition and replicate')
        sample_ids[sample['sample_id']] = identity
        run_ids.add(sample['run_id']); file_keys.add(sample['file_key'])
        rep = (sample['group_id'], sample['replicate_id'])
        old = replicate_to_group.setdefault(rep, sample['condition'])
        if old != sample['condition']:
            raise ValueError('A replicate cannot belong to multiple conditions')
        if fmt == 'count_table' and sample['file_key'] != 'matrix':
            raise ValueError('count_table samples must use file_key=matrix')
    if fmt != 'count_table' and len(file_keys) != len(samples):
        raise ValueError('Each sequencing run needs a distinct file')
    if route == 'site' and fmt != 'count_table' and effective_parameters(design)['significance_filter'] != 'none':
        for group in {sample['group_id'] for sample in samples}:
            conditions = {sample['condition'] for sample in samples if sample['group_id'] == group}
            if 'enriched' not in conditions or not conditions.intersection({'input', 'control'}):
                raise ValueError(f'analysis_parameters.significance_filter: {group} needs enriched and input/control samples for Fisher testing; choose None to skip significance filtering')
    if fmt == 'bam' and file_keys & {f'{key}_bai' for key in file_keys}:
        raise ValueError('BAM file_key values must not collide with index field names')
    if route == 'rna':
        by_id = {s['sample_id']: s for s in samples}
        comparisons = rna_comparisons(design)
        if not isinstance(comparisons, list) or not comparisons:
            raise ValueError('RNA enrichment requires at least one enriched/input comparison')
        seen_pairs = set()
        seen_columns = set()
        for pair in comparisons:
            if not isinstance(pair, dict) or set(pair) != {'enriched', 'input'}:
                raise ValueError('Each comparison requires enriched and input sample IDs')
            left, right = pair['enriched'], pair['input']
            if left not in by_id or right not in by_id:
                raise ValueError('Comparison references an unknown sample ID')
            if by_id[left]['condition'] != 'enriched' or by_id[right]['condition'] not in {'input', 'control'}:
                raise ValueError('Comparison must pair an enriched sample with an input/control sample')
            if by_id[left]['group_id'] != by_id[right]['group_id']:
                raise ValueError('Compared samples must belong to the same group')
            if (left, right) in seen_pairs:
                raise ValueError('Duplicate RNA comparison')
            seen_pairs.add((left, right))
            column = f'{left}_vs_{right}'
            if column in seen_columns:
                raise ValueError('Comparison labels collide; rename a sample ID')
            seen_columns.add(column)
        source = design.get('sample_source')
        if source not in (None, 'mouse-archive'):
            raise ValueError('Unknown RNA example source')
        if source == 'mouse-archive' and fmt != 'prepared_fastq':
            raise ValueError('Mouse archive example requires prepared FASTQ input')
        if source == 'mouse-archive' and design['adapter'] != mouse_design()['adapter']:
            raise ValueError('Mouse archive example requires its original adapter')
        validate_mouse_example(design)
        legacy_roles = 'comparisons' not in design and [s.get('mouse_role') for s in samples] == list(MOUSE_ROLES)
        if source != 'mouse-archive' and not legacy_roles and any(s.get('mouse_role') for s in samples):
            raise ValueError('mouse_role is reserved for the bundled archive example')
    if fmt == 'bam':
        if design.get('bam_strandedness') not in {'forward', 'reverse'}:
            raise ValueError('BAM requires bam_strandedness=forward or reverse')
        if design.get('bam_reference') != 'GRCh38-archive-2025':
            raise ValueError('BAM reference must match GRCh38-archive-2025')
    if fmt == 'count_table' and not design.get('count_source'):
        raise ValueError('count_table requires count_source describing counting and units')
    if fmt == 'count_table' and design.get('statistical_test', 'none') not in {'none', 'independent_rank_sum'}:
        raise ValueError('Unknown statistical_test')
    if fmt == 'count_table' and design.get('statistical_test') == 'independent_rank_sum':
        if design.get('independent_replicates') is not True:
            raise ValueError('The exploratory rank-sum test requires explicitly confirmed independent biological replicates')
        for group in {s['group_id'] for s in samples}:
            group_samples = [s for s in samples if s['group_id'] == group]
            controls = {s['replicate_id'] for s in group_samples if s['condition'] in {'input', 'control'}}
            enriched = {s['replicate_id'] for s in group_samples if s['condition'] == 'enriched'}
            if min(len(controls), len(enriched)) < 3:
                raise ValueError(f'{group}: rank-sum test requires at least three biological replicates in each condition')
            if len({s.get('batch', '') for s in group_samples}) != 1:
                raise ValueError(f'{group}: rank-sum test currently requires one batch')
    if design.get('reference_source') in {'catalog', 'custom'} and route == 'site':
        if effective_parameters(design)['mask'] != 'unmasked':
            raise ValueError('analysis_parameters.mask: repeat masking is unavailable for this reference bundle')
        for group in {sample['group_id'] for sample in samples}:
            conditions = {sample['condition'] for sample in samples if sample['group_id'] == group}
            if 'enriched' not in conditions or not conditions.intersection({'input', 'control'}):
                raise ValueError(f'{group}: site analysis requires enriched and input/control samples')
    return design


def required_file_keys(design):
    if design.get('pipeline_id'):
        from .literature import file_keys
        from .references import reference_keys
        return file_keys(design) | reference_keys(design)
    from .references import reference_keys
    keys = {'matrix'} if design['input_format'] == 'count_table' else {s['file_key'] for s in design['samples']}
    if design['input_format'] == 'bam':
        keys |= {f'{key}_bai' for key in keys}
    return keys | reference_keys(design)


def validate_submission_format(design):
    """Limit new jobs while preserving historical formats in stored jobs."""
    if design.get('pipeline_id'):
        return
    if design.get('species') == 'mouse' and design.get('sample_source') == 'mouse-archive' and design.get('input_format') == 'prepared_fastq':
        return
    allowed = {'fastq'} if design.get('reference_source') in {'catalog', 'custom'} else SUBMISSION_FORMATS.get(design.get('species'), set())
    if design.get('input_format') not in allowed:
        raise ValueError('New uploads accept only raw FASTQ or FASTQ.gz; the mouse archive example uses its server-provided prepared FASTQ files')


def capabilities(design):
    if design.get('pipeline_id'):
        from .literature import METHODS
        return dict(evidence_level='site' if design['pipeline_id']=='cell21' else 'rna', rt_stop=design['pipeline_id']=='cell21', raw_quality_qc=True, statistical_test=METHODS[design['pipeline_id']], missing_evidence=[])
    fmt = design['input_format']; missing = []
    if design['protocol'] == 'rna_enrichment':
        if fmt == 'prepared_fastq':
            missing.append('Original base-quality QC unavailable for prepared FASTQ')
        missing += ['RT-stop site evidence unavailable', 'Candidate is RNA-level enrichment, not a localized modification site']
        return dict(input_format=fmt, protocol='rna_enrichment', reference=design['reference'],
                    evidence_level='rna', raw_quality_qc=fmt == 'fastq', cascade_mapping=True,
                    rt_stop=False, descriptive_enrichment=True, statistical_test='site_fisher_bh_then_rna_aggregation',
                    missing_evidence=missing)
    for group in sorted({s['group_id'] for s in design['samples']}):
        members = [s for s in design['samples'] if s['group_id'] == group]
        controls = {s['replicate_id'] for s in members if s['condition'] in {'input', 'control'}}
        enriched = {s['replicate_id'] for s in members if s['condition'] == 'enriched'}
        if not controls: missing.append(f'{group}: no input/control biological replicate')
        if not enriched: missing.append(f'{group}: no enriched biological replicate')
        if min(len(controls), len(enriched)) < 2:
            missing.append(f'{group}: fewer than two biological replicates in a comparison condition')
    if fmt != 'fastq': missing.append('Original base-quality QC unavailable')
    if fmt == 'bam': missing.append('Upstream preprocessing and cascade mapping QC unavailable')
    if fmt == 'count_table': missing.append('Read mapping and RT-stop position evidence unavailable')
    return dict(input_format=fmt, protocol=design['protocol'], reference=design['reference'], evidence_level='site' if fmt != 'count_table' else 'feature',
                raw_quality_qc=fmt == 'fastq', cascade_mapping=fmt in {'fastq', 'collapsed_fasta'},
                rt_stop=fmt != 'count_table', descriptive_enrichment=True,
                statistical_test=design.get('statistical_test', 'none') if fmt == 'count_table'
                else 'site_fisher_bh' if 'significance_filter' in design.get('analysis_parameters', {}) else 'none',
                missing_evidence=missing)


def reference_fingerprints():
    base = archived_config()
    reference_root = (ARCHIVE / base['references']['root']).resolve()
    from importlib.util import module_from_spec, spec_from_file_location
    core = ARCHIVE / 'workflow/scripts/human_steps.py'
    spec = spec_from_file_location('_glyco_archive_steps', core)
    module = module_from_spec(spec)
    import sys
    sys.path.insert(0, str(core.parent))
    spec.loader.exec_module(module)
    return {name: sha256(Path(str(reference_root / prefix) + '.1.bt2'))
            for name, prefix in module.STAGE_PREFIXES.items()}


def make_config(job_dir, design, paths):
    from . import source_zip
    if source_zip.selected(design):
        paths = dict(paths, reference_bundle=source_zip.normalize(paths['reference_bundle'], job_dir, design))
    from .raw_references import is_direct, normalize_direct
    if is_direct(design):
        paths = normalize_direct(job_dir, design, paths)
    if design.get('pipeline_id') and design.get('reference_source') == 'custom':
        from .compact_references import normalize_archive
        archive, conversion = normalize_archive(paths['reference_bundle'], job_dir, design)
        if conversion is not None:
            paths = dict(paths, reference_bundle=archive)
    from .workflow_selection import for_submission
    selected = for_submission(design)
    if selected is not None:
        result = selected.make_config(job_dir, design, paths)
        from .rna_types import bind_task
        bind_task(job_dir, design)
        from . import replicate_bindings
        replicate_bindings.bind_task(job_dir, design)
        from .result_alignment import bind_input_counters
        bind_input_counters(job_dir, design)
        return result
    if design.get('pipeline_id'):
        from .literature import make_config as native_config
        return native_config(job_dir, design, paths)
    validate_design(design)
    parameters = effective_parameters(design)
    if design['protocol'] == 'rna_enrichment':
        return make_mouse_config(job_dir, design, paths)
    base = archived_config()
    config = {key: base[key] for key in ('references', 'software', 'preprocess', 'mapping', 'signal')}
    config['preprocess'] = dict(config['preprocess'])
    if design['input_format'] == 'fastq':
        config['preprocess']['adapter'] = design['adapter']
        config['preprocess']['first_base'] = design.get('barcode_length', 17) + 1
        for key in ('quality_phred', 'quality_percent', 'minimum_after_trim'):
            config['preprocess'][key] = parameters[key]
    if design['input_format'] != 'count_table':
        config['signal'].update({key: parameters[key] for key in ('mapq', 'mask', 'pseudocount', 'log2fc_threshold', 'significance_filter', 'significance_cutoff')})
    if design['input_format'] in {'fastq', 'collapsed_fasta'}:
        config['mapping']['aligner_args'] = bowtie_args(parameters)
    if design.get('reference_source') in {'catalog', 'custom'}:
        from .references import reference_info
        info = reference_info(job_dir, design)
        config['references'] = dict(stages=[dict(name='genome', index=str(info['genome_index']))],
                                    annotation_bed=str(info['annotation_bed']),
                                    manifest=str(info['manifest']), repeatmasker_bed='')
        config['software'] = dict(bowtie2='bowtie2')
    config.update(design=design, files={k: str(Path(v).resolve()) for k, v in paths.items()},
                  output_dir=str((Path(job_dir) / 'analysis').resolve()), archive_root=str(ARCHIVE))
    path = Path(job_dir) / 'config.yaml'
    path.write_text(yaml.safe_dump(config, allow_unicode=True, sort_keys=False))
    return path


def make_mouse_config(job_dir, design, paths):
    parameters = effective_parameters(design)
    base = yaml.safe_load((MOUSE_ARCHIVE / 'config/mouse.yaml').read_text(encoding='utf-8'))
    stat = json.loads((MOUSE_ARCHIVE / 'config/statistics.json').read_text(encoding='utf-8'))
    base['output_dir'] = str((Path(job_dir) / 'analysis/mouse').resolve())
    base['input_mode'] = 'raw_fastq' if design['input_format'] == 'fastq' else 'prepared_fastq'
    base['fastq'] = {s['run_id']: str(Path(paths[s['file_key']]).resolve()) for s in design['samples']}
    base['sample_prefix'] = {s['run_id']: f'M{index:02d}' for index, s in enumerate(design['samples'])}
    base['validation']['enabled'] = False
    base['preprocess']['adapter'] = design.get('adapter', base['preprocess']['adapter'])
    base['preprocess']['minimum_length'] = parameters['minimum_length']
    base['mapping']['aligner_args'] = {
        'ncRNA': bowtie_args(parameters, k=parameters['ncrna_k']),
        'genome': bowtie_args(parameters, k=parameters['genome_k']),
    }
    base['files'] = {key: str(Path(value).resolve()) for key, value in paths.items()}
    base['references']['ncrna_fasta'] = str((MOUSE_ARCHIVE / base['references']['ncrna_fasta']).resolve())
    base['references']['ncrna_index'] = str((MOUSE_ARCHIVE / base['references']['ncrna_index']).resolve())
    base['references']['genome_index'] = str((MOUSE_ARCHIVE / base['references']['genome_index']).resolve())
    if design.get('reference_source') in {'catalog', 'custom'}:
        from .references import reference_info
        info = reference_info(job_dir, design)
        base['references'].update(ncrna_fasta=str(info['rna_fasta']), ncrna_index=str(info['rna_index']),
                                  genome_index=str(info['genome_index']),
                                  ncrna_sha256=sha256(info['rna_fasta']) if info['rna_fasta'].is_file() else 'pending')
        base['reference_manifest'] = str(info['manifest'])
    stat['samples'] = {s['sample_id']: s['run_id'] for s in design['samples']}
    stat['comparisons'] = [[pair['enriched'], pair['input']] for pair in rna_comparisons(design)]
    stat['minimum_length'] = parameters['minimum_length']
    stat['total_count_strictly_greater_than'] = parameters['site_count_threshold']
    for key in ('count_filter_scope', 'fisher_alternative', 'fdr_cutoff', 'minimum_rpm_fold'):
        stat[key] = parameters[key]
    stat_path = Path(job_dir) / 'mouse-statistics.json'
    stat_path.write_text(json.dumps(stat, indent=2) + '\n', encoding='utf-8')
    base['statistics']['config'] = str(stat_path.resolve())
    path = Path(job_dir) / 'config.yaml'
    path.write_text(yaml.safe_dump(base, allow_unicode=True, sort_keys=False), encoding='utf-8')
    return path


def manifest(job_dir, job, output=None):
    if job['design'].get('pipeline_id'):
        from .literature import configuration
        from .task_reference_sources import consumer
        config=yaml.safe_load((Path(job_dir)/'config.yaml').read_text())
        bound=consumer(job_dir,config)
        if bound is not None:
            if config['web_design'] != job['design']:
                raise ValueError('Task manifest design differs from its saved source selection')
            payload=dict(job['configuration'],input_files=job['input_files'],
                reference_source_binding=config['web_source_binding'],reference_source_runtime=config['web_source_runtime'])
            if config.get('web_example_results'):
                payload['example_result_binding']=config['web_example_results']
        else:payload=configuration(job['design'],job['input_files'])
        payload.update(job_id=job['_id'], expires_at=job['expires_at'])
        payload['native_provenance']=config['web_provenance']
        if output: payload.update(candidate_sha256=sha256(output),candidate_rows=max(0,sum(1 for _ in Path(output).open())-1))
        target=Path(job_dir)/'manifest.json'
        target.write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n')
        return target
    from .references import catalogue_bundle, reference_info, route as analysis_route, source as reference_source
    design = job['design']
    mode = reference_source(design)
    bundle_manifest = (MOUSE_ARCHIVE if analysis_route(design) == 'rna' else ARCHIVE) / 'validation/dependency-sha256.tsv'
    if mode == 'catalog':
        bundle_manifest = catalogue_bundle(analysis_route(design), design['species'])[0]
    elif mode == 'custom':
        bundle_manifest = reference_info(job_dir, design)['manifest']
    if analysis_route(design) == 'rna':
        payload = dict(schema_version=job.get('schema_version', '1.1'), job_id=job['_id'], species=design['species'], reference=design['reference'],
                       protocol='rna_enrichment', evidence_level='rna', design=job['design'], input_files=job['input_files'],
                       analysis_parameters=effective_parameters(job['design']),
                       workflow=str(MOUSE_SNAKEFILE), workflow_sha256=sha256(MOUSE_SNAKEFILE),
                       statistics_sha256=sha256(Path(job_dir) / 'mouse-statistics.json'),
                       config_sha256=sha256(Path(job_dir) / 'config.yaml'),
                       reference_manifest_sha256=sha256(bundle_manifest),
                       capabilities=capabilities(job['design']), expires_at=job['expires_at'],
                       interpretation='RNA candidates summarize enriched RNA identities with supporting mapped-site evidence.')
        if output:
            payload['candidate_sha256'] = sha256(output)
            payload['candidate_rows'] = max(0, sum(1 for _ in Path(output).open(encoding='utf-8')) - 1)
        target = Path(job_dir) / 'manifest.json'
        target.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
        return target
    cfg = yaml.safe_load((Path(job_dir) / 'config.yaml').read_text())
    payload = dict(schema_version=job.get('schema_version', '1.0'), job_id=job['_id'], species=design['species'], reference=design['reference'],
                   input_format=job['design']['input_format'], protocol=job['design']['protocol'],
                   design=job['design'], input_files=job['input_files'], workflow=str(SNAKEFILE),
                   analysis_parameters=effective_parameters(job['design']),
                   workflow_sha256=sha256(SNAKEFILE), config_sha256=sha256(Path(job_dir) / 'config.yaml'),
                   general_script_sha256=sha256(ROOT / 'workflow/general.py'),
                   site_statistics_sha256=sha256(ROOT / 'workflow/site_statistics.py'),
                   capabilities=capabilities(job['design']),
                   reference_manifest_sha256=sha256(bundle_manifest),
                   reference_index_sha256=reference_fingerprints() if mode == 'archive' else {},
                   parameters={k: cfg[k] for k in ('preprocess', 'mapping', 'signal')},
                   expires_at=job['expires_at'],
                   interpretation='Site candidates report strand-specific RT-stop positions with overlapping RNA annotations.')
    if output:
        payload['candidate_sha256'] = sha256(output)
        payload['candidate_rows'] = max(0, sum(1 for _ in Path(output).open()) - 1)
    target = Path(job_dir) / 'manifest.json'
    target.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + '\n')
    return target


def expiry():
    return (datetime.now(timezone.utc) + timedelta(days=RETENTION_DAYS)).isoformat()
