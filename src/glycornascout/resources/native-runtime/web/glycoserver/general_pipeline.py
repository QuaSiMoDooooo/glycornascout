"""Unified general RNA alignment, quantification, and statistics.

Purpose: Provide one task-local FASTQ pipeline for RNA-level evidence.
Created: 2026-12-17
Creator: Codex
Last modified: 2026-12-19
"""
from __future__ import annotations

import bisect
import csv
import fcntl
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import tarfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
EXAMPLE_ROOT = PROJECT / 'example' / 'general-pipeline'
DEMO_JOB_ID = 'Unified-General-Pipeline-demo'
UNIFIED_ROOT = Path(os.environ.get(
    'GLYCO_UNIFIED_ROOT',
    PROJECT.parent / 'GlycoRNA_pipeline' / 'test' / 'multi-species-pipeline-unified-version',
)).resolve()
SPECIES = ('human', 'mouse', 'rat', 'zebrafish', 'fruit-fly', 'yeast', 'arabidopsis')
SPECIES_LABELS = {
    'human': 'Human', 'mouse': 'Mouse', 'rat': 'Rat', 'zebrafish': 'Zebrafish',
    'fruit-fly': 'Fruit fly', 'yeast': 'Yeast', 'arabidopsis': 'Arabidopsis',
}
ANALYSIS_LEVELS = ('rna',)
QUANTIFICATION_MODES = ('enrichment_comparison', 'abundance_detection')
READ_LAYOUTS = ('single_end', 'paired_end')
CONDITIONS = ('input', 'enriched')
CURRENT_EXECUTION_VERSION = 'cutadapt-em-v2'
CUTADAPT_EM_LEGACY_EXECUTION_VERSION = 'cutadapt-em-v1'
LEGACY_PRIMARY_EXECUTION_VERSION = 'legacy-primary-v1'
SCORE_MIN_OPTIONS = {
    'local': ['G,20,8'],
    'end_to_end': ['L,-0.6,-0.6', 'L,0,-0.6', 'L,-1,-1'],
}
SCORE_MIN_DEFAULTS = {
    'local': 'G,20,8',
    'end_to_end': 'L,-0.6,-0.6',
}
RPAL_SNAPSHOT = 'unified-2026-11-07-v1'
RPAL_REVISION = 'source-supported-v2'
REFERENCE = 'unified-rpal-source-supported-v2'
REFERENCE_SOURCE = 'unified'
REFERENCE_ROLES = (
    ('rna_fasta', 'RNA reference FASTA'),
    ('metadata', 'RNA annotation metadata'),
    ('reference_catalog', 'Reference sequence catalog'),
    ('rna_coordinates', 'Direct RNA coordinate annotations'),
)
UMI_ONLY_COUNTERS = (
    'valid_umi_units', 'missing_umi_units', 'partial_missing_umi_units',
    'invalid_umi_format_units', 'conflicting_umi_units',
)
PARAMETERS = {
    'minimum_count': dict(label='Minimum feature count', kind='integer', default=1,
                          minimum=0, maximum=10_000_000,
                          applies_to={'analysis_level': ['rna', 'site'],
                                      'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'minimum_rpm': dict(label='Minimum RPM', kind='number', default=0.0,
                        minimum=0.0, maximum=1_000_000.0,
                        applies_to={'analysis_level': ['rna', 'site'],
                                    'quantification_mode': ['abundance_detection']}),
    'minimum_tpm': dict(label='Minimum TPM', kind='number', default=0.0,
                        minimum=0.0, maximum=1_000_000.0,
                        applies_to={'analysis_level': ['rna'],
                                    'quantification_mode': ['abundance_detection']}),
    'minimum_replicates': dict(label='Minimum passing libraries', kind='integer', default=1,
                               minimum=1, maximum=100,
                               applies_to={'analysis_level': ['rna', 'site'],
                                           'quantification_mode': ['abundance_detection']}),
    'minimum_rpm_fold': dict(label='Minimum RPM fold enrichment', kind='number', default=4.0,
                             minimum=0.0, maximum=1_000_000.0,
                             applies_to={'analysis_level': ['rna', 'site'],
                                         'quantification_mode': ['enrichment_comparison']}),
    'significance_filter': dict(label='Significance filter', kind='choice', default='fdr',
                                options=['fdr', 'p_value', 'none'],
                                applies_to={'analysis_level': ['rna', 'site'],
                                            'quantification_mode': ['enrichment_comparison']}),
    'significance_cutoff': dict(label='Significance cutoff', kind='number', default=0.05,
                                minimum=0.0, maximum=1.0, exclusive_min=True,
                                applies_to={'analysis_level': ['rna', 'site'],
                                            'quantification_mode': ['enrichment_comparison']}),
    'fisher_alternative': dict(label='Fisher test', kind='choice', default='greater',
                               options=['greater', 'two-sided'],
                               applies_to={'analysis_level': ['rna', 'site'],
                                           'quantification_mode': ['enrichment_comparison']}),
    'pseudocount': dict(label='RPM pseudocount', kind='number', default=0.0,
                        minimum=0.0, maximum=1.0,
                        applies_to={'analysis_level': ['rna', 'site'],
                                    'quantification_mode': ['enrichment_comparison']}),
    'mapq': dict(label='Minimum MAPQ', kind='integer', default=0, minimum=0, maximum=60,
                 applies_to={'analysis_level': ['rna', 'site'],
                             'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'alignment_mode': dict(label='Alignment mode', kind='choice', default='local',
                           options=['local', 'end_to_end'],
                           applies_to={'analysis_level': ['rna', 'site'],
                                       'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'alignment_sensitivity': dict(label='Alignment sensitivity', kind='choice', default='very-sensitive',
                                  options=['fast', 'sensitive', 'very-sensitive', 'custom'],
                                  applies_to={'analysis_level': ['rna', 'site'],
                                              'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'align_strand': dict(label='Alignment strand', kind='choice', default='forward',
                         options=['both', 'forward', 'reverse'],
                         applies_to={'analysis_level': ['rna', 'site'],
                                     'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'max_alignments': dict(label='Reported alignments per input', kind='integer', default=10,
                           minimum=1, maximum=100,
                           applies_to={'analysis_level': ['rna', 'site'],
                                       'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'alignment_seed': dict(label='Alignment seed', kind='integer', default=0, minimum=0, maximum=2_147_483_647,
                           applies_to={'analysis_level': ['rna', 'site'],
                                       'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_beta': dict(label='Alignment-score weight', kind='number', default=0.1,
                    minimum=0.0, maximum=100.0, exclusive_min=True,
                    visible_when={'em_weight_mode': 'AS'},
                    applies_to={'analysis_level': ['rna', 'site'],
                                'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_gamma': dict(label='Error-distance exponent', kind='number', default=1.0,
                     minimum=0.0, maximum=100.0, exclusive_min=True,
                     visible_when={'em_weight_mode': 'NM'},
                     applies_to={'analysis_level': ['rna', 'site'],
                                 'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_weight_mode': dict(label='EM weight mode', kind='choice', default='AS',
                           options=['AS', 'NM'],
                           applies_to={'analysis_level': ['rna', 'site'],
                                       'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_max_iterations': dict(label='EM iteration limit', kind='integer', default=30,
                              minimum=1, maximum=10_000,
                              applies_to={'analysis_level': ['rna', 'site'],
                                          'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_tolerance': dict(label='EM convergence tolerance', kind='number', default=0.001,
                         minimum=0.0, maximum=1.0,
                         exclusive_min=True, exclusive_max=True,
                         applies_to={'analysis_level': ['rna', 'site'],
                                     'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_per_read_delta_as': dict(label='Maximum AS difference', kind='integer', default=2,
                                 minimum=0, maximum=100,
                                 applies_to={'analysis_level': ['rna', 'site'],
                                             'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'em_per_read_top_k': dict(label='Candidates retained per read', kind='integer', default=0,
                              minimum=0, maximum=100,
                              applies_to={'analysis_level': ['rna', 'site'],
                                          'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'minimum_length': dict(label='Minimum read length (nt)', kind='integer', default=10,
                           minimum=1, maximum=1000,
                           legacy=True,
                           applies_to={'analysis_level': ['rna', 'site'],
                                       'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'quality_phred': dict(label='Minimum base quality (Phred)', kind='integer', default=0,
                          minimum=0, maximum=40,
                          legacy=True,
                          applies_to={'analysis_level': ['rna', 'site'],
                                      'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'quality_percent': dict(label='Required bases passing quality (%)', kind='integer', default=100,
                            minimum=0, maximum=100,
                            legacy=True,
                            applies_to={'analysis_level': ['rna', 'site'],
                                        'quantification_mode': ['enrichment_comparison', 'abundance_detection']}),
    'align_d': dict(label='Failed extensions (-D)', kind='integer', default=15,
                    minimum=1, maximum=40,
                    applies_to={'analysis_level': ['rna', 'site'],
                                'quantification_mode': ['enrichment_comparison', 'abundance_detection']},
                    visible_when={'alignment_sensitivity': 'custom'}),
    'align_r': dict(label='Reseeding attempts (-R)', kind='integer', default=2,
                    minimum=1, maximum=5,
                    applies_to={'analysis_level': ['rna', 'site'],
                                'quantification_mode': ['enrichment_comparison', 'abundance_detection']},
                    visible_when={'alignment_sensitivity': 'custom'}),
    'seed_mismatches': dict(label='Seed mismatches (-N)', kind='choice', default=0,
                            options=[0, 1],
                            applies_to={'analysis_level': ['rna', 'site'],
                                        'quantification_mode': ['enrichment_comparison', 'abundance_detection']},
                            visible_when={'alignment_sensitivity': 'custom'}),
    'seed_length': dict(label='Seed length (-L, nt)', kind='integer', default=22,
                        minimum=4, maximum=31,
                        applies_to={'analysis_level': ['rna', 'site'],
                                    'quantification_mode': ['enrichment_comparison', 'abundance_detection']},
                        visible_when={'alignment_sensitivity': 'custom'}),
    'seed_interval': dict(label='Seed interval (-i)', kind='choice', default='S,1,1.15',
                          options=['S,1,1.15', 'S,1,0.50', 'S,0,2.50'],
                          applies_to={'analysis_level': ['rna', 'site'],
                                      'quantification_mode': ['enrichment_comparison', 'abundance_detection']},
                          visible_when={'alignment_sensitivity': 'custom'}),
    'score_min': dict(label='Minimum alignment score', kind='choice',
                      default=SCORE_MIN_DEFAULTS['local'],
                      options=[value for values in SCORE_MIN_OPTIONS.values() for value in values],
                      mode_options={mode: list(values) for mode, values in SCORE_MIN_OPTIONS.items()},
                      mode_defaults=dict(SCORE_MIN_DEFAULTS),
                      depends_on='alignment_mode',
                      applies_to={'analysis_level': ['rna', 'site'],
                                  'quantification_mode': ['enrichment_comparison', 'abundance_detection']},
                      visible_when={'alignment_sensitivity': 'custom'}),
}
PARAMETER_GROUPS = {
    'minimum_count': 'results',
    'minimum_rpm': 'results',
    'minimum_tpm': 'results',
    'minimum_replicates': 'results',
    'minimum_rpm_fold': 'results',
    'significance_filter': 'results',
    'significance_cutoff': 'results',
    'fisher_alternative': 'statistics',
    'pseudocount': 'statistics',
    'mapq': 'mapping',
    'alignment_mode': 'mapping',
    'alignment_sensitivity': 'mapping',
    'align_strand': 'mapping',
    'max_alignments': 'mapping',
    'alignment_seed': 'mapping',
    'em_beta': 'quantification',
    'em_gamma': 'quantification',
    'em_weight_mode': 'quantification',
    'em_max_iterations': 'quantification',
    'em_tolerance': 'quantification',
    'em_per_read_delta_as': 'quantification',
    'em_per_read_top_k': 'quantification',
    'minimum_length': 'quality',
    'quality_phred': 'quality',
    'quality_percent': 'quality',
    'align_d': 'mapping',
    'align_r': 'mapping',
    'seed_mismatches': 'mapping',
    'seed_length': 'mapping',
    'seed_interval': 'mapping',
    'score_min': 'mapping',
}
CUSTOM_ALIGNMENT_PARAMETERS = (
    'align_d', 'align_r', 'seed_mismatches', 'seed_length', 'seed_interval', 'score_min')
PARAMETER_HELP = {
    'minimum_count': 'Minimum pooled count for enrichment testing or per-library count for abundance detection.',
    'minimum_rpm': 'Per-library RPM required by abundance detection.',
    'minimum_tpm': 'Per-library TPM required by RNA-level abundance detection.',
    'minimum_replicates': 'Number of independent libraries that must pass an abundance threshold.',
    'minimum_rpm_fold': 'Minimum enriched-to-baseline RPM ratio for an enrichment candidate.',
    'significance_filter': 'Choose BH FDR, unadjusted Fisher P-value, or no significance filter.',
    'significance_cutoff': 'Strict upper bound applied to the selected significance statistic.',
    'fisher_alternative': 'Use a right-tailed enrichment test or a two-sided Fisher test.',
    'pseudocount': 'Value added to both RPM operands before the enrichment ratio; zero preserves explicit zero-baseline states.',
    'mapq': 'Minimum mapping quality required before a reported alignment enters EM quantification.',
    'alignment_mode': 'Use local or end-to-end Bowtie2 alignment.',
    'alignment_sensitivity': 'Bowtie2 preset, or Custom to use the fine-grained alignment controls.',
    'align_strand': 'Orientation or orientations searched against the selected reference.',
    'max_alignments': 'Maximum Bowtie2 alignments reported for each read or paired fragment.',
    'alignment_seed': 'Seed used by Bowtie2 for deterministic alignments.',
    'em_beta': 'Scale used to convert alignment-score differences into candidate weights.',
    'em_gamma': 'Error-distance exponent used to weight candidate assignments when EM uses edit distance (NM).',
    'em_weight_mode': 'Use alignment scores (AS) or edit distances (NM) to weight candidate RNA assignments.',
    'em_max_iterations': 'Maximum number of EM updates before the current estimates are retained.',
    'em_tolerance': 'Relative change below which EM is considered converged.',
    'em_per_read_delta_as': 'Discard candidates whose alignment score is more than this value below the best hit.',
    'em_per_read_top_k': 'Maximum ranked candidates retained per read; zero uses the score filter without a rank cap.',
    'minimum_length': 'Legacy General read-length filter retained for saved tasks.',
    'quality_phred': 'Legacy General base-quality filter retained for saved tasks.',
    'quality_percent': 'Legacy General quality-percentage filter retained for saved tasks.',
    'align_d': 'Bowtie2 seed-extension attempts before a read is abandoned in Custom mode.',
    'align_r': 'Bowtie2 reseeding attempts for repetitive reads in Custom mode.',
    'seed_mismatches': 'Mismatches permitted in a Bowtie2 seed in Custom mode.',
    'seed_length': 'Bowtie2 seed length in Custom mode.',
    'seed_interval': 'Bowtie2 seed-spacing preset in Custom mode.',
    'score_min': 'Minimum Bowtie2 alignment score in Custom mode.',
}
for _name, _spec in PARAMETERS.items():
    _spec.update(group=PARAMETER_GROUPS[_name], docs_url='',
                 help={
                     'purpose': PARAMETER_HELP.get(
                         _name, f'{_spec["label"]} used by the Unified General Pipeline.'),
                     'default_reason': f'Default: {_spec["default"]}.',
                     'adjustment': 'Adjust to change the corresponding analysis behavior.',
                 })


@lru_cache(maxsize=256)
def _sha256_file(path, size, modified_ns, inode):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def sha256(path):
    path = Path(path).resolve()
    stat = path.stat()
    return _sha256_file(str(path), stat.st_size, stat.st_mtime_ns, getattr(stat, 'st_ino', 0))


def _json(path, payload):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def _write_tsv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction='ignore', delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path):
    with Path(path).open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def _choice(name, value, allowed):
    if value not in allowed:
        raise ValueError(f'{name} must be one of: {", ".join(allowed)}')
    return value


def _species(species, allow_non_core=False):
    if allow_non_core and isinstance(species, str):
        value = species.strip()
        if (
            re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._ -]{0,99}', value)
            and value not in {'.', '..'}
        ):
            return value
    return _choice('species', species, SPECIES)


def _mode_settings(analysis_level=None, quantification_mode=None, read_layout=None):
    return {
        'analysis_level': _choice('analysis_level', analysis_level, ANALYSIS_LEVELS),
        'quantification_mode': _choice('quantification_mode', quantification_mode, QUANTIFICATION_MODES),
        'read_layout': _choice('read_layout', read_layout, READ_LAYOUTS),
    }


def mode_conditions(quantification_mode):
    _choice('quantification_mode', quantification_mode, QUANTIFICATION_MODES)
    if quantification_mode == 'enrichment_comparison':
        return ('input', 'enriched')
    return ('input',)


def _reference_source_root(species):
    _species(species)
    return (UNIFIED_ROOT / '02-reference-rebuild/main/01-build-reference/result/workflows/rpal'
            / RPAL_REVISION / species)


def reference_files(species, selection=None):
    from . import general_reference

    return general_reference.reference_files(species, selection)


def _assembly(species, selection=None):
    from . import general_reference

    return general_reference.assembly(species, selection)


def root():
    return ROOT


def source_fingerprints():
    code = Path(__file__).resolve().parent
    paths = [Path(__file__), code / 'workflow.py', code / 'worker.py',
             code / 'fastq_validation.py', code / 'parameters.py',
             code / 'general_preprocessing.py', code / 'general_em.py',
             code / 'general_alignment_records.py', code / 'general_reference.py',
             code / 'general_tools.py', code / 'effect_size.py',
             code / 'comparison_status.py']
    return {str(path): sha256(path) for path in paths if path.is_file()}


def inputs():
    return source_fingerprints()


def _source_identity():
    sources = source_fingerprints()
    digest = hashlib.sha256()
    for path, value in sorted(sources.items()):
        digest.update(Path(path).name.encode())
        digest.update(bytes.fromhex(value))
    return digest.hexdigest(), sources


def reference_assets(species, selection=None):
    files = reference_files(species, selection)
    return {role: files[role] for role, _label in REFERENCE_ROLES}


def _example_manifest():
    path = EXAMPLE_ROOT / 'manifest.json'
    manifest = json.loads(path.read_text(encoding='utf-8'))
    if (manifest.get('pipeline_id') != 'general'
            or manifest.get('species') not in SPECIES):
        raise ValueError('The general example manifest does not declare a supported general workflow')
    settings = _mode_settings(
        manifest.get('analysis_level', 'rna'),
        manifest.get('quantification_mode', 'enrichment_comparison'),
        manifest.get('read_layout', 'single_end'),
    )
    if settings['quantification_mode'] != 'enrichment_comparison':
        raise ValueError('The general example manifest must declare an enriched-to-input comparison')
    if manifest.get('protocol', 'rna_enrichment') != 'rna_enrichment':
        raise ValueError('The general example manifest must declare RNA enrichment analysis')
    return manifest


def _example_sample_signature(samples):
    return [
        (
            sample.get('sample_id'),
            sample.get('group_id'),
            str(sample.get('condition') or '').casefold(),
            sample.get('replicate_id'),
            sample.get('run_id'),
            tuple(_keys(sample.get('read1_keys') or sample.get('read1') or
                        sample.get('file_key'), 'read1_keys')),
            tuple(_keys(sample.get('read2_keys') or sample.get('read2'), 'read2_keys')),
        )
        for sample in samples
    ]


def example_paths(design=None):
    manifest = _example_manifest()
    paths = {key: (EXAMPLE_ROOT / name).resolve() for key, name in manifest['files'].items()}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError(f'Missing general example FASTQ: {missing[0]}')
    if design is None:
        return paths
    if design.get('pipeline_id') != 'general' or design.get('species') != manifest['species']:
        raise ValueError('The selected design does not match the general example')
    if design.get('sample_source') != 'literature-validation':
        raise ValueError('The general example requires the server-provided example source')
    expected = required_file_keys(design)
    if expected != set(paths):
        raise ValueError('The general example sample files differ from the validated example selection')
    expected_settings = {
        'analysis_level': manifest.get('analysis_level', 'rna'),
        'quantification_mode': manifest.get('quantification_mode', 'enrichment_comparison'),
        'read_layout': manifest.get('read_layout', 'single_end'),
        'protocol': manifest.get('protocol', 'rna_enrichment'),
    }
    if any(design.get(name) != value for name, value in expected_settings.items()):
        raise ValueError('The general example analysis mode differs from the validated example')
    if (_example_sample_signature(design.get('samples') or [])
            != _example_sample_signature(manifest['samples'])):
        raise ValueError('The general example sample metadata differ from the validated example')
    return paths


def example_files(species='mouse'):
    manifest = _example_manifest()
    if species != manifest['species']:
        raise ValueError(
            f'The Unified General Pipeline example is available for {manifest["species"]} only')
    paths = example_paths()
    result = []
    for sample in manifest['samples']:
        for key in sample['read1_keys']:
            result.append((sample['sample_id'], 'R1', paths[key]))
        for key in sample.get('read2_keys', []):
            result.append((sample['sample_id'], 'R2', paths[key]))
    return result


def reference_input_manifest(species, selection=None):
    from . import general_reference

    return general_reference.reference_input_manifest(species, selection)


def reference(species, selection=None):
    from . import general_reference

    return general_reference.reference_payload(species, selection)


@lru_cache(maxsize=16)
def _supported_types_cached(path, modified_ns, size):
    path = Path(path)
    types = set()
    with path.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            value = (row.get('biotype') or row.get('rna_type')
                     or row.get('canonical_rna_type'))
            if value:
                types.add(value)
    return tuple(sorted(types))


def supported_rna_types(species, selection=None):
    from . import general_reference

    return general_reference.supported_rna_types(species, selection)


def schema(species='mouse', analysis_level='rna', quantification_mode='enrichment_comparison',
           read_layout='single_end', *, allow_non_core=False):
    _species(species, allow_non_core=allow_non_core)
    settings = _mode_settings(analysis_level, quantification_mode, read_layout)
    conditions = list(mode_conditions(settings['quantification_mode']))
    fields = [
        dict(key='sample_id', label='Sample', required=True, visible_in_results=True,
             options=[], default=None, description='Unique biological library identifier.', placeholder=''),
        dict(key='group_id', label='Group', required=True, visible_in_results=True,
             options=[], default=None, description='Independent experimental group.', placeholder=''),
        dict(key='condition', label='Condition', required=True, visible_in_results=True,
             options=conditions, default=None, description='Biological library condition.', placeholder=''),
        dict(key='replicate_id', label='Replicate', required=False, visible_in_results=True,
             options=[], default='auto', description='Optional biological replicate label.', placeholder=''),
    ]
    tokens = 'SE' if settings['read_layout'] == 'single_end' else 'R1|R2'
    return dict(
        pipeline_id='general',
        fields=fields,
        required_fields=['sample_id', 'group_id', 'condition'],
        optional_fields=['replicate_id'],
        filename_pattern=('sample=<sample_id>__group=<group_id>__condition=<condition>'
                          f'[__replicate=<replicate_id>][__run=<run_id>]__read=<{tokens}>'
                          '.(fastq.gz|fastq|fq.gz|fq)'),
        fields_in_filename=['sample_id', 'group_id', 'condition', 'replicate_id', 'run_id', 'read'],
        library_key_fields=['sample_id', 'group_id', 'condition', 'replicate_id', 'assay', 'library_structure'],
        result_columns=[dict(key='sample_id', label='Sample'), dict(key='group_id', label='Group'),
                        dict(key='condition', label='Condition'), dict(key='replicate_number', label='Replicate')],
        conditions=conditions,
        derived_fields=[],
        sequencing=dict(layout=settings['read_layout']),
        settings=settings,
    )


def defaults(design):
    level = design['analysis_level']
    mode = design['quantification_mode']
    values = {}
    for name, spec in PARAMETERS.items():
        if spec.get('legacy'):
            continue
        applies = spec['applies_to']
        if level in applies['analysis_level'] and mode in applies['quantification_mode']:
            values[name] = spec['default']
    if level == 'site' and mode == 'abundance_detection':
        values.pop('minimum_tpm', None)
    return values


def infer_execution_version(design):
    """Resolve the execution contract without silently upgrading saved designs."""

    if not isinstance(design, dict):
        raise ValueError('design must be an object')
    explicit = design.get('execution_version')
    if explicit is not None:
        if explicit not in {
            CURRENT_EXECUTION_VERSION,
            CUTADAPT_EM_LEGACY_EXECUTION_VERSION,
            LEGACY_PRIMARY_EXECUTION_VERSION,
        }:
            raise ValueError(f'execution_version: unknown version {explicit!r}')
        return explicit
    if isinstance(design.get('preprocessing'), dict):
        return CUTADAPT_EM_LEGACY_EXECUTION_VERSION
    return LEGACY_PRIMARY_EXECUTION_VERSION


def require_current_execution_version(design):
    """Reject queued or newly submitted designs that do not use the current executor."""

    version = infer_execution_version(design)
    if version == CURRENT_EXECUTION_VERSION:
        return version
    if version == CUTADAPT_EM_LEGACY_EXECUTION_VERSION:
        if design.get('execution_version') is None:
            reason = (
                'execution_version: missing with preprocessing, which resolves to '
                'the unavailable cutadapt-em-v1 executor'
            )
        else:
            reason = (
                'execution_version: cutadapt-em-v1 is retained for saved-result '
                'reading only and its exact executor is unavailable'
            )
    elif design.get('execution_version') is None:
        reason = (
            'execution_version: missing and resolves only to historical '
            'legacy-primary-v1 compatibility execution'
        )
    else:
        reason = (
            'execution_version: legacy-primary-v1 is available only for explicit '
            'historical compatibility execution'
        )
    raise ValueError(
        f'{reason}; regenerate the design from the current template'
    )


def _retained_identity_issues(config, directory):
    issues = []
    provenance = config.get('web_provenance')
    provenance = provenance if isinstance(provenance, dict) else {}
    assets = provenance.get('reference_assets')
    reference_files = config.get('reference_files')
    if not isinstance(assets, dict) or not assets:
        issues.append('saved reference identity is missing')
    if not isinstance(reference_files, dict) or not reference_files:
        issues.append('reference asset mapping is missing from retained configuration')
    else:
        role_hashes = []
        for role, _label in REFERENCE_ROLES:
            path_value = reference_files.get(role)
            item = assets.get(role) if isinstance(assets, dict) else None
            if not isinstance(item, dict):
                issues.append(f'saved reference identity is missing for role {role}')
                continue
            expected = item.get('sha256')
            declared = item.get('path')
            if (not isinstance(expected, str)
                    or not re.fullmatch(r'[a-f0-9]{64}', expected)):
                issues.append(f'saved reference SHA-256 is invalid for role {role}')
                continue
            role_hashes.append(dict(role=role, sha256=expected))
            if not isinstance(path_value, (str, os.PathLike)):
                issues.append(f'reference asset path is invalid for role {role}')
                continue
            path = Path(path_value).resolve()
            if (not isinstance(declared, (str, os.PathLike))
                    or Path(declared).resolve() != path):
                issues.append(f'saved reference path differs for role {role}')
            if not path.is_file():
                issues.append(f'reference asset missing for role {role}: {path}')
            elif sha256(path) != expected:
                issues.append(f'saved reference content changed for role {role}')
        expected_manifest = provenance.get('reference_manifest_sha256')
        if len(role_hashes) == len(REFERENCE_ROLES):
            manifest_digest = hashlib.sha256(
                json.dumps(
                    role_hashes, sort_keys=True, separators=(',', ':')
                ).encode('utf-8')
            ).hexdigest()
            if expected_manifest != manifest_digest:
                issues.append('saved reference manifest identity changed')

    manifest_path = directory / 'manifest.json'
    manifest = None
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
        except (OSError, ValueError):
            issues.append('saved input identity manifest could not be read')
    else:
        issues.append('saved input identity manifest is missing')
    inputs = manifest.get('input_files') if isinstance(manifest, dict) else None
    files = config.get('files')
    if not isinstance(inputs, dict):
        issues.append('saved input identity is missing')
    elif isinstance(files, dict):
        for key, values in files.items():
            paths = values if isinstance(values, list) else [values]
            metadata = inputs.get(key)
            records = metadata if isinstance(metadata, list) else [metadata] * len(paths)
            for index, value in enumerate(paths):
                if not isinstance(value, (str, os.PathLike)):
                    issues.append(f'input FASTQ path is invalid for file key {key}')
                    continue
                path = Path(value).resolve()
                record = records[index] if index < len(records) else None
                expected = record.get('sha256') if isinstance(record, dict) else None
                expected_bytes = record.get('bytes') if isinstance(record, dict) else None
                if (not isinstance(expected, str)
                        or not re.fullmatch(r'[a-f0-9]{64}', expected)):
                    issues.append(f'saved input SHA-256 is missing for file key {key}')
                    continue
                if not path.is_file():
                    issues.append(f'input FASTQ missing for file key {key}: {path}')
                    continue
                if (type(expected_bytes) is int
                        and path.stat().st_size != expected_bytes):
                    issues.append(f'saved input size changed for file key {key}')
                elif sha256(path) != expected:
                    issues.append(f'saved input content changed for file key {key}')
    return issues


def _saved_reference_receipt(design):
    keys = (
        'reference', 'reference_source', 'reference_snapshot', 'reference_revision',
        'species_label', 'scientific_name', 'provider', 'release', 'assembly_accession',
    )
    return {key: design[key] for key in keys if design.get(key) not in (None, '')}


def _retained_executor_issues(config):
    provenance = config.get('web_provenance')
    provenance = provenance if isinstance(provenance, dict) else {}
    expected_pipeline, expected_sources = _source_identity()
    issues = []
    if provenance.get('source_sha256') != expected_sources:
        issues.append('saved executor source identity differs from this executor')
    if provenance.get('pipeline_sha256') != expected_pipeline:
        issues.append('saved executor pipeline identity differs from this executor')
    return issues


def execution_status(design, job_dir=None):
    """Report saved-result readability and whether the selected executor can rerun."""

    directory = Path(job_dir) if job_dir is not None else None
    saved_result = bool(
        directory
        and (directory / 'analysis/result/candidates.tsv').is_file()
    )
    try:
        version = infer_execution_version(design)
    except ValueError as error:
        return {
            'execution_version': design.get('execution_version') if isinstance(design, dict) else None,
            'primary_alignments_only': False,
            'saved_result_readable': saved_result,
            'recomputable': False,
            'executor_available': False,
            'state': 'saved_result_only' if saved_result else 'unavailable',
            'reason': str(error),
        }

    unavailable = []
    parameters = design.get('analysis_parameters')
    parameters = parameters if isinstance(parameters, dict) else {}
    legacy_fields = {
        name for name in ('minimum_length', 'quality_phred', 'quality_percent')
        if name in parameters
    }
    preprocessing = design.get('preprocessing')
    if version == LEGACY_PRIMARY_EXECUTION_VERSION:
        if preprocessing is not None:
            unavailable.append(
                'legacy-primary-v1 cannot carry a Cutadapt preprocessing configuration'
            )
    else:
        if legacy_fields:
            unavailable.append(
                'analysis_parameters legacy filtering fields require '
                f'execution_version={LEGACY_PRIMARY_EXECUTION_VERSION}'
            )
        if preprocessing is None:
            unavailable.append(
                f'execution_version {version} requires preprocessing; '
                'legacy configurations cannot be silently migrated'
            )
    if version == CUTADAPT_EM_LEGACY_EXECUTION_VERSION:
        unavailable.append(
            'execution_version cutadapt-em-v1 is retained for saved-result reading only; '
            'its exact read-name, UMI and internal-identity executor is unavailable'
        )

    if directory is not None:
        config_path = directory / 'config.yaml'
        if config_path.is_file():
            try:
                loaded = yaml.safe_load(config_path.read_text(encoding='utf-8'))
                if loaded is not None and not isinstance(loaded, dict):
                    raise ValueError('configuration root must be an object')
                config = loaded or {}
            except (OSError, yaml.YAMLError, ValueError) as error:
                unavailable.append(
                    f'retained configuration could not be read: {error}'
                )
            else:
                reference_files = config.get('reference_files')
                if not isinstance(reference_files, dict) or not reference_files:
                    unavailable.append(
                        'reference asset mapping is missing from retained configuration'
                    )
                else:
                    missing_roles = {
                        role for role, _label in REFERENCE_ROLES
                    } - set(reference_files)
                    if missing_roles:
                        unavailable.append(
                            'reference asset roles missing from retained configuration: '
                            + ', '.join(sorted(missing_roles))
                        )
                    for role, path in reference_files.items():
                        if not isinstance(path, (str, os.PathLike)):
                            unavailable.append(
                                f'reference asset path is invalid for role {role}: {path!r}'
                            )
                            continue
                        value = Path(path)
                        if not value.is_file():
                            unavailable.append(
                                f'reference asset missing for role {role}: {value}'
                            )
                files = config.get('files')
                if files is not None and not isinstance(files, dict):
                    unavailable.append('input FASTQ mapping in retained configuration is invalid')
                else:
                    for key, value in (files or {}).items():
                        values = value if isinstance(value, list) else [value]
                        for path in values:
                            if not isinstance(path, (str, os.PathLike)):
                                unavailable.append(
                                    f'input FASTQ path is invalid for file key {key}: {path!r}'
                                )
                                continue
                            if not Path(path).is_file():
                                unavailable.append(
                                    f'input FASTQ missing for file key {key}: {Path(path)}'
                                )
                for issue in _retained_identity_issues(config, directory):
                    if issue not in unavailable:
                        unavailable.append(issue)
                if version != CUTADAPT_EM_LEGACY_EXECUTION_VERSION:
                    for issue in _retained_executor_issues(config):
                        if issue not in unavailable:
                            unavailable.append(issue)
        else:
            unavailable.append('retained configuration is missing')

    executor_available = (
        version != CUTADAPT_EM_LEGACY_EXECUTION_VERSION
    )
    cutadapt_required = False
    if version in {
        CURRENT_EXECUTION_VERSION,
        CUTADAPT_EM_LEGACY_EXECUTION_VERSION,
    } and preprocessing is not None:
        from .general_preprocessing import requires_cutadapt
        try:
            cutadapt_required = requires_cutadapt(
                preprocessing,
                design.get('read_layout') == 'paired_end',
            )
        except ValueError as error:
            unavailable.append(f'preprocessing configuration is invalid: {error}')
    requirements = ['bowtie2', 'bowtie2-build']
    if cutadapt_required:
        requirements.append('cutadapt')
    for requirement in requirements:
        try:
            if requirement == 'cutadapt':
                from .general_preprocessing import _binary as resolve_cutadapt
                resolve_cutadapt()
            else:
                _bowtie2_binary(requirement)
        except (FileNotFoundError, OSError, ValueError) as error:
            executor_available = False
            unavailable.append(
                f'executor unavailable ({requirement}): {error}'
            )

    recomputable = not unavailable
    if saved_result and not recomputable:
        state = 'saved_result_only'
    elif not recomputable:
        state = 'unavailable'
    elif version == LEGACY_PRIMARY_EXECUTION_VERSION:
        state = 'legacy_recomputable'
    elif version == CURRENT_EXECUTION_VERSION:
        state = 'current_recomputable'
    else:
        state = 'historical_recomputable'
    return {
        'execution_version': version,
        'primary_alignments_only': version == LEGACY_PRIMARY_EXECUTION_VERSION,
        'saved_result_readable': saved_result,
        'recomputable': recomputable,
        'executor_available': executor_available,
        'state': state,
        'reason': '; '.join(unavailable),
    }


def effective(design):
    given = design.get('analysis_parameters', {})
    if not isinstance(given, dict):
        raise ValueError('analysis_parameters must be an object')
    given = dict(given)
    if 'fdr_cutoff' in given:
        legacy_cutoff = given.pop('fdr_cutoff')
        if ('significance_cutoff' in given and
                given['significance_cutoff'] != legacy_cutoff):
            raise ValueError(
                'analysis_parameters.fdr_cutoff conflicts with significance_cutoff')
        given.setdefault('significance_cutoff', legacy_cutoff)
    allowed = defaults(design)
    for name, value in given.items():
        if name == 'minimum_tpm' and design.get('analysis_level') == 'site':
            if value not in (None, 0, 0.0):
                raise ValueError('minimum_tpm is not applicable to site-level analysis')
            continue
        if name not in PARAMETERS:
            raise ValueError(f'analysis_parameters.{name}: unknown parameter')
        if name not in allowed and not PARAMETERS[name].get('legacy'):
            raise ValueError(f'analysis_parameters.{name}: not applicable to this analysis')
        spec = PARAMETERS[name]
        if spec['kind'] == 'choice':
            if not any(
                    type(value) is type(option) and value == option
                    for option in spec['options']):
                raise ValueError(f'analysis_parameters.{name}: choose one of {spec["options"]}')
        elif spec['kind'] == 'integer':
            if type(value) is not int or not spec['minimum'] <= value <= spec['maximum']:
                raise ValueError(f'analysis_parameters.{name}: integer in [{spec["minimum"]}, {spec["maximum"]}] required')
        else:
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f'analysis_parameters.{name}: finite number required')
            lower = spec.get('exclusive_min', False)
            upper = spec.get('exclusive_max', False)
            below = value <= spec['minimum'] if lower else value < spec['minimum']
            above = value >= spec['maximum'] if upper else value > spec['maximum']
            if below or above:
                interval = (
                    ('(' if lower else '[')
                    + f"{spec['minimum']}, {spec['maximum']}"
                    + (')' if upper else ']')
                )
                raise ValueError(
                    f'analysis_parameters.{name}: number in {interval} required'
                )
        allowed[name] = value
    if allowed['alignment_sensitivity'] != 'custom':
        for name in CUSTOM_ALIGNMENT_PARAMETERS:
            if name == 'score_min':
                allowed[name] = SCORE_MIN_DEFAULTS[allowed['alignment_mode']]
            else:
                allowed[name] = PARAMETERS[name]['default']
    else:
        alignment_mode = allowed['alignment_mode']
        valid_score_min = SCORE_MIN_OPTIONS[alignment_mode]
        if allowed['score_min'] not in valid_score_min:
            raise ValueError(
                'analysis_parameters.score_min: '
                f'{allowed["score_min"]!r} is not valid for {alignment_mode}; '
                f'choose one of {valid_score_min}'
            )
    return allowed


def template(species='mouse', analysis_level='rna', quantification_mode='enrichment_comparison',
             read_layout='single_end', example=False, selection=None):
    species = _species(species, allow_non_core=selection is not None)
    if example:
        manifest = _example_manifest()
        requested = {
            'species': species,
            'analysis_level': analysis_level,
            'quantification_mode': quantification_mode,
            'read_layout': read_layout,
        }
        expected = {
            'species': manifest['species'],
            'analysis_level': manifest.get('analysis_level', 'rna'),
            'quantification_mode': manifest.get(
                'quantification_mode', 'enrichment_comparison'
            ),
            'read_layout': manifest.get('read_layout', 'single_end'),
        }
        mismatched = [
            f'{name}={requested[name]!r} (example requires {expected[name]!r})'
            for name in requested
            if requested[name] != expected[name]
        ]
        if mismatched:
            raise ValueError(
                'Example request conflicts with the validated example: '
                + '; '.join(mismatched)
            )
        design = template(
            species=expected['species'],
            analysis_level=expected['analysis_level'],
            quantification_mode=expected['quantification_mode'],
            read_layout=expected['read_layout'],
            example=False,
            selection=selection,
        )
        design.update(
            project_name=manifest.get('project_name', 'Unified General Pipeline'),
            experiment_name=manifest.get('experiment_name', ''),
            samples=[
                dict(
                    sample,
                    file_key=sample['read1_keys'][0],
                    paired_end=bool(sample.get('read2_keys')),
                    slot_id=index,
                )
                for index, sample in enumerate(manifest['samples'], 1)
            ],
            sample_source='literature-validation',
            example_mode='quick-demo',
            example_start='quantified',
            example_files={
                key: name for key, name in manifest['files'].items()
            },
        )
        return design
    settings = _mode_settings(analysis_level, quantification_mode, read_layout)
    from . import general_reference
    reference_identity = general_reference.reference_identity(species, selection)
    from .general_preprocessing import preprocessing_defaults
    design = dict(
        pipeline_id='general',
        workflow_name='Unified General Pipeline',
        execution_version=CURRENT_EXECUTION_VERSION,
        project_name='Unified General Pipeline',
        experiment_name='',
        species=species,
        species_label=reference_identity['species_label'],
        reference=reference_identity['reference'],
        reference_source=reference_identity['reference_source'],
        reference_snapshot=reference_identity['reference_snapshot'],
        reference_revision=reference_identity['reference_revision'],
        assembly=_assembly(species, selection),
        protocol='rna_enrichment',
        input_format='fastq',
        **settings,
        samples=[],
        comparisons=[],
        target_rna_types=[],
        analysis_parameters={},
        preprocessing=preprocessing_defaults(read_layout == 'paired_end'),
        sample_source=None,
        example_mode=None,
        example_start='fastq',
    )
    design['analysis_parameters'] = defaults(design)
    design['sample_schema'] = schema(
        species, allow_non_core=selection is not None, **settings
    )
    return design


def _keys(value, name):
    if value in (None, '', []):
        return []
    if isinstance(value, str):
        return [value]
    if isinstance(value, list) and all(isinstance(item, str) and item for item in value):
        return list(value)
    raise ValueError(f'{name} must be a file key or list of file keys')


def _safe_id(value, label):
    import re
    if not isinstance(value, str) or not re.fullmatch(r'[A-Za-z0-9._-]{1,100}', value) or value in {'.', '..'}:
        raise ValueError(f'{label}: use 1-100 letters, digits, dots, underscores or hyphens')
    return value


def validate(design, *, compatibility=False, selection=None):
    if not isinstance(design, dict):
        raise ValueError('design must be an object')
    if design.get('pipeline_id') != 'general':
        raise ValueError('pipeline_id must be general')
    _species(
        design.get('species'),
        allow_non_core=selection is not None or compatibility,
    )
    settings = _mode_settings(
        design.get('analysis_level'), design.get('quantification_mode'), design.get('read_layout')
    )
    design.update(settings)
    if design.get('protocol') != 'rna_enrichment':
        raise ValueError('protocol must be rna_enrichment for RNA-level analysis')
    if design.get('input_format', 'fastq') != 'fastq':
        raise ValueError('input_format must be fastq')
    design['input_format'] = 'fastq'
    from . import general_reference
    reference_identity = general_reference.reference_identity(design['species'], selection)
    design['species_label'] = reference_identity['species_label']
    design['reference'] = reference_identity['reference']
    design['reference_source'] = reference_identity['reference_source']
    design['reference_snapshot'] = reference_identity['reference_snapshot']
    design['reference_revision'] = reference_identity['reference_revision']
    design['assembly'] = _assembly(design['species'], selection)
    execution_version = infer_execution_version(design)
    if compatibility:
        if execution_version == CUTADAPT_EM_LEGACY_EXECUTION_VERSION:
            raise ValueError(
                'execution_version: cutadapt-em-v1 is retained for saved-result '
                'reading only; its exact read-name, UMI and internal-identity '
                'executor is unavailable'
            )
        if execution_version not in {
            CURRENT_EXECUTION_VERSION,
            LEGACY_PRIMARY_EXECUTION_VERSION,
        }:
            raise ValueError(
                f'execution_version: no historical executor is available for {execution_version!r}'
            )
    else:
        execution_version = require_current_execution_version(design)
    design['execution_version'] = execution_version
    if any(
        name in design.get('analysis_parameters', {})
        for name in ('minimum_length', 'quality_phred', 'quality_percent')
    ) and execution_version != LEGACY_PRIMARY_EXECUTION_VERSION:
        raise ValueError(
            'analysis_parameters legacy filtering fields require '
            f'execution_version={LEGACY_PRIMARY_EXECUTION_VERSION}'
        )
    if design.get('sample_source') == 'literature-validation':
        example_mode = design.get('example_mode', 'quick-demo')
        if example_mode not in ('quick-demo', 'de-novo'):
            raise ValueError('Select Quick demo or De novo run')
        design['example_mode'] = example_mode
        design['example_start'] = 'quantified' if example_mode == 'quick-demo' else 'fastq'
    elif design.get('sample_source') not in (None, ''):
        raise ValueError('Unknown example source')
    else:
        design['example_mode'] = None
        design['example_start'] = 'fastq'
    design['workflow_name'] = 'Unified General Pipeline'
    experiment = design.get('experiment_name', '')
    if experiment is None:
        experiment = ''
    if not isinstance(experiment, str) or len(experiment.strip()) > 120:
        raise ValueError('experiment_name must contain at most 120 characters')
    design['experiment_name'] = experiment.strip()
    if design.get('project_name') is None:
        design['project_name'] = ''
    if not isinstance(design['project_name'], str):
        raise ValueError('project_name must be a string when supplied')
    if not design['project_name'].strip():
        design['project_name'] = design['experiment_name'] or 'Unified General Pipeline'
    types = design.get('target_rna_types', [])
    if not isinstance(types, list) or any(not isinstance(item, str) or not item for item in types):
        raise ValueError('target_rna_types must be a list of RNA type names')
    supported = set(supported_rna_types(design['species'], selection))
    if types and supported and not set(types) <= supported:
        raise ValueError('target_rna_types contains a type unavailable for the selected species')
    design['target_rna_types'] = list(dict.fromkeys(types))
    from .general_preprocessing import preprocessing_defaults, validate_preprocessing
    paired = settings['read_layout'] == 'paired_end'
    if execution_version == LEGACY_PRIMARY_EXECUTION_VERSION:
        if design.get('preprocessing') is not None:
            raise ValueError(
                'legacy-primary-v1 cannot carry a Cutadapt preprocessing configuration'
            )
    else:
        if design.get('preprocessing') is None:
            raise ValueError(
                f'execution_version {execution_version} requires preprocessing; '
                'legacy configurations cannot be silently migrated'
            )
        design['preprocessing'] = validate_preprocessing(
            design.get('preprocessing'),
            paired,
        )
    samples = design.get('samples')
    if not isinstance(samples, list) or not samples:
        raise ValueError('At least one biological library is required')
    seen_samples, seen_keys, biological = set(), set(), set()
    normalized = []
    for index, raw in enumerate(samples, 1):
        if not isinstance(raw, dict):
            raise ValueError('Each sample must be an object')
        sample = dict(raw)
        sample['sample_id'] = _safe_id(sample.get('sample_id'), 'sample_id')
        sample['group_id'] = _safe_id(sample.get('group_id'), 'group_id')
        if sample['sample_id'].casefold() in seen_samples:
            raise ValueError(f'Duplicate sample_id: {sample["sample_id"]}')
        seen_samples.add(sample['sample_id'].casefold())
        condition = str(sample.get('condition') or '').strip().casefold()
        _choice('condition', condition, mode_conditions(settings['quantification_mode']))
        sample['condition'] = condition
        replicate = sample.get('replicate_id') or f'auto-{index}'
        sample['replicate_id'] = _safe_id(replicate, 'replicate_id')
        sample['run_id'] = _safe_id(sample.get('run_id') or sample['sample_id'], 'run_id')
        read1 = _keys(sample.get('read1_keys') or sample.get('read1') or sample.get('file_key'), 'read1_keys')
        read2 = _keys(sample.get('read2_keys') or sample.get('read2'), 'read2_keys')
        if len(read1) != 1:
            raise ValueError(f'{sample["sample_id"]}: supply one FASTQ file key per library and read end')
        if settings['read_layout'] == 'paired_end' and len(read2) != 1:
            raise ValueError(f'{sample["sample_id"]}: paired-end analysis requires R1 and R2')
        if settings['read_layout'] == 'single_end' and read2:
            raise ValueError(f'{sample["sample_id"]}: single-end analysis cannot contain R2')
        for key in [*read1, *read2]:
            _safe_id(key, 'FASTQ file key')
            if key in seen_keys:
                raise ValueError(f'Duplicate FASTQ file key: {key}')
            seen_keys.add(key)
        sample['read1_keys'], sample['read2_keys'] = read1, read2
        sample['paired_end'] = bool(read2)
        sample['file_key'] = read1[0]
        sample['sample_key'] = '|'.join((sample['sample_id'], sample['group_id'], sample['condition'],
                                         sample['replicate_id']))
        identity = (sample['group_id'], sample['condition'], sample['replicate_id'])
        if identity in biological:
            raise ValueError('Group, condition and replicate must identify one biological library')
        biological.add(identity)
        normalized.append(sample)
    design['samples'] = normalized
    groups = defaultdict(list)
    for sample in normalized:
        groups[sample['group_id']].append(sample)
    if settings['quantification_mode'] == 'abundance_detection':
        unexpected = sorted({sample['condition'] for sample in normalized} - {'input'})
        if unexpected:
            raise ValueError('Abundance Detection accepts Input libraries only')
    comparisons = []
    if settings['quantification_mode'] == 'enrichment_comparison':
        for group, members in groups.items():
            conditions = {sample['condition'] for sample in members}
            if 'enriched' not in conditions:
                raise ValueError(f'{group}: enrichment comparison requires enriched libraries')
            if 'input' not in conditions:
                raise ValueError(f'{group}: enrichment comparison requires input libraries')
            baseline = 'input'
            baseline_samples = [sample['sample_id'] for sample in members
                                if sample['condition'] == baseline]
            test_samples = [sample['sample_id'] for sample in members
                            if sample['condition'] == 'enriched']
            comparisons.append(dict(group_id=group, test_condition='enriched', baseline_condition=baseline,
                                    comparison_id=f'{group}:enriched_vs_{baseline}',
                                    sample_ids={baseline: baseline_samples, 'enriched': test_samples}))
    design['comparisons'] = comparisons
    parameters = effective(design)
    if execution_version == LEGACY_PRIMARY_EXECUTION_VERSION:
        for name in ('minimum_length', 'quality_phred', 'quality_percent'):
            parameters.setdefault(name, PARAMETERS[name]['default'])
    if settings['quantification_mode'] == 'abundance_detection':
        for group, members in groups.items():
            by_condition = defaultdict(int)
            for sample in members:
                by_condition[sample['condition']] += 1
            for condition, count in by_condition.items():
                if parameters['minimum_replicates'] > count:
                    raise ValueError(
                        f'{group}/{condition}: minimum_replicates exceeds the {count} supplied biological libraries'
                    )
    design['analysis_parameters'] = parameters
    design['sample_schema'] = schema(
        design['species'],
        allow_non_core=selection is not None or compatibility,
        **settings,
    )
    design['comparison_plan'] = ([dict(
        group=entry['group_id'], scope='within_group', name=f'enriched vs {entry["baseline_condition"]}',
        method=('Pooled exact right-tail Fisher and independent BH'
                if parameters['fisher_alternative'] == 'greater'
                else 'Pooled exact two-sided Fisher and independent BH'),
        status='statistical',
        condition_counts={condition: sum(sample['condition'] == condition for sample in normalized
                                         if sample['group_id'] == entry['group_id'])
                          for condition in ('enriched', entry['baseline_condition'])},
        sample_ids={condition: entry['sample_ids'][condition]
                    for condition in (entry['baseline_condition'], entry['test_condition'])}) for entry in comparisons]
        if comparisons else [])
    if design.get('sample_source') == 'literature-validation':
        example_paths(design)
        if (design.get('example_mode') == 'quick-demo'
                and execution_version == CURRENT_EXECUTION_VERSION
                and (parameters != defaults(design)
                     or design['preprocessing'] != preprocessing_defaults(paired))):
            raise ValueError(
                'Quick demo uses the validated default parameters; choose De novo run to change them'
            )
    return design


def required_file_keys(design):
    keys = set()
    for sample in design.get('samples', []):
        keys.update(sample.get('read1_keys') or [])
        keys.update(sample.get('read2_keys') or [])
    return keys


def capabilities(design):
    level = design.get('analysis_level', 'rna')
    mode = design.get('quantification_mode')
    return dict(
        evidence_level=level,
        rt_stop=level == 'site',
        raw_quality_qc=True,
        statistical_test=('pooled_exact_fisher_bh' if mode == 'enrichment_comparison'
                          else 'inclusive_count_rpm_tpm_abundance'),
        missing_evidence=[],
    )


def configuration(design, input_files=None, selection=None):
    design = validate(dict(design), selection=selection)
    pipeline_digest, sources = _source_identity()
    reference_manifest = [
        dict(role=role, sha256=sha256(path))
        for role, path in reference_assets(design['species'], selection).items()
    ]
    reference_manifest_sha256 = hashlib.sha256(
        json.dumps(reference_manifest, sort_keys=True, separators=(',', ':')).encode('utf-8')
    ).hexdigest()
    return dict(
        schema_version='2.0',
        execution_version=design['execution_version'],
        primary_alignments_only=(
            design['execution_version'] == LEGACY_PRIMARY_EXECUTION_VERSION
        ),
        analysis=design.get('experiment_name') or design.get('project_name') or 'Unified General Pipeline',
        route=design['analysis_level'],
        reference=design['reference'],
        reference_source=design['reference_source'],
        reference_snapshot=design['reference_snapshot'],
        reference_revision=design['reference_revision'],
        reference_manifest_sha256=reference_manifest_sha256,
        pipeline_version=pipeline_digest[:12],
        pipeline_sha256=pipeline_digest,
        source_sha256=sources,
        workflow_sha256=sha256(Path(__file__)),
        analysis_parameters=effective(design),
        design=design,
        input_files=input_files or {},
    )


def _config_paths(design, paths, selection=None):
    input_paths = {}
    for key, value in paths.items():
        if isinstance(value, list):
            input_paths[key] = [str(Path(item).resolve()) for item in value]
        else:
            input_paths[key] = str(Path(value).resolve())
    reference_paths = {role: str(path.resolve())
                       for role, path in reference_files(
                           design['species'], selection
                       ).items()}
    return input_paths, reference_paths


def make_config(job_dir, design, paths, selection=None):
    design = validate(dict(design), selection=selection)
    job_dir = Path(job_dir)
    input_paths, reference_paths = _config_paths(design, paths, selection)
    for sample in design['samples']:
        for key in [*sample['read1_keys'], *sample['read2_keys']]:
            if key not in input_paths:
                raise ValueError(f'Missing input path for file key: {key}')
    provenance = dict(
        pipeline_id='general',
        pipeline_version=configuration(design, selection=selection)['pipeline_version'],
        pipeline_sha256=configuration(design, selection=selection)['pipeline_sha256'],
        execution_version=design['execution_version'],
        primary_alignments_only=(
            design['execution_version'] == LEGACY_PRIMARY_EXECUTION_VERSION
        ),
        reference=design['reference'],
        reference_source=design['reference_source'],
        reference_snapshot=design['reference_snapshot'],
        reference_revision=design['reference_revision'],
        reference_manifest_sha256=configuration(
            design, selection=selection
        )['reference_manifest_sha256'],
        reference_assets={role: dict(path=str(Path(path).resolve()), sha256=sha256(path))
                          for role, path in reference_paths.items()
                          if Path(path).is_file()},
        source_sha256=source_fingerprints(),
    )
    payload = dict(
        pipeline_id='general', design=design, files=input_paths, reference_files=reference_paths,
        output_dir=str((job_dir / 'analysis').resolve()), web_provenance=provenance,
    )
    target = job_dir / 'config.yaml'
    target.write_text(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding='utf-8')
    _json(
        job_dir / 'configuration.json',
        configuration(design, input_files=input_paths, selection=selection),
    )
    return target


class GeneralSubmissionEntry:
    """Small adapter used by submission, review and worker dispatch."""

    def __init__(self):
        self.base = ROOT
        self.raw = self

    def template(self, pipeline_id='general', species=None, example=False, **kwargs):
        if pipeline_id != 'general':
            raise ValueError('The selected entry only provides the general workflow')
        return template(species=species or 'mouse', example=example, **kwargs)

    def validate(self, design, selection=None):
        return validate(design, selection=selection)

    def effective(self, design):
        return effective(design)

    def configuration(self, design, input_files=None, selection=None):
        return configuration(design, input_files, selection=selection)

    def make_config(self, directory, design, paths, selection=None):
        return make_config(directory, design, paths, selection=selection)

    def example_paths(self, design=None):
        return example_paths(design)

    def example_files(self, pipeline_id, species):
        if pipeline_id != 'general':
            raise ValueError('The selected entry only provides general examples')
        return example_files(species)

    @property
    def inputs(self):
        return inputs()


def submission_entry():
    return GeneralSubmissionEntry()


def _normalize_benchmark_reference(raw, case_dir):
    role_map = {
        'target_fasta': 'rna_fasta', 'target_metadata': 'metadata',
        'genome_fasta': 'genome_fasta', 'annotation_bed': 'annotation_bed',
        'site_metadata': 'metadata', 'metadata': 'metadata', 'rna_fasta': 'rna_fasta',
        'reference_catalog': 'reference_catalog', 'rna_coordinates': 'rna_coordinates',
    }
    result = {}
    for role, value in raw.items():
        target = role_map.get(role)
        if target:
            path = Path(value)
            result[target] = str((path if path.is_absolute() else case_dir / path).resolve())
    return result


def run_benchmark_case(case_manifest, suite_root=None, output_dir=None):
    manifest_path = Path(case_manifest).resolve()
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    case_dir = manifest_path.parent
    design = dict(
        pipeline_id='general', species=manifest.get('species', 'human'),
        analysis_level=manifest['analysis_level'],
        quantification_mode=manifest['quantification_mode'],
        read_layout=manifest['read_layout'],
        protocol=manifest.get('protocol', 'rna_enrichment' if manifest['analysis_level'] == 'rna' else 'rt_stop'),
        input_format='fastq', reference='benchmark-subset',
        reference_source='custom', assembly=manifest.get('assembly', 'GRCh38'),
        analysis_parameters=dict(manifest.get('analysis_parameters', {})),
        target_rna_types=list(manifest.get('target_rna_types', [])),
        samples=[], comparisons=manifest.get('comparisons', []),
    )
    files = {}
    for sample in manifest['samples']:
        read1 = str((case_dir / sample['read1']).resolve())
        read2 = str((case_dir / sample['read2']).resolve()) if sample.get('read2') else None
        key1, key2 = f"{sample['sample_id']}_R1", f"{sample['sample_id']}_R2"
        files[key1] = read1
        row = dict(sample, read1_keys=[key1], read2_keys=[])
        if read2:
            files[key2] = read2
            row['read2_keys'] = [key2]
        design['samples'].append(row)
    references = _normalize_benchmark_reference(manifest['reference'], case_dir)
    if design['reference_source'] != 'custom':
        design['reference'] = REFERENCE
    design['reference_source'] = 'unified'
    design['assembly'] = manifest.get('assembly', 'GRCh38')
    destination = Path(output_dir or (case_dir / 'result')).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    result = _run_task(destination, design, files, references, allow_external_reference=True)
    # Mirror the public result products at the adapter root for easy inspection.
    for name in ('candidates.tsv', 'evidence.tsv', 'signals.tsv', 'qc.tsv',
                 'comparison-status.json', 'candidate-annotations.json', 'summary.json'):
        source = destination / 'analysis/result' / name
        if source.is_file():
            shutil.copy2(source, destination / name)
    return result


def _bowtie2_binary(name):
    from .general_tools import resolve
    return str(resolve(name))


@lru_cache(maxsize=8)
def _bowtie_version():
    try:
        text = subprocess.check_output([_bowtie2_binary('bowtie2'), '--version'], text=True, stderr=subprocess.STDOUT)
        match = re.search(r'bowtie2(?:-align-[a-z])?\s+version\s+(\d+\.\d+(?:\.\d+)?)', text, re.IGNORECASE)
        return f'bowtie2 version {match.group(1)}' if match else 'unavailable'
    except Exception:
        return 'unavailable'


def _fasta_sequences(path, allowed=None):
    sequences = {}
    name, chunks = None, []
    with Path(path).open(encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    sequences[name] = ''.join(chunks).upper()
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        sequences[name] = ''.join(chunks).upper()
    return sequences


def _annotation_type(row):
    return (row.get('biotype') or row.get('rna_type')
            or row.get('canonical_rna_type') or '')


def _annotation_provider(row):
    return (row.get('source_provider') or row.get('databases')
            or row.get('expert_db') or '')


def _coordinate_occurrence(row, assembly):
    if row.get('location_kind') not in (None, '', 'genomic'):
        return None
    chrom = str(row.get('chrom') or '').strip()
    strand = str(row.get('strand') or '').strip()
    start = next((row.get(key) for key in
                  ('annotation_start_0', 'start_0', 'start')
                  if row.get(key) not in (None, '')), None)
    end = next((row.get(key) for key in
                ('annotation_end_0', 'end_exclusive', 'end')
                if row.get(key) not in (None, '')), None)
    try:
        start, end = int(start), int(end)
    except (TypeError, ValueError):
        return None
    if not chrom or start < 0 or end <= start or strand not in {'+', '-'}:
        return None
    occurrence = dict(
        annotation_id=(row.get('annotation_record_id') or row.get('annotation_id')
                       or row.get('source_reference_id') or ''),
        chrom=chrom, start=start, end=end, strand=strand,
        assembly=row.get('assembly') or assembly,
    )
    for key in ('annotation_coordinate', 'location_scope', 'source', 'source_provider'):
        if row.get(key):
            occurrence[key] = row[key]
    return occurrence


def _annotation_key(row):
    return (row.get('transcript_id') or row.get('rna_id') or row.get('feature_key')
            or row.get('reference_id')
            or (f"RNA_{row['sequence_sha256']}" if row.get('sequence_sha256') else None))


def _annotation_index(reference_paths, level, assembly=None):
    annotations = {}
    metadata_by_id = {}
    metadata_path = reference_paths.get('metadata')
    assembly = assembly or _assembly_from_reference(reference_paths)
    if level == 'site' and metadata_path:
        rows = _read_tsv(metadata_path)
        if rows and 'feature_key' in rows[0]:
            for row in rows:
                key = row['feature_key']
                occurrence = dict(
                    annotation_id=row.get('annotation_id'), chrom=row.get('chrom'),
                    start=int(row['annotation_start_0']), end=int(row['annotation_end_0']),
                    strand=row.get('strand'), rt_stop=int(row['rt_stop_coordinate_0']),
                    assembly=assembly,
                )
                annotations[key] = dict(
                    feature_key=key, primary_rna_id=row.get('primary_rna_id'), rna_name=row.get('rna_name'),
                    rna_type=row.get('rna_type'), chrom=row.get('chrom'), start=int(row['annotation_start_0']),
                    end=int(row['annotation_end_0']), strand=row.get('strand'),
                    rt_stop=int(row['rt_stop_coordinate_0']), annotation_id=row.get('annotation_id'),
                    short_name=row.get('short_name'), assembly=assembly, occurrences=[occurrence],
                    source_provider=row.get('source_provider') or row.get('databases') or '',
                    source_reference_id=row.get('source_reference_id') or row.get('primary_rna_id') or '',
                    location_reason='',
                )
            return annotations
        metadata_by_id = {
            row.get('annotation_record_id') or row.get('annotation_id'): row
            for row in rows if row.get('annotation_record_id') or row.get('annotation_id')
        }
    if level == 'rna':
        coordinates = defaultdict(list)
        coordinate_path = reference_paths.get('rna_coordinates')
        if coordinate_path and Path(coordinate_path).is_file():
            for row in _read_tsv(coordinate_path):
                for key in dict.fromkeys(
                        value for value in (row.get('reference_id'), row.get('transcript_id')) if value):
                    coordinates[key].append(row)
        rows = _read_tsv(metadata_path) if metadata_path else []
        keyed = defaultdict(list)
        for row in rows:
            key = _annotation_key(row)
            if key:
                keyed[key].append(row)
        catalog_path = reference_paths.get('reference_catalog')
        catalog_rows = _read_tsv(catalog_path) if catalog_path and Path(catalog_path).is_file() else []
        catalog_by_key = defaultdict(list)
        for row in catalog_rows:
            aliases = {
                row.get('reference_id'), row.get('transcript_id'), row.get('rna_id'),
                row.get('feature_key'), row.get('primary_rna_id'),
                row.get('source_reference_id'), _annotation_key(row),
            }
            for alias in aliases:
                if alias:
                    catalog_by_key[alias].append(row)

        def add_annotation(key, members, catalog_row=None):
            first = members[0] if members else (catalog_row or {})
            coordinate_rows = coordinates.get(key, [])
            occurrences = []
            for row in [*coordinate_rows, *members]:
                occurrence = _coordinate_occurrence(row, assembly)
                if occurrence and occurrence not in occurrences:
                    occurrences.append(occurrence)
            reasons = {
                str(row.get('reason')).strip()
                for row in coordinate_rows
                if str(row.get('reason') or '').strip()
            }
            if not occurrences and catalog_row and catalog_row.get('reason'):
                reasons.add(str(catalog_row['reason']).strip())
            if occurrences:
                location_reason = ''
            elif reasons:
                location_reason = '; '.join(sorted(reasons))
            elif coordinate_rows:
                scopes = sorted({
                    str(row.get('location_scope')).strip()
                    for row in coordinate_rows
                    if str(row.get('location_scope') or '').strip()
                })
                sources = sorted({
                    str(row.get('source')).strip()
                    for row in coordinate_rows
                    if str(row.get('source') or '').strip()
                })
                detail = '; '.join(scopes or sources)
                location_reason = (
                    'The selected RNA reference supplies no direct genomic occurrence; '
                    + (f'only {detail} is retained.' if detail
                       else 'the full RNA reference interval is retained.')
                )
            else:
                location_reason = (
                    'The selected RNA reference supplies no direct genomic occurrence '
                    'for this sequence.'
                )
            primary = (first.get('primary_rna_id') or first.get('source_reference_id')
                       or first.get('transcript_id') or first.get('reference_id') or key)
            length = (first.get('length') or first.get('sequence_length')
                      or next((row.get('sequence_length') for row in coordinate_rows
                               if row.get('sequence_length')), ''))
            provider = (_annotation_provider(first)
                        or next((_annotation_provider(row) for row in coordinate_rows
                                 if _annotation_provider(row)), ''))
            first_occurrence = occurrences[0] if occurrences else {}
            annotations[key] = dict(
                feature_key=key,
                primary_rna_id=primary,
                rna_name=(first.get('rna_name') or first.get('canonical_rna_name') or ''),
                rna_type=_annotation_type(first),
                length=int(length) if str(length).isdigit() else None,
                source_provider=provider,
                source_reference_id=(first.get('source_reference_id')
                                     or first.get('primary_rna_id')
                                     or first.get('transcript_id') or ''),
                valid_genomic_occurrences=len(occurrences),
                assembly=assembly,
                chrom=first_occurrence.get('chrom', ''),
                start=first_occurrence.get('start', ''),
                end=first_occurrence.get('end', ''),
                strand=first_occurrence.get('strand', ''),
                occurrences=occurrences,
                location_reason=location_reason,
            )

        for key, members in keyed.items():
            catalog_row = next(iter(catalog_by_key.get(key, [])), None)
            add_annotation(key, members, catalog_row=catalog_row)
        if catalog_rows:
            transcript_keys = any(
                row.get('transcript_id') or row.get('rna_id') or row.get('feature_key')
                for row in rows
            )
            for row in catalog_rows:
                if transcript_keys:
                    key = (row.get('transcript_id') or row.get('rna_id')
                           or row.get('feature_key') or row.get('reference_id'))
                else:
                    key = _annotation_key(row) or row.get('reference_id')
                if key and key not in annotations:
                    add_annotation(key, [], catalog_row=row)
        return annotations
    bed_path = reference_paths.get('annotation_bed')
    if bed_path and Path(bed_path).is_file():
        for line in Path(bed_path).read_text(encoding='utf-8').splitlines():
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 6:
                continue
            chrom, start, end, name, _score, strand = parts[:6]
            metadata = metadata_by_id.get(name, {})
            annotations[name] = dict(
                annotation_id=name, chrom=chrom, start=int(start), end=int(end),
                strand=strand,
                primary_rna_id=(metadata.get('primary_rna_id') or
                                metadata.get('source_reference_id') or name),
                rna_name=(metadata.get('rna_name') or metadata.get('canonical_rna_name') or name),
                rna_type=metadata.get('rna_type') or metadata.get('canonical_rna_type') or '',
                source_provider=metadata.get('databases') or metadata.get('source_provider') or '',
                source_reference_id=(metadata.get('source_reference_id') or
                                     metadata.get('primary_rna_id') or ''),
                assembly=assembly,
                location_reason='',
            )
    return annotations


@lru_cache(maxsize=32)
def _coordinates_assembly(path, size, modified_ns):
    del size, modified_ns
    with Path(path).open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row.get('location_kind', 'genomic') == 'genomic' and row.get('assembly'):
                return row['assembly']
    return ''


def _assembly_from_reference(reference_paths):
    path = reference_paths.get('rna_coordinates') or reference_paths.get('metadata')
    if path and Path(path).is_file():
        try:
            stat = Path(path).stat()
            value = _coordinates_assembly(str(Path(path).resolve()), stat.st_size, stat.st_mtime_ns)
            if value:
                return value
        except Exception:
            pass
    return 'GRCh38.p14'


def _site_lookup(annotations):
    intervals = defaultdict(list)
    for value in annotations.values():
        if value.get('_generated'):
            continue
        if value.get('chrom') and value.get('start') is not None and value.get('end') is not None:
            intervals[value['chrom']].append(value)
    for rows in intervals.values():
        rows.sort(key=lambda row: row['start'])
    starts = {chrom: [row['start'] for row in rows] for chrom, rows in intervals.items()}
    return intervals, starts


def _site_annotation(lookup, chrom, position, strand, design, allowed_types=None):
    intervals, starts = lookup
    rows = intervals.get(chrom, [])
    if not rows:
        return None
    index = bisect.bisect_right(starts[chrom], position)
    matches = []
    while index > 0:
        index -= 1
        row = rows[index]
        if row['end'] > position and row['strand'] == strand:
            matches.append(row)
        if row['end'] <= position and len(matches) >= 8:
            break
    if not matches:
        return None
    selected = [row for row in matches
                if not allowed_types or row.get('rna_type') in allowed_types]
    if not selected:
        return None
    first = selected[0]
    return dict(
        feature_key=f'site:{chrom}:{position}:{strand}',
        _generated=True,
        primary_rna_id=(first.get('primary_rna_id') or first.get('source_reference_id') or
                        first.get('annotation_id')),
        rna_name=first.get('rna_name') or first.get('annotation_id'),
        rna_type=first.get('rna_type') or '', chrom=chrom, start=first['start'], end=first['end'],
        strand=strand, rt_stop=position,
        annotation_id=first.get('annotation_id') or first.get('annotation_record_id'),
        source_provider=first.get('source_provider') or first.get('databases') or '',
        source_reference_id=first.get('source_reference_id') or first.get('primary_rna_id') or '',
        assembly=first.get('assembly') or design.get('assembly') or '',
        location_reason='',
        occurrences=[dict(
            annotation_id=row.get('annotation_id') or row.get('annotation_record_id'),
            chrom=chrom, start=row['start'], end=row['end'], strand=strand, rt_stop=position,
            rna_name=row.get('rna_name') or '', rna_type=row.get('rna_type') or '',
            assembly=row.get('assembly') or design.get('assembly') or '',
        ) for row in selected],
    )


def _ref_span(cigar):
    total = 0
    number = 0
    for char in cigar:
        if char.isdigit():
            number = number * 10 + int(char)
        else:
            if char in 'MDN=X':
                total += number
            number = 0
    return total


def _iter_sam_records(command, design):
    """Stream primary alignments, pairing adjacent Bowtie2 mates with one pending pair."""
    paired = design['read_layout'] == 'paired_end'
    min_mapq = design['analysis_parameters']['mapq']
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, errors='replace') as process:
        pending_qname = None
        pending_mates = {}
        from .general_alignment_records import _canonical_pair_qname, _split_internal_identity
        for line in process.stdout:
            if line.startswith('@'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 11:
                continue
            flag = int(fields[1])
            if flag & (4 | 256 | 2048):
                continue
            if int(fields[4]) < min_mapq or fields[2] == '*':
                continue
            if not paired:
                yield fields, flag
                continue
            if not (flag & 1) or not (flag & 2) or flag & 8:
                continue
            mate_flag = flag & (64 | 128)
            if mate_flag not in {64, 128}:
                raise ValueError(f'Paired Bowtie2 record lacks mate orientation: {fields[0]}')
            original_qname, internal_id = _split_internal_identity(fields[0])
            qname = internal_id or _canonical_pair_qname(original_qname, paired)
            if qname != pending_qname:
                if pending_qname is not None and set(pending_mates) == {'r1', 'r2'}:
                    yield pending_mates['r1']
                pending_qname, pending_mates = qname, {}
            mate = 'r1' if mate_flag == 64 else 'r2'
            if mate in pending_mates:
                raise ValueError(f'Duplicate primary {mate.upper()} alignment for paired fragment: {qname}')
            pending_mates[mate] = (fields, flag)
        stderr = process.stderr.read()
        code = process.wait()
    if code:
        raise RuntimeError(f'Bowtie2 failed with exit code {code}: {stderr.strip()[-1000:]}')
    if paired and pending_qname is not None and set(pending_mates) == {'r1', 'r2'}:
        yield pending_mates['r1']


def _sam_records(command, design, mapping=None):
    return list(_iter_sam_records(command, design))


def _alignment_arguments(parameters):
    sensitivity = parameters['alignment_sensitivity']
    if sensitivity != 'custom':
        option = '--' + sensitivity
        if parameters['alignment_mode'] == 'local':
            option += '-local'
        return [option]
    arguments = [
        '-D', str(parameters['align_d']),
        '-R', str(parameters['align_r']),
        '-N', str(parameters['seed_mismatches']),
        '-L', str(parameters['seed_length']),
        '-i', parameters['seed_interval'],
        '--score-min', parameters['score_min'],
    ]
    if parameters['alignment_mode'] == 'local':
        arguments.append('--local')
    return arguments


def _alignment_threads():
    raw = os.environ.get('GLYCO_GENERAL_THREADS', '1')
    if not raw.isdigit() or not 1 <= int(raw) <= 128:
        raise ValueError('GLYCO_GENERAL_THREADS must be an integer from 1 to 128')
    return int(raw)


def _align_sample(sample, files, design, index_prefix, annotations, sample_dir):
    from .general_alignment_records import SamParseStats, iter_alignment_units
    from .general_em import EMConfig, estimate_alignment_units
    from .general_preprocessing import stamp_alignment_identities

    parameters = design['analysis_parameters']
    if design.get('analysis_level') != 'rna':
        raise ValueError('Unified General Pipeline supports RNA-level quantification only')
    r1_paths = [files[key] for key in sample['read1_keys']]
    r2_paths = [files[key] for key in sample['read2_keys']]
    paired = design['read_layout'] == 'paired_end'
    stamped = stamp_alignment_identities(
        r1_paths[0],
        r2_paths[0] if paired else None,
        sample_dir,
        paired=paired,
    )
    read1 = str(stamped.read1)
    read2 = str(stamped.read2) if stamped.read2 is not None else None
    threads = _alignment_threads()
    umi = design['preprocessing']['cutadapt']['umi']
    if umi['source'] == 'none':
        umi_mode, umi_length = 'none', None
    elif umi['source'] == 'read_name':
        umi_mode, umi_length = 'read_name', int(umi['read1_length'])
    else:
        umi_mode = 'marker'
        umi_length = int(umi['read1_length']) + int(umi['read2_length'])
    command = [
        _bowtie2_binary('bowtie2'), '-x', str(index_prefix), '--no-unal', '--no-head', '--no-sq',
        '-p', str(threads), '-k', str(parameters['max_alignments']),
        '--seed', str(parameters['alignment_seed']), *_alignment_arguments(parameters),
    ]
    command.append('--sam-no-qname-trunc')
    if threads > 1:
        command.append('--reorder')
    if parameters['align_strand'] == 'forward':
        command.append('--norc')
    elif parameters['align_strand'] == 'reverse':
        command.append('--nofw')
    if not paired:
        command += ['-U', str(read1)]
    else:
        command += ['--no-mixed', '--no-discordant']
        assert read2 is not None
        command += ['-1', read1, '-2', read2]

    allowed_types = set(design.get('target_rna_types') or [])
    allowed_features = (
        {key for key in annotations if not key.startswith('site:')
         and annotations.get(key, {}).get('rna_type') in allowed_types}
        if allowed_types else None
    )
    config = EMConfig(
        weight_mode=str(parameters['em_weight_mode']),
        beta=float(parameters['em_beta']),
        gamma=float(parameters['em_gamma']),
        per_read_delta_as=int(parameters['em_per_read_delta_as']),
        per_read_top_k=int(parameters['em_per_read_top_k']),
        max_iterations=int(parameters['em_max_iterations']),
        relative_tolerance=float(parameters['em_tolerance']),
        umi_expected=umi_mode != 'none',
    )
    parsed = SamParseStats()
    unique_units = 0
    multiple_units = 0
    sample_dir = Path(sample_dir)
    log_path = sample_dir / 'bowtie2.log'
    with log_path.open('w', encoding='utf-8') as error_log:
        process = subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=error_log, text=True, errors='replace')
        try:
            assert process.stdout is not None
            units = iter_alignment_units(
                process.stdout,
                paired_end=paired,
                min_mapq=int(parameters['mapq']),
                allowed_features=allowed_features,
                umi_mode=umi_mode,
                umi_separator=str(umi.get('separator') or '_'),
                umi_length=umi_length,
                strand=str(parameters['align_strand']),
                stats=parsed,
            )

            def counted_units():
                nonlocal unique_units, multiple_units
                for unit in units:
                    if len(unit.candidates) == 1:
                        unique_units += 1
                    else:
                        multiple_units += 1
                    yield unit

            result = estimate_alignment_units(
                counted_units(),
                config=config,
                work_dir=sample_dir / 'em-work',
                shards=min(32, max(4, threads * 4)),
            )
        finally:
            if process.stdout is not None:
                process.stdout.close()
            code = process.wait()
    if code:
        detail = log_path.read_text(encoding='utf-8', errors='replace').strip()[-2000:]
        raise RuntimeError(f'Bowtie2 failed with exit code {code}: {detail}')

    counts = {feature: float(value) for feature, value in result.counts.items() if value > 0}
    mapped = parsed.units
    em_groups = int(result.qc.get('usable_groups', 0))
    umi_enabled = umi_mode != 'none'
    em_grouping_basis = (
        'umi' if umi_enabled else ('fragment' if paired else 'read')
    )
    sam = parsed.as_dict()
    if not umi_enabled:
        for name in UMI_ONLY_COUNTERS:
            sam[name] = None
    estimated_total = sum(counts.values())
    return counts, dict(
        execution_version=CURRENT_EXECUTION_VERSION,
        mapped_fragments=mapped,
        candidate_alignment_units=mapped,
        aligned_once_fragments=unique_units,
        aligned_multiple_fragments=multiple_units,
        assigned_fragments=em_groups,
        em_groups=em_groups,
        em_grouping_basis=em_grouping_basis,
        usable_umi_groups=em_groups if umi_enabled else None,
        umi_groups=em_groups if umi_enabled else None,
        estimated_molecules=estimated_total,
        raw_alignment_records=parsed.alignment_records,
        mapped_alignment_records=parsed.mapped_records,
        reported_alignment_units=parsed.alignment_units,
        units_with_internal_id=parsed.units_with_internal_id,
        units_without_internal_id=parsed.units_without_internal_id,
        filtered_mapq_records=parsed.filtered_mapq_records,
        filtered_strand_records=parsed.filtered_strand_records,
        filtered_proper_pair_records=parsed.mixed_or_discordant_records,
        valid_umi_units=parsed.valid_umi_units if umi_enabled else None,
        missing_umi_units=parsed.missing_umi_units if umi_enabled else None,
        partial_missing_umi_units=(
            parsed.partial_missing_umi_units if umi_enabled else None
        ),
        invalid_umi_format_units=(
            parsed.invalid_umi_format_units if umi_enabled else None
        ),
        conflicting_umi_units=(
            parsed.conflicting_umi_units if umi_enabled else None
        ),
        identity_input=dict(fragments=stamped.fragments, marker=stamped.marker),
        em=result.qc,
        sam=sam,
        umi=dict(umi),
        command=command,
    )


def _align_sample_legacy(sample, files, design, index_prefix, annotations, sample_dir):
    """Recompute a historical primary-alignment result with legacy length/quality filters."""

    from .general_preprocessing import stamp_alignment_identities

    parameters = design['analysis_parameters']
    paired = design['read_layout'] == 'paired_end'
    stamped = stamp_alignment_identities(
        files[sample['read1_keys'][0]],
        files[sample['read2_keys'][0]] if paired else None,
        sample_dir,
        paired=paired,
    )
    command = [
        _bowtie2_binary('bowtie2'), '-x', str(index_prefix), '--no-unal', '--no-head', '--no-sq',
        '-p', str(_alignment_threads()), '-k', str(parameters['max_alignments']),
        '--seed', str(parameters['alignment_seed']), *_alignment_arguments(parameters),
        '--sam-no-qname-trunc',
    ]
    if parameters['align_strand'] == 'forward':
        command.append('--norc')
    elif parameters['align_strand'] == 'reverse':
        command.append('--nofw')
    if paired:
        assert stamped.read2 is not None
        command += [
            '--no-mixed', '--no-discordant',
            '-1', str(stamped.read1), '-2', str(stamped.read2),
        ]
    else:
        command += ['-U', str(stamped.read1)]

    allowed_types = set(design.get('target_rna_types') or [])
    counts: Counter[str] = Counter()
    assigned = 0
    for fields, _flag in _iter_sam_records(command, design):
        feature = fields[2]
        if feature not in annotations or feature.startswith('site:'):
            continue
        if allowed_types and annotations.get(feature, {}).get('rna_type') not in allowed_types:
            continue
        counts[feature] += 1
        assigned += 1
    return {feature: float(value) for feature, value in sorted(counts.items())}, dict(
        execution_version=LEGACY_PRIMARY_EXECUTION_VERSION,
        mapped_fragments=assigned,
        candidate_alignment_units=assigned,
        aligned_once_fragments=assigned,
        aligned_multiple_fragments=0,
        assigned_fragments=assigned,
        em_groups=None,
        em_grouping_basis=None,
        usable_umi_groups=None,
        umi_groups=None,
        estimated_molecules=float(assigned),
        raw_alignment_records=None,
        mapped_alignment_records=None,
        reported_alignment_units=assigned,
        valid_umi_units=None,
        missing_umi_units=None,
        partial_missing_umi_units=None,
        invalid_umi_format_units=None,
        conflicting_umi_units=None,
        identity_input=dict(fragments=stamped.fragments, marker=stamped.marker),
        em=dict(
            method='legacy-primary-counts',
            usable_groups=0,
            singleton_groups=0,
            ambiguous_groups=0,
            unique_patterns=0,
            iterations=0,
            converged=True,
            last_l1_change=0.0,
            estimated_total=float(assigned),
            conservation_error=0.0,
            parameters={},
        ),
        sam=dict(primary_alignments_only=True, units=assigned),
        umi=dict(source='none'),
        command=command,
        primary_alignments_only=True,
    )


def _prepare_index(destination, design, reference_paths, files):
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    if design['analysis_level'] == 'rna':
        fasta = Path(reference_paths['rna_fasta'])
        prefix = destination / 'rna'
        if not Path(str(prefix) + '.1.bt2').is_file():
            subprocess.run([_bowtie2_binary('bowtie2-build'), '--quiet', str(fasta), str(prefix)], check=True)
        return prefix, fasta
    prepared = reference_paths.get('genome_index')
    if prepared and Path(str(prepared) + '.1.bt2').is_file():
        return Path(prepared), Path(reference_paths['genome_fasta'])
    fasta = Path(reference_paths['genome_fasta'])
    prefix = destination / 'genome'
    if not Path(str(prefix) + '.1.bt2').is_file():
        subprocess.run([_bowtie2_binary('bowtie2-build'), '--quiet', str(fasta), str(prefix)], check=True)
    return prefix, fasta


def _bh(entries):
    total = len(entries)
    ordered = sorted(range(total), key=lambda index: entries[index][1])
    adjusted = [1.0] * total
    running = 1.0
    for rank_index in range(total - 1, -1, -1):
        source = ordered[rank_index]
        rank = rank_index + 1
        running = min(running, entries[source][1] * total / rank)
        adjusted[source] = min(1.0, running)
    return adjusted


def _fisher_pvalue(a, b, c, d, alternative):
    try:
        from scipy.stats import fisher_exact
        return float(fisher_exact([[a, b], [c, d]], alternative=alternative).pvalue)
    except Exception:
        total = a + b + c + d
        maximum = min(a + c, a + b)
        probabilities = []
        for value in range(a, maximum + 1):
            probabilities.append(math.comb(a + c, value) * math.comb(b + d, a + b - value) / math.comb(total, a + b))
        tail = min(1.0, sum(probabilities))
        if alternative == 'greater':
            return tail
        observed = math.comb(a + c, a) * math.comb(b + d, b) / math.comb(total, a + b)
        return min(1.0, sum(
            probability for value in range(max(0, (a + b) - (b + d)), maximum + 1)
            if (probability := math.comb(a + c, value) * math.comb(b + d, a + b - value) /
                    math.comb(total, a + b)) <= observed + 1e-15
        ))


def _lengths_and_types(design, reference_paths, annotations):
    lengths = {}
    if design['analysis_level'] == 'rna':
        fasta = reference_paths.get('rna_fasta')
        if fasta and Path(fasta).is_file():
            lengths = {name: len(sequence) for name, sequence in _fasta_sequences(fasta).items()}
    return lengths


def _read_fastq_record(handle):
    header = handle.readline()
    if not header:
        return None
    sequence, separator, quality = handle.readline(), handle.readline(), handle.readline()
    if not sequence or not separator.startswith('+') or not quality:
        raise ValueError('Malformed FASTQ record')
    return header, sequence, separator, quality


def _record_passes_filters(record, minimum_length, quality_phred, quality_percent):
    sequence = record[1].strip()
    quality = record[3].strip()
    if len(sequence) != len(quality):
        raise ValueError('FASTQ sequence and quality lengths differ')
    if len(sequence) < minimum_length:
        return False
    if quality_percent == 0:
        return True
    passing = sum(ord(base_quality) - 33 >= quality_phred for base_quality in quality)
    return passing * 100 >= quality_percent * len(quality)


def _scan_input(sample, files, minimum_length, quality_phred, quality_percent):
    left_path = Path(files[sample['read1_keys'][0]])
    right_path = Path(files[sample['read2_keys'][0]]) if sample.get('read2_keys') else None
    left_open = gzip.open if left_path.name.endswith('.gz') else open
    left = left_open(left_path, 'rt', encoding='ascii')
    right = None
    try:
        right_open = gzip.open if right_path and right_path.name.endswith('.gz') else open
        if right_path:
            right = right_open(right_path, 'rt', encoding='ascii')
        fragments = filtered = 0
        while left_record := _read_fastq_record(left):
            fragments += 1
            right_record = _read_fastq_record(right) if right else None
            if right and right_record is None:
                raise ValueError(f'{sample["sample_id"]}: R1/R2 fragment counts differ')
            if right:
                left_name = left_record[0].split()[0].removeprefix('@').removesuffix('/1')
                right_name = right_record[0].split()[0].removeprefix('@').removesuffix('/2')
                if left_name != right_name:
                    raise ValueError(f'{sample["sample_id"]}: R1/R2 read names differ at record {fragments}')
            left_passes = _record_passes_filters(
                left_record, minimum_length, quality_phred, quality_percent)
            right_passes = (
                _record_passes_filters(
                    right_record, minimum_length, quality_phred, quality_percent)
                if right_record else True)
            if not left_passes or not right_passes:
                filtered += 1
        if right and _read_fastq_record(right) is not None:
            raise ValueError(f'{sample["sample_id"]}: R1/R2 fragment counts differ')
        return fragments, filtered
    finally:
        left.close()
        if right:
            right.close()


def _write_filtered_fastq(
        source, destination, minimum_length, quality_phred, quality_percent):
    opener = gzip.open if Path(source).name.endswith('.gz') else open
    kept = 0
    with opener(source, 'rt', encoding='ascii') as input_handle, Path(destination).open('w', encoding='ascii', newline='') as output_handle:
        while record := _read_fastq_record(input_handle):
            if _record_passes_filters(
                    record, minimum_length, quality_phred, quality_percent):
                output_handle.writelines(record)
                kept += 1
    return kept


def _write_filtered_pair(
        left_source, right_source, left_destination, right_destination,
        minimum_length, quality_phred, quality_percent):
    left_open = gzip.open if Path(left_source).name.endswith('.gz') else open
    right_open = gzip.open if Path(right_source).name.endswith('.gz') else open
    with left_open(left_source, 'rt', encoding='ascii') as left_handle, \
            right_open(right_source, 'rt', encoding='ascii') as right_handle, \
            Path(left_destination).open('w', encoding='ascii', newline='') as left_output, \
            Path(right_destination).open('w', encoding='ascii', newline='') as right_output:
        while left_record := _read_fastq_record(left_handle):
            right_record = _read_fastq_record(right_handle)
            if right_record is None:
                raise ValueError('R1/R2 fragment counts differ while filtering')
            if (_record_passes_filters(
                    left_record, minimum_length, quality_phred, quality_percent) and
                    _record_passes_filters(
                        right_record, minimum_length, quality_phred, quality_percent)):
                left_output.writelines(left_record)
                right_output.writelines(right_record)
        if _read_fastq_record(right_handle) is not None:
            raise ValueError('R1/R2 fragment counts differ while filtering')


def _prepare_inputs(sample, files, design, sample_dir):
    sample_dir = Path(sample_dir)
    if design.get('execution_version') == LEGACY_PRIMARY_EXECUTION_VERSION:
        minimum_length = int(design['analysis_parameters']['minimum_length'])
        quality_phred = int(design['analysis_parameters']['quality_phred'])
        quality_percent = int(design['analysis_parameters']['quality_percent'])
        input_fragments, filtered_fragments = _scan_input(
            sample, files, minimum_length, quality_phred, quality_percent
        )
        paired = design['read_layout'] == 'paired_end'
        left = sample_dir / 'legacy-filtered.R1.fastq'
        right = sample_dir / 'legacy-filtered.R2.fastq' if paired else None
        if paired:
            _write_filtered_pair(
                files[sample['read1_keys'][0]],
                files[sample['read2_keys'][0]],
                left,
                right,
                minimum_length,
                quality_phred,
                quality_percent,
            )
        else:
            _write_filtered_fastq(
                files[sample['read1_keys'][0]],
                left,
                minimum_length,
                quality_phred,
                quality_percent,
            )
        metadata = {
            'schema_version': LEGACY_PRIMARY_EXECUTION_VERSION,
            'sample_id': sample.get('sample_id'),
            'read_layout': design['read_layout'],
            'cutadapt_version': None,
            'umi': {'source': 'none', 'read1_length': 0, 'read2_length': 0, 'separator': '_'},
            'passes': [],
            'legacy_filters': {
                'minimum_length': minimum_length,
                'quality_phred': quality_phred,
                'quality_percent': quality_percent,
            },
            'input_fragments': input_fragments,
            'retained_fragments': input_fragments - filtered_fragments,
            'filtered_fragments': filtered_fragments,
            'read1': str(left),
            'read2': str(right) if right is not None else None,
        }
        (sample_dir / 'preprocessing.json').write_text(
            json.dumps(metadata, ensure_ascii=False, indent=2) + '\n',
            encoding='utf-8',
        )
        return (
            str(left),
            str(right) if right is not None else None,
            input_fragments,
            filtered_fragments,
        )
    from .general_preprocessing import execute
    result = execute(sample, files, design, sample_dir)
    return (
        str(result.read1),
        str(result.read2) if result.read2 else None,
        result.input_fragments,
        result.filtered_fragments,
    )


def _quantify(
    design,
    sample_dirs,
    library_counts,
    library_totals,
    annotations,
    lengths,
    sample_metrics=None,
):
    parameters = design['analysis_parameters']
    level = design['analysis_level']
    samples = design['samples']
    group_order = list(dict.fromkeys(sample['group_id'] for sample in samples))
    grouped = len(group_order) > 1

    def candidate_identifier(feature, group):
        return f'{group}:{feature}' if grouped else feature

    def locus(annotation):
        return (f"{annotation['chrom']}:{annotation['start']}-{annotation['end']}({annotation['strand']})"
                if annotation.get('chrom') and annotation.get('start') not in (None, '')
                and annotation.get('end') not in (None, '') and annotation.get('strand') else '')

    def native_evidence(payload):
        return json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(',', ':'))

    if level == 'rna':
        all_features = {key for key in annotations if not key.startswith('site:')}
    else:
        all_features = {key for key in annotations if key.startswith('site:')}
    for counts in library_counts.values():
        all_features.update(counts)
    if level == 'site':
        for key in list(all_features):
            annotations.setdefault(key, dict(
                feature_key=key, rna_name='', rna_type='', chrom=key.split(':')[1],
                rt_stop=int(key.split(':')[2]), strand=key.split(':')[3],
                assembly=design['assembly'], occurrences=[],
            ))
    tpm_by_sample = {}
    if level == 'rna':
        for sample in samples:
            sample_id = sample['sample_id']
            rpk = {
                feature: library_counts[sample_id].get(feature, 0) /
                         max(int(lengths.get(feature) or annotations.get(feature, {}).get('length') or 1), 1)
                for feature in all_features
            }
            total_rpk = sum(rpk.values())
            tpm_by_sample[sample_id] = {
                feature: (rate / total_rpk * 1_000_000 if total_rpk else 0.0)
                for feature, rate in rpk.items()
            }
    signals = []
    for sample in samples:
        counts = library_counts[sample['sample_id']]
        total = library_totals[sample['sample_id']]
        for feature in sorted(all_features):
            count = counts.get(feature, 0)
            rpm = count / total * 1_000_000 if total else 0.0
            if level == 'rna':
                tpm = tpm_by_sample[sample['sample_id']].get(feature, 0.0)
                tpm_status = 'estimated'
            else:
                tpm, tpm_status = '', 'not_applicable'
            signals.append(dict(
                feature_key=feature, feature_id=feature, analysis_level=level,
                feature_type=annotations.get(feature, {}).get('rna_type', ''),
                sample_id=sample['sample_id'], group_id=sample['group_id'], condition=sample['condition'],
                replicate_id=sample['replicate_id'], count=count, library_total=total,
                rpm=f'{rpm:.10g}', tpm=(f'{tpm:.10g}' if level == 'rna' else ''),
                tpm_status=tpm_status,
            ))
    evidence, candidates, comparison_statuses = [], [], []
    if design['quantification_mode'] == 'enrichment_comparison':
        from .effect_size import fold_at_least, ratio_columns
        for comparison in design['comparisons']:
            group = comparison['group_id']
            test_condition = comparison['test_condition']
            base_condition = comparison['baseline_condition']
            test_samples = [sample for sample in samples if sample['group_id'] == group and sample['condition'] == test_condition]
            base_samples = [sample for sample in samples if sample['group_id'] == group and sample['condition'] == base_condition]
            test_total = sum(library_totals[sample['sample_id']] for sample in test_samples)
            base_total = sum(library_totals[sample['sample_id']] for sample in base_samples)
            test_stat_total = int(round(test_total))
            base_stat_total = int(round(base_total))
            def no_valid_umi(side_samples):
                if not sample_metrics or not side_samples:
                    return False
                entries = [sample_metrics.get(sample['sample_id'], {}) for sample in side_samples]
                umi_expected = any(
                    (entry.get('umi') or {}).get('source') not in (None, '', 'none')
                    for entry in entries
                )
                return umi_expected and all(
                    int(entry.get('valid_umi_units') or 0) == 0
                    for entry in entries
                )

            reasons = []
            if base_total <= 0:
                reasons.append(
                    'baseline/input effective molecular total is zero'
                    + (' (no valid UMI groups)' if no_valid_umi(base_samples) else '')
                )
            elif base_stat_total <= 0:
                reasons.append(
                    'baseline/input effective molecular total rounds to zero for Fisher testing'
                )
            if test_total <= 0:
                reasons.append(
                    'test/enriched effective molecular total is zero'
                    + (' (no valid UMI groups)' if no_valid_umi(test_samples) else '')
                )
            elif test_stat_total <= 0:
                reasons.append(
                    'test/enriched effective molecular total rounds to zero for Fisher testing'
                )
            status_payload = dict(
                comparison_id=comparison['comparison_id'],
                group_id=group,
                name=comparison.get('name', ''),
                baseline_condition=base_condition,
                test_condition=test_condition,
                baseline_library_total=base_total,
                test_library_total=test_total,
                baseline_statistical_total=base_stat_total,
                test_statistical_total=test_stat_total,
                status='unavailable' if reasons else 'statistical',
                reason='; '.join(reasons),
            )
            comparison_statuses.append(status_payload)
            if reasons:
                reason = status_payload['reason']
                evidence.append(dict(
                    feature_key='', feature_id='', candidate_id='', site='',
                    analysis_level=level, feature_type='', group_id=group,
                    comparison_id=comparison['comparison_id'], condition='',
                    baseline_condition=base_condition, test_condition=test_condition,
                    baseline_count='', test_count='',
                    baseline_library_total=base_total, test_library_total=test_total,
                    baseline_rpm='', test_rpm='', fold_change='',
                    fold_change_status='not_comparable', log2fc='',
                    p_value='', fdr='', candidate='false', count='',
                    library_total='', rpm='', tpm='', tpm_status='',
                    passing_replicates='', library_count='', passing_sample_ids='',
                    comparison_status='unavailable', comparison_reason=reason,
                    native_result=native_evidence(dict(
                        comparison_id=comparison['comparison_id'],
                        group_id=group,
                        baseline_condition=base_condition,
                        test_condition=test_condition,
                        baseline_library_total=base_total,
                        test_library_total=test_total,
                        baseline_statistical_total=base_stat_total,
                        test_statistical_total=test_stat_total,
                        status='unavailable',
                        reason=reason,
                    )),
                ))
                continue
            eligible, pvalues = [], []
            for feature in sorted(all_features):
                test_count = sum(library_counts[sample['sample_id']].get(feature, 0) for sample in test_samples)
                base_count = sum(library_counts[sample['sample_id']].get(feature, 0) for sample in base_samples)
                if test_count >= parameters['minimum_count'] or base_count >= parameters['minimum_count']:
                    test_stat = int(round(test_count))
                    base_stat = int(round(base_count))
                    pvalue = _fisher_pvalue(
                        test_stat, max(0, test_stat_total - test_stat),
                        base_stat, max(0, base_stat_total - base_stat),
                        parameters['fisher_alternative'],
                    )
                    eligible.append((feature, test_count, base_count, test_stat, base_stat, pvalue))
            adjusted = _bh([(feature, pvalue) for feature, _test, _base, _test_stat, _base_stat, pvalue in eligible])
            for index, (feature, test_count, base_count, test_stat, base_stat, pvalue) in enumerate(eligible):
                fdr = adjusted[index]
                test_rpm = test_count / test_total * 1_000_000 if test_total else 0.0
                base_rpm = base_count / base_total * 1_000_000 if base_total else 0.0
                pseudocount = parameters['pseudocount']
                columns = ratio_columns(
                    [test_rpm + pseudocount], [base_rpm + pseudocount])
                fold_status = str(columns['fold_change_status'][0])
                fold_value = float(columns['fold'][0])
                log2_value = float(columns['ratio_log2fc'][0])
                fold = (f'{fold_value:.10g}' if fold_status == 'finite' and math.isfinite(fold_value)
                        else '0' if fold_status == 'unbounded_decrease' else '')
                log2fc = f'{log2_value:.10g}' if fold_status == 'finite' and math.isfinite(log2_value) else ''
                passes_fold = bool(fold_at_least(columns, parameters['minimum_rpm_fold'])[0])
                significance_filter = parameters['significance_filter']
                passes_significance = (
                    significance_filter == 'none' or
                    (significance_filter == 'fdr' and
                     fdr < parameters['significance_cutoff']) or
                    (significance_filter == 'p_value' and
                     pvalue < parameters['significance_cutoff']))
                selected = passes_fold and passes_significance
                identifier = candidate_identifier(feature, group)
                sample_counts = {
                    sample['sample_id']: library_counts[sample['sample_id']].get(feature, 0)
                    for sample in [*base_samples, *test_samples]
                }
                evidence.append(dict(
                    feature_key=feature, feature_id=feature, candidate_id=identifier,
                    site=(feature if level == 'site' else ''), analysis_level=level,
                    feature_type=annotations.get(feature, {}).get('rna_type', ''),
                    group_id=group, comparison_id=comparison['comparison_id'], condition='',
                    baseline_condition=base_condition, test_condition=test_condition,
                    baseline_count=base_count, test_count=test_count,
                    baseline_library_total=base_total, test_library_total=test_total,
                    baseline_rpm=f'{base_rpm:.10g}', test_rpm=f'{test_rpm:.10g}',
                    fold_change=(fold if fold_status == 'finite' else ''),
                    fold_change_status=fold_status, log2fc=log2fc,
                    p_value=f'{pvalue:.10g}', fdr=f'{fdr:.10g}',
                    candidate='true' if selected else 'false',
                    comparison_status='statistical', comparison_reason='',
                    native_result=native_evidence(dict(
                        feature_id=feature, site=(feature if level == 'site' else ''),
                        baseline_condition=base_condition, test_condition=test_condition,
                        baseline_count=base_count, test_count=test_count,
                        baseline_statistical_count=base_stat,
                        test_statistical_count=test_stat,
                        rounding_rule='nearest_even',
                        purified_count=test_count, input_count=base_count,
                        purified_RPM=test_rpm, input_RPM=base_rpm,
                        ratio_purified_RPM=test_rpm + parameters['pseudocount'],
                        ratio_input_RPM=base_rpm + parameters['pseudocount'],
                        pseudocount=parameters['pseudocount'],
                        baseline_library_total=base_total, test_library_total=test_total,
                        fold=fold_value if fold_status == 'finite' and math.isfinite(fold_value)
                        else 0.0 if fold_status == 'unbounded_decrease' else None,
                        ratio_log2fc=log2_value if fold_status == 'finite' and math.isfinite(log2_value) else None,
                        fold_change_status=fold_status, p_value=pvalue, fdr=fdr,
                        sample_counts=sample_counts,
                    )),
                ))
                if selected:
                    annotation = annotations.get(feature, {})
                    rna_id = (feature if level == 'rna' else
                              annotation.get('primary_rna_id') or
                              annotation.get('source_reference_id') or '')
                    candidates.append(dict(
                        feature_key=feature, candidate_id=identifier, rna_id=rna_id,
                        rna_name=annotation.get('rna_name') or '', rna_type=annotation.get('rna_type') or '',
                        group_id=group, comparison_id=comparison['comparison_id'], condition='',
                        chrom=annotation.get('chrom') or '', start=annotation.get('start') or '',
                        end=annotation.get('end') or '', strand=annotation.get('strand') or '',
                        rt_stop=annotation.get('rt_stop', ''), annotation_locus=locus(annotation),
                        count=test_count, baseline_count=base_count, library_total=test_total,
                        rpm=f'{test_rpm:.10g}', tpm='', fold_change=(fold if fold_status == 'finite' else ''),
                        fold_change_status=fold_status, log2fc=log2fc,
                        p_value=f'{pvalue:.10g}', fdr=f'{fdr:.10g}',
                        assembly=design['assembly'], analysis_level=level,
                    ))
    else:
        groups = defaultdict(list)
        for sample in samples:
            groups[(sample['group_id'], sample['condition'])].append(sample)
        selected_conditions = defaultdict(list)
        for (group, condition), members in groups.items():
            totals = {sample['sample_id']: library_totals[sample['sample_id']] for sample in members}
            for feature in sorted(all_features):
                counts = {sample['sample_id']: library_counts[sample['sample_id']].get(feature, 0) for sample in members}
                rpms = {sample_id: count / totals[sample_id] * 1_000_000 if totals[sample_id] else 0.0
                        for sample_id, count in counts.items()}
                total_count = sum(counts.values())
                total_library = sum(totals.values())
                pooled_rpm = total_count / total_library * 1_000_000 if total_library else 0.0
                tpms = {sample_id: tpm_by_sample[sample_id].get(feature, 0.0) for sample_id in counts} if level == 'rna' else {}
                mean_tpm = sum(tpms.values()) / max(len(tpms), 1) if tpms else ''
                passing = []
                for sample in members:
                    sample_id = sample['sample_id']
                    count_ok = counts[sample_id] >= parameters['minimum_count']
                    rpm_ok = rpms[sample_id] >= parameters['minimum_rpm']
                    tpm_ok = True if level == 'site' else tpms[sample_id] >= parameters['minimum_tpm']
                    if count_ok and rpm_ok and tpm_ok:
                        passing.append(sample_id)
                selected = len(passing) >= parameters['minimum_replicates']
                identifier = candidate_identifier(feature, group)
                evidence.append(dict(
                    feature_key=feature, feature_id=feature, candidate_id=identifier,
                    site=(feature if level == 'site' else ''), analysis_level=level,
                    feature_type=annotations.get(feature, {}).get('rna_type', ''),
                    group_id=group, comparison_id='', condition=condition,
                    baseline_condition='', test_condition='', baseline_count='', test_count='',
                    baseline_library_total='', test_library_total='',
                    baseline_rpm='', test_rpm='', fold_change='', fold_change_status='not_applicable',
                    log2fc='', p_value='', fdr='', candidate='true' if selected else 'false',
                    count=total_count, library_total=total_library, rpm=f'{pooled_rpm:.10g}',
                    tpm=(f'{mean_tpm:.10g}' if level == 'rna' else ''),
                    tpm_status='not_applicable' if level == 'site' else 'estimated',
                    passing_replicates=len(passing), library_count=len(members),
                    passing_sample_ids=','.join(passing),
                    comparison_status='not_applicable', comparison_reason='',
                    native_result=native_evidence(dict(
                        feature_id=feature, site=(feature if level == 'site' else ''),
                        condition=condition, count=total_count, library_total=total_library,
                        rpm=pooled_rpm, passing_replicates=len(passing), library_count=len(members),
                        passing_sample_ids=passing, sample_counts=counts,
                    )),
                ))
                if selected:
                    selected_conditions[(group, feature)].append(condition)
        group_rank = {group: index for index, group in enumerate(group_order)}
        for group, feature in sorted(selected_conditions, key=lambda item: (group_rank[item[0]], item[1])):
            conditions = selected_conditions[(group, feature)]
            group_samples = [sample for sample in samples if sample['group_id'] == group]
            total_count = sum(library_counts[sample['sample_id']].get(feature, 0) for sample in group_samples)
            total_library = sum(library_totals[sample['sample_id']] for sample in group_samples)
            pooled_rpm = total_count / total_library * 1_000_000 if total_library else 0.0
            mean_tpm = (sum(tpm_by_sample[sample['sample_id']].get(feature, 0.0) for sample in group_samples) /
                        max(len(group_samples), 1)) if level == 'rna' else ''
            annotation = annotations.get(feature, {})
            rna_id = (feature if level == 'rna' else
                      annotation.get('primary_rna_id') or
                      annotation.get('source_reference_id') or '')
            candidates.append(dict(
                feature_key=feature, candidate_id=candidate_identifier(feature, group),
                rna_id=rna_id, rna_name=annotation.get('rna_name') or '',
                rna_type=annotation.get('rna_type') or '', group_id=group,
                comparison_id='', condition=','.join(conditions), passing_conditions=','.join(conditions),
                chrom=annotation.get('chrom') or '', start=annotation.get('start') or '',
                end=annotation.get('end') or '', strand=annotation.get('strand') or '',
                rt_stop=annotation.get('rt_stop', ''), annotation_locus=locus(annotation),
                count=total_count, baseline_count='', library_total=total_library,
                rpm=f'{pooled_rpm:.10g}', tpm=(f'{mean_tpm:.10g}' if level == 'rna' else ''),
                fold_change='', fold_change_status='not_applicable', log2fc='', p_value='', fdr='',
                assembly=design['assembly'], analysis_level=level,
            ))
    return signals, evidence, candidates, comparison_statuses


def _annotation_rows(candidates, annotations, design, lengths=None):
    rows = []
    for candidate in candidates:
        value = annotations.get(candidate['feature_key'], {})
        occurrences = value.get('occurrences') or []
        length = value.get('length')
        if not length and lengths:
            length = lengths.get(candidate['feature_key'])
        if not length and (str(value.get('start', '')).isdigit() and str(value.get('end', '')).isdigit()):
            length = int(value['end']) - int(value['start'])
        location_reason = value.get('location_reason') or ''
        if not value.get('chrom') and not location_reason:
            location_reason = ('The selected reference bundle does not supply an exact genomic '
                               'annotation for this candidate.')
        rows.append(dict(
            feature_key=candidate['feature_key'],
            candidate_id=candidate['candidate_id'],
            reference_ids=[value.get('primary_rna_id')] if value.get('primary_rna_id') else [],
            rna_name=value.get('rna_name') or '',
            rna_type=value.get('rna_type') or '',
            alternate_reference_ids=sorted({
                item.get('annotation_id') for item in occurrences
                if item.get('annotation_id') and item.get('annotation_id') != value.get('primary_rna_id')
            }),
            alternate_rna_names=[],
            length=length or '',
            length_basis='RNA sequence length' if design['analysis_level'] == 'rna' else 'Annotation interval length',
            source_provider=value.get('source_provider') or '',
            source_reference_id=value.get('source_reference_id') or '',
            chrom=value.get('chrom') or candidate.get('chrom') or '',
            start=value.get('start') if value.get('start') is not None else candidate.get('start', ''),
            end=value.get('end') if value.get('end') is not None else candidate.get('end', ''),
            strand=value.get('strand') or candidate.get('strand') or '',
            rt_stop=value.get('rt_stop', candidate.get('rt_stop', '')),
            assembly=value.get('assembly') or design['assembly'],
            location_scope='genomic' if value.get('chrom') else 'unresolved',
            location_reason=location_reason,
            occurrences=occurrences,
        ))
    return rows


def _write_results(destination, design, sample_dirs, library_counts, library_totals, input_totals,
                   range_metrics, annotations, lengths, reference_paths):
    result_dir = destination / 'analysis/result'
    result_dir.mkdir(parents=True, exist_ok=True)
    native_dir = destination / 'analysis/native'
    native_dir.mkdir(parents=True, exist_ok=True)
    signals, evidence, candidates, comparison_statuses = _quantify(
        design,
        sample_dirs,
        library_counts,
        library_totals,
        annotations,
        lengths,
        sample_metrics=range_metrics,
    )
    signal_columns = ['feature_key', 'feature_id', 'analysis_level', 'feature_type', 'sample_id', 'group_id',
                      'condition', 'replicate_id', 'count', 'library_total', 'rpm', 'tpm', 'tpm_status']
    evidence_columns = ['candidate_id', 'feature_key', 'feature_id', 'site', 'analysis_level', 'feature_type',
                        'group_id', 'comparison_id', 'condition', 'baseline_condition', 'test_condition',
                        'baseline_count', 'test_count', 'baseline_library_total', 'test_library_total',
                        'baseline_rpm', 'test_rpm', 'fold_change', 'fold_change_status', 'log2fc',
                        'p_value', 'fdr', 'candidate', 'count', 'library_total', 'rpm', 'tpm', 'tpm_status',
                        'passing_replicates', 'library_count', 'passing_sample_ids',
                        'comparison_status', 'comparison_reason', 'native_result']
    candidate_columns = ['candidate_id', 'feature_key', 'rna_id', 'rna_name', 'rna_type', 'group_id',
                         'comparison_id', 'condition', 'passing_conditions', 'chrom', 'start', 'end', 'strand', 'rt_stop',
                         'annotation_locus', 'count',
                         'baseline_count', 'library_total', 'rpm', 'tpm', 'fold_change', 'fold_change_status',
                         'log2fc', 'p_value', 'fdr', 'assembly', 'analysis_level']
    qc_columns = [
        'sample_id', 'group_id', 'condition', 'execution_version', 'primary_alignments_only',
        'raw_input_reads', 'raw_input_fragments', 'preprocessing_filtered_fragments',
        'retained_fragments', 'sam_alignment_records', 'mapped_sam_records_after_mapq',
        'alignment_units_after_mapq', 'filtered_mapq_records', 'filtered_strand_records',
        'filtered_proper_pair_records', 'valid_umi_units', 'missing_umi_units',
        'partial_missing_umi_units', 'invalid_umi_format_units', 'conflicting_umi_units',
        'candidate_alignment_units', 'unique_candidate_units', 'multi_candidate_units',
        'em_groups', 'em_grouping_basis', 'em_iterations',
        'em_convergence_tolerance', 'em_last_l1_change', 'em_conservation_error',
        'usable_umi_groups', 'ambiguous_groups', 'estimated_molecules',
        'retained_without_candidate_alignment', 'em_converged',
        'input_fragments', 'mapped_fragments', 'unaligned_fragments', 'assigned_fragments',
        'umi_groups',
    ]
    _write_tsv(result_dir / 'signals.tsv', signal_columns, signals)
    _write_tsv(result_dir / 'evidence.tsv', evidence_columns, evidence)
    _write_tsv(result_dir / 'candidates.tsv', candidate_columns, candidates)
    _json(result_dir / 'comparison-status.json', dict(
        schema_version=1,
        comparisons=comparison_statuses,
    ))
    _json(native_dir / 'cohort/comparison-status.json', dict(
        schema_version=1,
        comparisons=comparison_statuses,
    ))
    qc_rows = []
    for sample in design['samples']:
        sample_id = sample['sample_id']
        metrics = range_metrics[sample_id]
        aligned_input = int(metrics['retained_fragments'])
        mapped = int(metrics.get('candidate_alignment_units', metrics['mapped_fragments']))
        execution_version = metrics.get(
            'execution_version',
            design.get('execution_version', CUTADAPT_EM_LEGACY_EXECUTION_VERSION),
        )
        primary_only = bool(metrics.get(
            'primary_alignments_only',
            execution_version == LEGACY_PRIMARY_EXECUTION_VERSION,
        ))
        assigned_groups = int(metrics.get('assigned_fragments', 0))
        em_basis = metrics.get('em_grouping_basis')
        if primary_only or em_basis not in {'umi', 'read', 'fragment'}:
            em_basis = None
        em_groups = (
            int(metrics['em_groups'])
            if em_basis is not None and metrics.get('em_groups') is not None
            else None
        )
        umi_applicable = em_basis == 'umi'
        em_metrics = metrics.get('em')
        em_metrics = em_metrics if isinstance(em_metrics, dict) else {}
        em_parameters = em_metrics.get('parameters')
        em_parameters = em_parameters if isinstance(em_parameters, dict) else {}
        em_iterations = em_metrics.get('iterations')
        em_iterations = (
            int(em_iterations)
            if em_basis is not None and type(em_iterations) is int
            else ''
        )
        em_tolerance = em_parameters.get(
            'relative_tolerance',
            design.get('analysis_parameters', {}).get('em_tolerance'),
        )
        em_last_l1_change = em_metrics.get('last_l1_change')
        em_conservation_error = em_metrics.get('conservation_error')
        assigned = float(metrics['estimated_molecules'])
        qc_rows.append(dict(
            sample_id=sample_id, group_id=sample['group_id'], condition=sample['condition'],
            execution_version=execution_version,
            primary_alignments_only='true' if primary_only else 'false',
            raw_input_reads=input_totals[sample_id] * (2 if design['read_layout'] == 'paired_end' else 1),
            raw_input_fragments=input_totals[sample_id],
            preprocessing_filtered_fragments=int(metrics.get('filtered_fragments', 0)),
            retained_fragments=aligned_input,
            sam_alignment_records=(
                metrics.get('raw_alignment_records')
                if metrics.get('raw_alignment_records') is not None else ''
            ),
            mapped_sam_records_after_mapq=(
                metrics.get('mapped_alignment_records')
                if metrics.get('mapped_alignment_records') is not None else ''
            ),
            alignment_units_after_mapq=metrics.get('reported_alignment_units', ''),
            filtered_mapq_records=metrics.get('filtered_mapq_records', ''),
            filtered_strand_records=metrics.get('filtered_strand_records', ''),
            filtered_proper_pair_records=metrics.get('filtered_proper_pair_records', ''),
            valid_umi_units=metrics.get('valid_umi_units', '') if umi_applicable else '',
            missing_umi_units=metrics.get('missing_umi_units', '') if umi_applicable else '',
            partial_missing_umi_units=(
                metrics.get('partial_missing_umi_units', '') if umi_applicable else ''
            ),
            invalid_umi_format_units=(
                metrics.get('invalid_umi_format_units', '') if umi_applicable else ''
            ),
            conflicting_umi_units=(
                metrics.get('conflicting_umi_units', '') if umi_applicable else ''
            ),
            candidate_alignment_units=mapped,
            unique_candidate_units=int(metrics['aligned_once_fragments']),
            multi_candidate_units=int(metrics['aligned_multiple_fragments']),
            em_groups=em_groups if em_groups is not None else '',
            em_grouping_basis=em_basis or '',
            em_iterations=em_iterations,
            em_convergence_tolerance=(
                f'{float(em_tolerance):.12g}'
                if em_basis is not None and type(em_tolerance) in (int, float)
                else ''
            ),
            em_last_l1_change=(
                f'{float(em_last_l1_change):.12g}'
                if em_basis is not None
                and type(em_last_l1_change) in (int, float)
                else ''
            ),
            em_conservation_error=(
                f'{float(em_conservation_error):.12g}'
                if em_basis is not None
                and type(em_conservation_error) in (int, float)
                else ''
            ),
            usable_umi_groups=assigned_groups if umi_applicable else '',
            ambiguous_groups=(
                int(em_metrics.get('ambiguous_groups', 0))
                if em_basis is not None else ''
            ),
            estimated_molecules=f'{assigned:.6f}',
            retained_without_candidate_alignment=max(0, aligned_input - mapped),
            em_converged='true' if em_metrics.get('converged') else 'false',
            input_fragments=aligned_input,
            mapped_fragments=mapped,
            unaligned_fragments='',
            assigned_fragments=assigned_groups,
            umi_groups=assigned_groups if umi_applicable else '',
        ))
    _write_tsv(result_dir / 'qc.tsv', qc_columns, qc_rows)
    from .result_alignment import save as save_alignment
    from .result_annotations import save_annotations
    from .result_distributions import save_distribution
    annotation_sources = {
        role: Path(path) for role, path in reference_paths.items()
        if role in {'metadata', 'rna_fasta', 'annotation_bed', 'reference_catalog',
                    'rna_coordinates'} and Path(path).is_file()
    }
    save_annotations(destination, design, annotation_sources, native=native_dir)
    save_distribution(destination, design, native=native_dir)
    save_alignment(destination, design)
    _json(result_dir / 'summary.json', dict(
        pipeline_id='general', analysis_level=design['analysis_level'],
        quantification_mode=design['quantification_mode'], read_layout=design['read_layout'],
        candidate_count=len(candidates), sample_count=len(design['samples']),
        execution_version=design.get('execution_version'),
        primary_alignments_only=design.get('execution_version') == LEGACY_PRIMARY_EXECUTION_VERSION,
        comparison_statuses=comparison_statuses,
        genes=list(dict.fromkeys(row['feature_key'] for row in candidates)),
        candidate_ids=list(dict.fromkeys(row['candidate_id'] for row in candidates)),
        analysis_parameters=design['analysis_parameters'],
        preprocessing=design.get('preprocessing'),
    ))
    _json(native_dir / 'cohort/complete.json', dict(
        status='completed', pipeline_id='general', analysis_level=design['analysis_level'],
        quantification_mode=design['quantification_mode'], read_layout=design['read_layout'],
    ))
    archive = result_dir / 'native-results.tar.gz'
    with tarfile.open(archive, 'w:gz') as bundle:
        for path in sorted(native_dir.rglob('*')):
            if path.is_file():
                bundle.add(path, arcname=path.relative_to(destination))
    return candidates


def _run_task(
    destination,
    design,
    files,
    reference_paths,
    allow_external_reference=False,
    compatibility=False,
    selection=None,
):
    destination = Path(destination)
    files = {key: (value if isinstance(value, list) else str(Path(value).resolve())) for key, value in files.items()}
    if not allow_external_reference:
        design = validate(
            dict(design), compatibility=compatibility, selection=selection
        )
    else:
        # Benchmark designs use a subset reference but the same public settings.
        saved = design.get('reference'), design.get('reference_source'), design.get('assembly')
        design = validate(
            dict(design), compatibility=compatibility, selection=selection
        )
        design['reference'], design['reference_source'], design['assembly'] = saved
    for role, path in list(reference_paths.items()):
        reference_paths[role] = str(Path(path).resolve())
    index_prefix, _fasta = _prepare_index(destination / 'analysis/native/indexes', design, reference_paths, files)
    annotations = _annotation_index(
        reference_paths, design['analysis_level'], assembly=design['assembly'])
    lengths = _lengths_and_types(design, reference_paths, annotations)
    native = destination / 'analysis/native'
    library_counts, library_totals, input_totals, range_metrics = {}, {}, {}, {}
    for sample in design['samples']:
        sample_id = sample['sample_id']
        sample_dir = native / 'samples' / sample_id
        sample_dir.mkdir(parents=True, exist_ok=True)
        left, right, input_fragments, filtered_fragments = _prepare_inputs(
            sample, files, design, sample_dir)
        alignment_files = dict(files)
        alignment_files[sample['read1_keys'][0]] = left
        if right:
            alignment_files[sample['read2_keys'][0]] = right
        if design['execution_version'] == LEGACY_PRIMARY_EXECUTION_VERSION:
            aligner = _align_sample_legacy
        elif design['execution_version'] == CURRENT_EXECUTION_VERSION:
            aligner = _align_sample
        else:
            raise ValueError(
                'execution_version: no executor is available for '
                f'{design["execution_version"]!r}'
            )
        counts, alignment_metrics = aligner(
            sample, alignment_files, design, index_prefix, annotations, sample_dir
        )
        from .general_preprocessing import cleanup_intermediate_reads
        cleanup_intermediate_reads(sample_dir)
        assigned = float(alignment_metrics['estimated_molecules'])
        library_counts[sample_id] = counts
        library_totals[sample_id] = assigned
        input_totals[sample_id] = input_fragments
        with (sample_dir / 'preprocessing.json').open(encoding='utf-8') as handle:
            preprocessing_report = json.load(handle)
        range_metrics[sample_id] = dict(
            alignment_metrics,
            retained_fragments=input_fragments - filtered_fragments,
            raw_input_fragments=input_fragments,
            filtered_fragments=filtered_fragments,
            preprocessing=preprocessing_report,
        )
        _write_tsv(sample_dir / 'counts.tsv', ['feature_id', 'feature_type', 'count'],
                   [dict(feature_id=key, feature_type=annotations.get(key, {}).get('rna_type', ''),
                         count=f'{value:.6f}') for key, value in sorted(counts.items())])
        _json(sample_dir / 'preprocess.json', dict(
            sample=sample_id, group_id=sample['group_id'], condition=sample['condition'],
            files=[files[key] for key in [*sample['read1_keys'], *sample['read2_keys']]],
            file_roles={'read1': sample['read1_keys'], 'read2': sample['read2_keys']},
            input_fragments=input_fragments,
            filtered_fragments=filtered_fragments,
            retained_fragments=input_fragments - filtered_fragments,
            input_read_ends=input_fragments * (2 if design['read_layout'] == 'paired_end' else 1),
            read_layout=design['read_layout'],
            adapter_trimming=any(
                item.get('status') == 'complete' for item in preprocessing_report.get('passes', [])
            ),
            cutadapt_version=preprocessing_report.get('cutadapt_version'),
            passes=preprocessing_report.get('passes', []),
            umi=preprocessing_report.get('umi', {}),
            execution_version=design['execution_version'],
            primary_alignments_only=design['execution_version'] == LEGACY_PRIMARY_EXECUTION_VERSION,
            legacy_filters=preprocessing_report.get('legacy_filters', {}),
            identity_input=alignment_metrics.get('identity_input', {}),
        ))
        _json(sample_dir / 'quantification.json', dict(
            stage='quantification_complete', sample_id=sample_id,
            execution_version=design['execution_version'],
            analysis_level=design['analysis_level'],
            quantification_mode=design['quantification_mode'],
            input_reads=input_fragments, input_fragments=input_fragments,
            alignment_input_fragments=input_fragments - filtered_fragments,
            aligned_once_reads=alignment_metrics['aligned_once_fragments'],
            aligned_multiple_reads=alignment_metrics['aligned_multiple_fragments'],
            unaligned_reads=None,
            retained_without_candidate_alignment=max(
                0,
                input_fragments - filtered_fragments -
                alignment_metrics.get('candidate_alignment_units', alignment_metrics['mapped_fragments']),
            ),
            assigned=alignment_metrics.get('assigned_fragments', 0),
            estimated_molecules=assigned,
            filtered_fragments=filtered_fragments,
            assigned_fragments=alignment_metrics.get('assigned_fragments', 0),
            em_groups=alignment_metrics.get('em_groups'),
            em_grouping_basis=alignment_metrics.get('em_grouping_basis'),
            candidate_alignment_units=alignment_metrics.get(
                'candidate_alignment_units', alignment_metrics['mapped_fragments']
            ),
            usable_umi_groups=alignment_metrics.get('usable_umi_groups'),
            umi_groups=alignment_metrics.get('umi_groups'),
            feature_count=len(counts),
            library_total=assigned,
            aligner='bowtie2',
            aligner_version=_bowtie_version(), mapq=design['analysis_parameters']['mapq'],
            alignment_mode=design['analysis_parameters']['alignment_mode'],
            alignment_sensitivity=design['analysis_parameters']['alignment_sensitivity'],
            max_alignments=design['analysis_parameters']['max_alignments'],
            alignment_seed=design['analysis_parameters']['alignment_seed'],
            align_d=design['analysis_parameters']['align_d'],
            align_r=design['analysis_parameters']['align_r'],
            seed_mismatches=design['analysis_parameters']['seed_mismatches'],
            seed_length=design['analysis_parameters']['seed_length'],
            seed_interval=design['analysis_parameters']['seed_interval'],
            score_min=design['analysis_parameters']['score_min'],
            align_strand=design['analysis_parameters']['align_strand'],
            read_layout=design['read_layout'],
            primary_alignments_only=(
                design['execution_version'] == LEGACY_PRIMARY_EXECUTION_VERSION
            ),
            paired_fragments_count_once=True,
            raw_alignment_records=alignment_metrics.get('raw_alignment_records'),
            mapped_alignment_records=alignment_metrics.get('mapped_alignment_records'),
            alignment_units_after_mapq=alignment_metrics.get('reported_alignment_units'),
            filtered_mapq_records=alignment_metrics.get('filtered_mapq_records'),
            filtered_strand_records=alignment_metrics.get('filtered_strand_records'),
            filtered_proper_pair_records=alignment_metrics.get('filtered_proper_pair_records'),
            valid_umi_units=alignment_metrics.get('valid_umi_units'),
            missing_umi_units=alignment_metrics.get('missing_umi_units'),
            partial_missing_umi_units=alignment_metrics.get('partial_missing_umi_units'),
            invalid_umi_format_units=alignment_metrics.get('invalid_umi_format_units'),
            conflicting_umi_units=alignment_metrics.get('conflicting_umi_units'),
            identity_input=alignment_metrics.get('identity_input', {}),
            umi=alignment_metrics['umi'],
            em=alignment_metrics['em'],
            sam=alignment_metrics['sam'],
            preprocessing=preprocessing_report,
        ))
    candidates = _write_results(destination, design, native / 'samples', library_counts,
                                library_totals, input_totals, range_metrics, annotations,
                                lengths, reference_paths)
    return dict(destination=str(destination), candidate_count=len(candidates),
                candidates=[row['feature_key'] for row in candidates])


def execute_job(job, job_dir, store, *, compatibility=False, selection=None):
    job_dir = Path(job_dir)
    config = yaml.safe_load((job_dir / 'config.yaml').read_text(encoding='utf-8'))
    from . import general_reference

    saved_design = dict(config['design'])
    if selection is None:
        selection = general_reference.saved_selection(
            saved_design.get('species'),
            config.get('reference_files'),
            assembly=saved_design.get('assembly'),
            receipt=_saved_reference_receipt(saved_design),
        )
    design = validate(
        saved_design, compatibility=compatibility, selection=selection
    )
    files = config['files']
    reference_paths = config['reference_files']
    provenance = config.get('web_provenance', {}).get('reference_assets', {})
    for role, item in provenance.items():
        if role in reference_paths:
            path = Path(reference_paths[role]).resolve()
            if (not isinstance(item, dict)
                    or item.get('path') is None
                    or Path(item['path']).resolve() != path):
                raise ValueError(f'Reference asset path changed after submission: {role}')
            if sha256(path) != item.get('sha256'):
                raise ValueError(f'Reference asset changed after submission: {role}')
    store.update(job['_id'], state='validating', validation_progress={'phase': 'input_validation'})
    from .fastq_validation import inspect_fastq
    from .literature_worker import check_pairs
    metadata = dict(job.get('input_files', {}))
    for sample in design['samples']:
        for key in [*sample['read1_keys'], *sample['read2_keys']]:
            path = files[key]
            if not Path(path).is_file():
                raise FileNotFoundError(path)
            expected = metadata.get(key, {}).get('sha256')
            checked = inspect_fastq(path, full=True, expected_sha256=expected)
            metadata[key] = dict(metadata.get(key, {}), sha256=checked['sha256'], validation='fully_verified',
                                 reads=checked['reads'])
    if design['read_layout'] == 'paired_end':
        check_pairs(design, files)
    store.update(job['_id'], input_files=metadata)
    store.update(job['_id'], state='running')
    result = _run_task(
        job_dir, design, files, reference_paths,
        compatibility=compatibility, selection=selection,
    )
    output = job_dir / 'analysis/result/candidates.tsv'
    if not output.is_file():
        raise RuntimeError('General pipeline completed without candidates.tsv')
    import sqlite3
    from .screening_overview import publish as publish_screening
    try:
        publish_screening(job_dir, design)
    except (OSError, ValueError, TypeError, KeyError, sqlite3.Error) as error:
        with (job_dir / 'workflow.log').open('a', encoding='utf-8') as log:
            log.write(f'Screening overview unavailable: {type(error).__name__}: {error}\n')
    result_files = {path.name: dict(bytes=path.stat().st_size, sha256=sha256(path))
                    for path in output.parent.iterdir() if path.is_file()}
    from .workflow import manifest
    manifest(job_dir, job, output)
    store.update(job['_id'], state='completed', candidate_sha256=sha256(output),
                 result_files=result_files, candidate_rows=max(0, sum(1 for _ in output.open(encoding='utf-8')) - 1))
    return result


def _reproduction_write_roots(target, design):
    roots = [
        target,
        target / 'analysis',
        target / 'analysis/result',
        target / 'analysis/native',
        target / 'analysis/native/indexes',
        target / 'analysis/native/samples',
    ]
    samples = design.get('samples') if isinstance(design, dict) else None
    for sample in samples or ():
        if not isinstance(sample, dict):
            continue
        sample_id = sample.get('sample_id')
        if isinstance(sample_id, str) and sample_id:
            roots.append(target / 'analysis/native/samples' / sample_id)
    return roots


def _first_destination_symlink(target):
    stack = [target]
    while stack:
        directory = stack.pop()
        try:
            entries = list(directory.iterdir())
        except OSError as error:
            raise ValueError(
                f'Recomputation destination could not be inspected: {directory.name}: {error}'
            ) from error
        for entry in entries:
            if entry.is_symlink():
                return entry
            if entry.is_dir():
                stack.append(entry)
    return None


def _resolve_reproduction_path(path, label):
    try:
        return Path(path).resolve(strict=False)
    except (OSError, RuntimeError) as error:
        raise ValueError(f'{label} could not be resolved safely: {error}') from error


def _reproduction_destination(job_dir, destination=None, *, design=None):
    job_root = Path(job_dir).resolve()
    analysis = job_root / 'analysis'
    result = analysis / 'result'
    native = analysis / 'native'
    default_root = analysis / 'reproduction'
    requested = Path(os.path.abspath(destination or default_root))
    target = _resolve_reproduction_path(requested, 'Recomputation destination')
    protected = tuple(dict.fromkeys((
        result,
        _resolve_reproduction_path(result, 'Saved result output'),
        native,
        _resolve_reproduction_path(native, 'Saved native output'),
    )))
    if target == job_root or target == analysis:
        raise ValueError('Choose a destination outside the saved job output tree')
    if job_root.is_relative_to(target):
        raise ValueError('Choose a destination that does not contain the saved job')
    if any(target == path or target.is_relative_to(path) for path in protected):
        raise ValueError('Choose a destination outside saved result and native outputs')
    requested_in_job = requested.is_relative_to(job_root)
    resolved_in_job = target.is_relative_to(job_root)
    if requested_in_job and not requested.is_relative_to(default_root):
        raise ValueError(
            'A destination inside the saved job must use analysis/reproduction'
        )
    if resolved_in_job and not (
        requested.is_relative_to(default_root)
        and target.is_relative_to(default_root)
    ):
        raise ValueError(
            'Recomputation paths may not resolve outside analysis/reproduction'
        )
    if destination is None and target != default_root:
        raise ValueError(
            'The default recomputation directory may not be redirected by a symbolic link'
        )
    if target.exists() and not target.is_dir():
        raise ValueError('Recomputation destination must be a directory')
    if target.exists():
        link = _first_destination_symlink(target)
        if link is not None:
            relative = link.relative_to(target)
            raise ValueError(
                'Recomputation destination contains a symbolic link: '
                f'{relative.as_posix()}'
            )
    for write_root in _reproduction_write_roots(target, design):
        resolved = _resolve_reproduction_path(
            write_root, 'Recomputation output path'
        )
        if not resolved.is_relative_to(target):
            raise ValueError(
                'A recomputation output path resolves outside the selected destination'
            )
        if any(resolved == path or resolved.is_relative_to(path) for path in protected):
            raise ValueError(
                'A recomputation output path resolves into saved result or native outputs'
            )
        if resolved.is_relative_to(job_root) and not resolved.is_relative_to(default_root):
            raise ValueError(
                'A recomputation output path resolves into the saved job output tree'
            )
    if target.exists() and any(target.iterdir()):
        raise ValueError(
            'Recomputation destination is not empty; replace it before rerunning'
        )
    return target


@contextmanager
def _reproduction_lock(job_root):
    analysis = job_root / 'analysis'
    try:
        analysis.mkdir(parents=True, exist_ok=True)
        lock_path = analysis / '.general-reproduction.lock'
        if lock_path.is_symlink():
            raise ValueError('General reproduction lock may not be a symbolic link')
        descriptor = os.open(
            lock_path,
            os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW,
            0o600,
        )
    except ValueError:
        raise
    except OSError as error:
        raise ValueError(
            f'General reproduction lock could not be opened: {error}'
        ) from error
    with os.fdopen(descriptor, 'r+', encoding='ascii') as handle:
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(
                'Another recomputation is already running for this saved job'
            ) from error
        try:
            yield lock_path
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def run_saved_configuration(job_dir, destination=None):
    """Re-run one retained General configuration into a separate destination."""

    job_dir = Path(job_dir)
    config_path = job_dir / 'config.yaml'
    if not config_path.is_file():
        raise ValueError('retained configuration is unavailable')
    try:
        loaded = yaml.safe_load(config_path.read_text(encoding='utf-8'))
        if loaded is not None and not isinstance(loaded, dict):
            raise ValueError('configuration root must be an object')
        config = loaded or {}
    except (OSError, yaml.YAMLError, ValueError) as error:
        raise ValueError(f'retained configuration could not be read: {error}') from error
    design = config.get('design')
    if not isinstance(design, dict):
        raise ValueError('retained configuration does not contain a design object')
    design = dict(design)
    status = execution_status(design, job_dir)
    if not status['recomputable']:
        raise ValueError(f"General task is not recomputable: {status['reason']}")
    job_root = Path(job_dir).resolve()
    destination = _reproduction_destination(job_dir, destination, design=design)
    with _reproduction_lock(job_root):
        destination = _reproduction_destination(job_dir, destination, design=design)
        from . import general_reference

        selection = general_reference.saved_selection(
            design.get('species'),
            config.get('reference_files'),
            assembly=design.get('assembly'),
            receipt=_saved_reference_receipt(design),
        )
        return _run_task(
            destination,
            design,
            config.get('files') or {},
            config.get('reference_files') or {},
            compatibility=True,
            selection=selection,
        )
