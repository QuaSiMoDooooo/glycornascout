"""Public parameter catalogue and strict per-route validation."""
from __future__ import annotations

import math


INTERVALS = ('S,1,1.15', 'S,1,0.50', 'S,0,2.50')
SCORES = ('L,-0.6,-0.6', 'L,0,-0.6', 'L,-1,-1')


def _number(label, default, minimum, maximum, *, integer=False, exclusive_min=False, formats=None):
    return dict(label=label, kind='integer' if integer else 'number', default=default,
                minimum=minimum, maximum=maximum, exclusive_min=exclusive_min,
                formats=formats or [])


def _choice(label, default, options, formats=None):
    return dict(label=label, kind='choice', default=default, options=list(options), formats=formats or [])


def _mapping(*, mouse):
    return {
        'align_d': _number('Bowtie2 failed extensions (-D)', 20 if mouse else 15, 1, 40, integer=True, formats=['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
        'align_r': _number('Bowtie2 reseed attempts (-R)', 3 if mouse else 2, 1, 5, integer=True, formats=['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
        'seed_mismatches': _choice('Seed mismatches (-N)', 0, [0, 1], ['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
        'seed_length': _number('Seed length (-L, nt)', 18 if mouse else 22, 4, 31, integer=True, formats=['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
        'seed_interval': _choice('Seed interval (-i)', 'S,1,0.50' if mouse else 'S,1,1.15', INTERVALS, ['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
        'score_min': _choice('Minimum alignment score', 'L,0,-0.6' if mouse else 'L,-0.6,-0.6', SCORES, ['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
        'align_strand': _choice('Alignment strand', 'forward' if mouse else 'both', ['both', 'forward', 'reverse'], ['fastq', 'prepared_fastq'] if mouse else ['fastq', 'collapsed_fasta']),
    }


CATALOGUE = {
    'site': {
        'quality_phred': _number('Minimum base quality (Phred)', 25, 1, 40, integer=True, formats=['fastq']),
        'quality_percent': _number('Bases meeting quality threshold (%)', 80, 1, 100, integer=True, formats=['fastq']),
        'minimum_after_trim': _number('Minimum length after trimming (nt)', 15, 10, 100, integer=True, formats=['fastq']),
        'mapq': _choice('Minimum MAPQ', 30, [30, 42], ['fastq', 'collapsed_fasta', 'bam']),
        'mask': _choice('Repeat masking', 'unmasked', ['unmasked', 'masked'], ['fastq', 'collapsed_fasta', 'bam']),
        'pseudocount': _number('RPM pseudocount', .001, 0, 1, exclusive_min=True, formats=['fastq', 'collapsed_fasta', 'bam']),
        'log2fc_threshold': _number('Minimum log2 enrichment', 1, 0, 10, formats=['fastq', 'collapsed_fasta', 'bam']),
        'significance_filter': _choice('Significance filter', 'fdr', ['fdr', 'p_value', 'none'], ['fastq', 'collapsed_fasta', 'bam']),
        'significance_cutoff': _choice('P-value / FDR cutoff', .05, [.001, .01, .05, .1], ['fastq', 'collapsed_fasta', 'bam']),
        **_mapping(mouse=False),
    },
    'rna': {
        'minimum_length': _number('Minimum read length (nt)', 10, 10, 50, integer=True, formats=['fastq', 'prepared_fastq']),
        'site_count_threshold': _number('Site count strictly greater than', 100, 0, 1_000_000, integer=True, formats=['fastq', 'prepared_fastq']),
        'count_filter_scope': _choice('Site count filter', 'per_sample_site', ['per_sample_site', 'pooled_site'], ['fastq', 'prepared_fastq']),
        'fisher_alternative': _choice('Fisher test', 'two-sided', ['two-sided', 'greater'], ['fastq', 'prepared_fastq']),
        'fdr_cutoff': _number('FDR cutoff', .05, 0, .25, exclusive_min=True, formats=['fastq', 'prepared_fastq']),
        'minimum_rpm_fold': _number('Minimum RPM fold enrichment', 4, 1, 100, formats=['fastq', 'prepared_fastq']),
        'ncrna_k': _number('ncRNA alignments per read (-k)', 3, 1, 10, integer=True, formats=['fastq', 'prepared_fastq']),
        'genome_k': _number('Genome alignments per read (-k)', 10, 1, 10, integer=True, formats=['fastq', 'prepared_fastq']),
        **_mapping(mouse=True),
    },
}

# UI guidance travels with the validation catalogue so every route and input
# format describes the same effective settings that the server accepts.
GUIDANCE = {
    'site': {
        'log2fc_threshold': ('results', 'Minimum log₂ enrichment required for a reported RT-stop candidate.', 'The archived method uses 1, corresponding to a twofold enrichment.', 'Increasing it favors stronger signals but can remove weaker candidates.'),
        'significance_filter': ('results', 'Select FDR, unadjusted P-value or no significance filter for RT-stop candidates.', 'New analyses use FDR; the archived human example keeps its original significance setting.', 'P-value filters on the unadjusted value; None keeps sites passing the log₂ enrichment threshold.'),
        'significance_cutoff': ('results', 'Strict upper bound for the selected P-value or FDR filter.', 'New analyses use 0.05.', 'A smaller cutoff retains fewer sites; this setting is ignored when the filter is None.'),
        'mapq': ('results', 'Only alignments meeting this mapping quality contribute to RT-stop signal reporting.', 'The archived method uses MAPQ 30.', 'A higher threshold generally increases alignment confidence but can exclude reads from ambiguous regions.'),
        'mask': ('results', 'Choose whether repeat-overlapping alignments contribute to RT-stop signals.', 'The archived method reports unmasked signals.', 'Masking can reduce ambiguous repeat signals but can also remove genuine signals in repetitive RNA.'),
        'quality_phred': ('quality', 'Minimum per-base Phred quality used by the raw FASTQ quality filter.', 'The archived method uses Phred 25.', 'Raising it discards more low-quality reads; lowering it retains more reads with potentially more errors.'),
        'quality_percent': ('quality', 'Percentage of bases in each raw read that must meet the selected Phred threshold.', 'The archived method requires 80%.', 'Raising it removes more reads; lowering it retains more reads with potentially lower overall quality.'),
        'minimum_after_trim': ('quality', 'Minimum sequence length after adapter and barcode trimming.', 'The archived method retains reads of at least 15 nt after trimming.', 'Raising it can improve mapping specificity but may remove shorter informative reads.'),
        'pseudocount': ('statistics', 'Small value added to RPM values before calculating log₂ enrichment.', 'The archived method uses 0.001 to avoid division by zero.', 'Larger values dampen extreme fold changes at very low abundance; smaller values increase them.'),
    },
    'rna': {
        'site_count_threshold': ('results', 'A mapped site must exceed this read count to enter enrichment testing.', 'The mouse archive uses a strict threshold of more than 100 reads.', 'Raising it reduces low-count tests but can lose rare RNA evidence; lowering it includes more sites.'),
        'fdr_cutoff': ('results', 'Maximum Benjamini–Hochberg adjusted Fisher p-value for a comparison.', 'The mouse archive uses 0.05.', 'Lower values reduce false discovery risk but may miss weaker enrichment.'),
        'minimum_rpm_fold': ('results', 'Minimum enriched-to-control RPM ratio for an RNA candidate.', 'The mouse archive requires fourfold enrichment.', 'Raising it favors stronger changes but excludes smaller effects.'),
        'minimum_length': ('quality', 'Minimum sequence length retained during RNA preprocessing and mapping.', 'The mouse archive retains reads of at least 10 nt.', 'Raising it can improve mapping specificity but excludes shorter RNA fragments.'),
        'count_filter_scope': ('statistics', 'Choose whether the site count threshold applies in each sample or to pooled site counts.', 'The mouse archive filters each sample separately.', 'Pooling can retain sites with distributed support; per-sample filtering requires support in an individual sample.'),
        'fisher_alternative': ('statistics', 'Direction of the per-site Fisher exact test for each enriched/control pair.', 'The mouse archive uses a two-sided test.', 'A one-sided greater test focuses on enrichment and changes the resulting p-values.'),
        'ncrna_k': ('mapping', 'Maximum ncRNA alignments Bowtie2 reports per read.', 'The mouse archive reports up to three ncRNA alignments.', 'Increasing it can expose ambiguous mappings and increase runtime and output size.'),
        'genome_k': ('mapping', 'Maximum genome alignments Bowtie2 reports per read after ncRNA mapping.', 'The mouse archive reports up to ten genome alignments.', 'Increasing it can expose ambiguous mappings and increase runtime and output size.'),
    },
}

MAPPING_GUIDANCE = {
    'align_d': ('Failed seed extension attempts before Bowtie2 stops searching.', '15 for RT-stop; 20 for RNA, matching the archived commands.', 'Larger values search longer and may find more alignments at extra runtime.'),
    'align_r': ('Reseeding attempts for repetitive reads.', '2 for RT-stop; 3 for RNA, matching the archived commands.', 'Larger values may recover more alignments but increase runtime.'),
    'seed_mismatches': ('Mismatches allowed within an alignment seed.', 'Both archived commands allow zero seed mismatches.', 'Allowing one can recover more reads but can also increase ambiguous alignments and runtime.'),
    'seed_length': ('Length of the seed Bowtie2 uses to start an alignment.', '22 nt for RT-stop; 18 nt for RNA, matching the archived commands.', 'Shorter seeds can increase sensitivity and runtime; longer seeds can miss divergent reads.'),
    'seed_interval': ('Spacing between Bowtie2 alignment seeds.', 'Each route uses its archived seed-interval preset.', 'Denser seeding may recover more alignments at extra runtime.'),
    'score_min': ('Minimum alignment score required by Bowtie2.', 'Each route uses its archived score preset.', 'More permissive scores can retain weaker alignments; stricter scores can reduce them.'),
    'align_strand': ('Read orientation(s) searched against the reference.', 'RT-stop searches both strands; RNA uses forward only, matching the archived commands.', 'Restricting strand can reduce runtime and off-orientation matches, but can lose reads if library orientation differs.'),
}
for route, specifications in CATALOGUE.items():
    for name, spec in specifications.items():
        if name in MAPPING_GUIDANCE:
            purpose, default_reason, adjustment = MAPPING_GUIDANCE[name]
            spec['group'] = 'mapping'
        else:
            group, purpose, default_reason, adjustment = GUIDANCE[route][name]
            spec['group'] = group
        if spec['group'] == 'mapping':
            spec['docs_url'] = 'https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml'
        spec['help'] = dict(purpose=purpose, default_reason=default_reason, adjustment=adjustment)


def route_for(design):
    return 'rna' if design.get('protocol') == 'rna_enrichment' else 'site'


def defaults(route, fmt):
    return {name: spec['default'] for name, spec in CATALOGUE[route].items() if fmt in spec['formats']}


def effective_parameters(design):
    if design.get('pipeline_id'):
        from .literature import effective
        return effective(design)
    """Old designs use the original defaults; new designs may override applicable fields."""
    route = route_for(design)
    fmt = design.get('input_format')
    given = design.get('analysis_parameters', {})
    if not isinstance(given, dict):
        raise ValueError('analysis_parameters must be an object')
    allowed = defaults(route, fmt)
    if route == 'site' and 'significance_filter' not in given and 'significance_filter' in allowed:
        # Designs saved before site-level testing keep their original method.
        allowed['significance_filter'] = 'none'
    if route == 'site' and design.get('sample_source') == 'GSE136967':
        allowed['significance_filter'] = 'none'
    for name, value in given.items():
        if name not in CATALOGUE[route]:
            raise ValueError(f'analysis_parameters.{name}: unknown parameter')
        spec = CATALOGUE[route][name]
        if fmt not in spec['formats']:
            raise ValueError(f'analysis_parameters.{name}: not applicable to {fmt}')
        if spec['kind'] == 'choice':
            if type(value) is not type(spec['default']) or value not in spec['options']:
                raise ValueError(f'analysis_parameters.{name}: choose one of {spec["options"]}')
        elif spec['kind'] == 'integer':
            if type(value) is not int or not spec['minimum'] <= value <= spec['maximum']:
                raise ValueError(f'analysis_parameters.{name}: integer in [{spec["minimum"]}, {spec["maximum"]}] required')
        elif type(value) not in (int, float) or not math.isfinite(value) or not (spec['minimum'] < value if spec['exclusive_min'] else spec['minimum'] <= value) or value > spec['maximum']:
            bracket = '(' if spec['exclusive_min'] else '['
            raise ValueError(f'analysis_parameters.{name}: finite number in {bracket}{spec["minimum"]}, {spec["maximum"]}] required')
        allowed[name] = value
    archive_defaults = defaults(route, fmt)
    if route == 'site' and design.get('sample_source') == 'GSE136967':
        archive_defaults['significance_filter'] = 'none'
    if design.get('sample_source') in {'GSE136967', 'mouse-archive'} and allowed != archive_defaults:
        raise ValueError('analysis_parameters: archive example parameters are locked to their original defaults')
    return allowed


def bowtie_args(parameters, *, k=None):
    args = ['-D', str(parameters['align_d']), '-R', str(parameters['align_r']),
            '-N', str(parameters['seed_mismatches']), '-L', str(parameters['seed_length']),
            '-i', parameters['seed_interval'], '--score-min', parameters['score_min']]
    if k is not None:
        args += ['-k', str(k)]
    if parameters['align_strand'] == 'forward':
        args.append('--norc')
    elif parameters['align_strand'] == 'reverse':
        args.append('--nofw')
    return args
