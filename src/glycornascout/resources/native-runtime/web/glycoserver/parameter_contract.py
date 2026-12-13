# Purpose: Publish parameter labels and presentation groups for literature workflows
# Created: Unknown
# Creator: Unknown
# Maintainer: Quasimodo
# Last modified: 2026-12-08
"""Project analysis parameters without exposing paper sample labels."""

SURFACE_RETIRED = {'el4_alpha': 'pbmc_alpha', 'el4_log2fc': 'pbmc_log2fc'}
SURFACE_METHOD = 'STAR / featureCounts / DESeq2 Test vs Control within each group'


# Purpose text shared by the API and the Analyze field hints.
PARAMETER_PURPOSES = {
    'cell21': {
        'mapq': 'Sets the minimum mapping quality for reads used to count RT-stops.',
        'log2fc_strict_threshold': 'Sets the minimum log₂ enrichment for candidate RT-stop sites.',
    },
    'cell24': {
        'counts_per_library': 'Tests sequences with pooled counts above this value times the number of libraries.',
        'fdr': 'Retains candidate RNAs with BH-adjusted P-values below this cutoff.',
        'rpm_fold': 'Sets the minimum ratio of capture RPM to Input RPM.',
    },
    'ev': {
        'log2fc': 'Sets the minimum log₂ fold change for enriched RNA calls.',
        'p_value': 'Sets the raw P-value cutoff for differential abundance calls.',
    },
    'merr': {
        'fdr': 'Sets the FDR cutoff for the total-RNA comparison.',
        'p_value': 'Sets the raw P-value cutoff for the small-RNA comparison.',
        'small_log2fc': 'Sets the log₂ fold change threshold for the small-RNA comparison.',
        'total_log2fc': 'Sets the log₂ fold change threshold for the total-RNA comparison.',
    },
    'ont': {
        'fdr': 'Sets the FDR cutoff for enriched transcript candidates.',
        'log2fc': 'Sets the minimum log₂ fold change for enriched transcript candidates.',
        'min_count': 'Sets the minimum read count for the filterByExpr sensitivity analysis.',
    },
    'scoops': {
        'log2fc': 'Sets the minimum log₂ enrichment of SCOOPS over Input within each group.',
    },
}


def surface_parameters(values):
    """Accept older requests while using only the Test vs Control settings."""
    if not isinstance(values, dict):
        return values
    return {key: value for key, value in values.items() if key not in SURFACE_RETIRED}


def parameter_specs(specs):
    """Use names that describe how each setting is used in a submitted analysis."""
    from .sample_schema import scoops_parameter_specs

    result = dict(specs)
    # A threshold belongs to Advanced settings when it changes the tested input or model.
    for pid, key, group in (
        ('cell21', 'mapq', 'mapping'),
        ('cell24', 'counts_per_library', 'statistics'),
        ('surface', 'pbmc_alpha', 'statistics'),
    ):
        parameters = result.get(pid, {})
        if key in parameters:
            result[pid] = dict(parameters, **{key: dict(parameters[key], group=group)})
    if 'surface' in result:
        surface = surface_parameters(result['surface'])
        labels = {
            'pbmc_alpha': ('FDR cutoff', 'Sets the FDR cutoff used for DESeq2 independent filtering and candidate selection.'),
            'pbmc_log2fc': ('Minimum log₂ fold change', 'Sets the minimum log₂ fold change for Test vs Control candidates.'),
        }
        for key, (label, purpose) in labels.items():
            if key in surface:
                spec = surface[key]
                surface[key] = dict(spec, label=label, help=dict(spec['help'], purpose=purpose,
                    default_reason=f'The validated Test vs Control analysis uses {spec["default"]}.'))
        result['surface'] = surface
    if 'scoops' in result:
        result['scoops'] = scoops_parameter_specs(result['scoops'])
    for pid, purposes in PARAMETER_PURPOSES.items():
        if pid in result:
            result[pid] = dict(result[pid])
            for key, purpose in purposes.items():
                if key in result[pid]:
                    spec = result[pid][key]
                    result[pid][key] = dict(spec, help=dict(spec['help'], purpose=purpose))
    return result


def surface_saved_parameters(design, values):
    """Keep the executed threshold when reading a completed legacy contrast."""
    values = values or {}
    groups = {sample.get('condition') for sample in design.get('samples', ())}
    result = surface_parameters(values)
    if groups and groups <= {'A', 'B'}:
        for old, current in SURFACE_RETIRED.items():
            if old in values:
                result[current] = values[old]
    return result


def parameter_report(pid, design, values, specs, *, within_group_scoops=False):
    """Yield public settings for the exact comparisons saved in a task."""
    if pid == 'surface':
        selected = surface_saved_parameters(design, values)
        yield from ((specs[name]['label'], value) for name, value in selected.items() if name in specs)
        conditions = {sample.get('condition') for sample in design.get('samples', ())}
        if conditions & {'A', 'B'} and conditions & {'Control', 'Test'}:
            for old, current in SURFACE_RETIRED.items():
                if old in values and current in specs:
                    yield f'B vs A {specs[current]["label"]}', values[old]
        return
    if pid == 'scoops' and not within_group_scoops:
        legacy = {'background_count': 'Minimum background abundance',
                  'background_ratio': 'Background abundance ratio',
                  'log2fc': 'Minimum corrected log₂ fold change',
                  'replicate_count': 'Minimum corrected abundance per library'}
        yield from ((legacy[key], value) for key, value in values.items() if key in legacy)
        return
    yield from ((specs.get(name, {}).get('label', name), value) for name, value in values.items())
