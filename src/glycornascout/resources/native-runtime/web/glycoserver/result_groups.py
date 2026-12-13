# Purpose: Bind literature result evidence to its submitted experimental groups
# Created: 2026-12-05
# Creator: Quasimodo
# Last modified: 2026-12-05
"""Use sample group identities across the example index and completed results."""
from collections import Counter
import json
import re

JOINT_SCOPE = 'across_groups'
JOINT_LABEL = 'Across groups'
UNKNOWN_GROUP = 'Unassigned'


def public_samples(design):
    samples = design.get('samples') or []
    if design.get('pipeline_id') == 'scoops':
        from .sample_schema import scoops_public_sample
        return [scoops_public_sample(sample) for sample in samples]
    if design.get('pipeline_id') in {'spcgrna', 'tnorna'}:
        from .sample_schema import public_sample
        frozen = design.get('sample_source') == 'literature-validation'
        return [public_sample(design['pipeline_id'], sample, frozen_example=frozen) for sample in samples]
    return samples


def condition_groups(design):
    grouped = {}
    for sample in public_samples(design):
        group = sample.get('group_id') or UNKNOWN_GROUP
        grouped.setdefault(group, Counter())[sample.get('condition') or 'Unspecified'] += 1
    records = [dict(name=group, conditions=[dict(name=condition, sample_count=count)
                                             for condition, count in counts.items()])
               for group, counts in grouped.items()]
    if design.get('pipeline_id') == 'scoops' and records and all(
            set(condition['name'] for condition in item['conditions']) <= {'Input', 'SCOOPS'}
            for item in records):
        roles = set()
        for row in design.get('samples', []):
            condition = str(row.get('condition') or '')
            if '_' in condition:
                roles.add(condition.rsplit('_', 1)[1])
        if roles == {'WT', 'KO'}:
            return [dict(name=role, conditions=[
                dict(name=condition, sample_count=sum(1 for row in design['samples']
                     if str(row.get('condition') or '').rsplit('_', 1)[0] == condition
                     and str(row.get('condition') or '').rsplit('_', 1)[-1] == role))
                for condition in ('Input', 'SCOOPS')]) for role in ('WT', 'KO')]
    return records


def comparison_plan(design):
    """Reconstruct frozen and historical plans using the same public sample groups."""
    from .replicate_design import comparisons
    samples = public_samples(design)
    return comparisons(dict(design, samples=samples))


def surface_tag(species, group):
    # Native Surface uses this stem for the table and the sample manifest.
    return f"{species}-{re.sub('[^A-Za-z0-9-]', '-', group)}"


class EvidenceGroups:
    """Resolve frozen native context labels against groups in the task's samples."""

    def __init__(self, pipeline_id, species, groups, scoops_pair=False, comparisons_by_group=None,
                 sample_contexts=None, minimum_count=0):
        self.pipeline_id = pipeline_id
        self.groups = tuple(groups)
        self.scoops_pair = scoops_pair
        self.comparisons_by_group = comparisons_by_group or {}
        self.sample_contexts = sample_contexts or {}
        try:
            self.minimum_count = float(minimum_count)
        except (TypeError, ValueError):
            self.minimum_count = 0.0
        self.aliases = {group: group for group in self.groups}
        for group in self.groups:
            if pipeline_id == 'surface':
                tag = surface_tag(species, group)
                self._alias(f'{tag}_DESeq2_all', group)
                self._alias(f'{tag}_B_enriched_all', group)
            elif pipeline_id == 'ont':
                self._alias(f'edgeR_transcript_{group}_nonzero', group)

    def _alias(self, alias, group):
        if alias in self.groups:
            return
        self.aliases[alias] = group if self.aliases.get(alias, group) == group else ''

    def context(self, label):
        if self.pipeline_id == 'scoops' and label in {'SCOOPS_WT/SCOOPS_KO', 'SCOOPS WT vs KO'}:
            return '', label, JOINT_SCOPE if self.scoops_pair else 'within_group'
        if self.pipeline_id == 'scoops' and label == 'SCOOPS_WT/SCOOPS_KO':
            group = ''
        elif label in self.aliases:
            group = self.aliases[label]
        elif self.pipeline_id == 'merr' and label.endswith('.deseq2'):
            stem = label.removesuffix('.deseq2').removesuffix('.fresh')
            matches = [group for group in self.groups
                       if stem == group or stem.startswith(group + '_')]
            group = matches[0] if len(matches) == 1 else ''
        elif self.pipeline_id == 'cell24' and ':' in label:
            group = label.split(':', 1)[0]
            group = group if group in self.groups else ''
        else:
            group = self.groups[0] if len(self.groups) == 1 else ''
        return group, label if group != label else '', 'within_group' if group else ''

    def project(self, row):
        label = row.get('group_id') or ''
        if row.get('scope') == JOINT_SCOPE:
            return dict(row, group_id='')
        group, contrast, scope = self.context(label)
        if group and len(self.comparisons_by_group.get(group, ())) == 1:
            contrast = self.comparisons_by_group[group][0]
        if self.pipeline_id == 'surface' and group:
            is_el4 = label.endswith('_B_enriched_all')
            if is_el4 or label.endswith('_DESeq2_all'):
                contrast = 'B vs A' if is_el4 else 'Test vs Control'
        comparison = contrast if group else ''
        return dict(row, group_id=group, comparison=comparison, scope=scope)

    def project_many(self, row):
        """Expand historical class-level records to the submitted sample groups."""
        if self.pipeline_id not in {'spcgrna', 'tnorna'}:
            return [self.project(row)]
        sample_id = str(row.get('sample_id') or row.get('run_id') or '')
        context = self.sample_contexts.get(sample_id)
        if context:
            return [dict(row, group_id=context['group_id'], condition=context['condition'],
                         comparison='', scope='within_group')]
        if row.get('group_id') in self.groups:
            return [self.project(row)]
        raw = row.get('native_result')
        if not raw:
            return [self.project(row)]
        try:
            counts = json.loads(raw)
        except (TypeError, ValueError):
            return [self.project(row)]
        if not isinstance(counts, dict):
            return [self.project(row)]
        projected = []
        for identifier, value in counts.items():
            context = self.sample_contexts.get(str(identifier))
            if not context:
                continue
            try:
                count = float(value)
            except (TypeError, ValueError):
                continue
            if not count > self.minimum_count:
                continue
            projected.append(dict(row, group_id=context['group_id'],
                                  comparison='', scope='within_group',
                                  sample_id=context['sample_id'], run_id=context['run_id'],
                                  condition=context['condition'], count=str(value)))
        return projected


def evidence_groups(design):
    pid = design.get('pipeline_id')
    samples = public_samples(design)
    from .sample_schema import scoops_genotype_pair
    try:
        plan = comparison_plan(design) if samples else []
    except (KeyError, TypeError, ValueError):
        plan = []
    comparisons_by_group = {}
    for entry in plan:
        if entry.get('scope') != JOINT_SCOPE:
            comparisons_by_group.setdefault(entry.get('group') or '', []).append(entry.get('name') or '')
    sample_contexts = {}
    minimum_count = (design.get('analysis_parameters') or {}).get('minimum_count', 0)
    for sample in samples:
        group = sample.get('group_id') or UNKNOWN_GROUP
        condition = sample.get('condition') or 'Unspecified'
        context = dict(group_id=group, sample_id=sample.get('sample_id') or '',
                       run_id=sample.get('run_id') or '', condition=condition)
        for key in (sample.get('sample_id'), sample.get('run_id')):
            if key:
                sample_contexts[str(key)] = context
    return EvidenceGroups(pid, design.get('species'),
                          [item['name'] for item in condition_groups(design)],
                          scoops_pair=scoops_genotype_pair(samples) if pid == 'scoops' else False,
                          comparisons_by_group=comparisons_by_group,
                          sample_contexts=sample_contexts, minimum_count=minimum_count)
