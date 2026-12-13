"""Present RNA enrichment candidates without assigning RT-stop positions."""
from __future__ import annotations

import csv
import json
from pathlib import Path


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def prepare_mouse_results(job_dir: Path, design: dict) -> Path:
    source = job_dir / 'analysis/mouse/result'
    with (source / 'glycorna-rna.tsv').open(encoding='utf-8', newline='') as handle:
        rna = list(csv.DictReader(handle, delimiter='\t'))
    comparisons = [key for key in (rna[0] if rna else {}) if key.endswith('.enriched')]
    candidates = []
    evidence = []
    for row in rna:
        identity = row['RNAname']
        enriched = [name.removesuffix('.enriched') for name in comparisons if row[name] == 'True']
        candidates.append(dict(candidate_id=identity, evidence_level='rna', locus='', rna_id=identity,
                               rna_type=row['RNAtype'], supporting_site_rows=row['supporting_site_rows'],
                               evidence_state='rna_enrichment_candidate',
                               description='RNA-level candidate from enriched site counts; no RT-stop localization',
                               enriched_comparisons=','.join(enriched)))
        for sample in design['samples']:
            role = sample['sample_id'] if sample['sample_id'] + '.count' in row else sample.get('mouse_role', sample['sample_id'])
            evidence.append(dict(candidate_id=identity, evidence_level='rna', group_id=sample['group_id'],
                                 sample_id=sample['sample_id'], run_id=sample['run_id'],
                                 condition=sample['condition'], mouse_role=sample.get('mouse_role', ''),
                                 count=row[role + '.count'], rpm=row[role + '.RPM'],
                                 supporting_site_rows=row['supporting_site_rows'],
                                 enriched_comparisons=','.join(enriched),
                                 evidence_state='rna_enrichment_candidate',
                                 note='RNA aggregate; FDR was computed for contributing sites, not for this RNA row'))
    out = job_dir / 'analysis/result'
    write_tsv(out / 'candidates.tsv', ['candidate_id', 'evidence_level', 'locus', 'rna_id', 'rna_type',
                                      'supporting_site_rows', 'evidence_state', 'description', 'enriched_comparisons'], candidates)
    write_tsv(out / 'evidence.tsv', ['candidate_id', 'evidence_level', 'group_id', 'sample_id', 'run_id',
                                    'condition', 'mouse_role', 'count', 'rpm', 'supporting_site_rows',
                                    'enriched_comparisons', 'evidence_state', 'note'], evidence)
    accounting = job_dir / 'analysis/mouse/counts/accounting.tsv'
    with accounting.open(encoding='utf-8', newline='') as handle:
        qc = list(csv.DictReader(handle, delimiter='\t'))
    write_tsv(out / 'qc.tsv', list(qc[0]), qc)
    summary = json.loads((source / 'summary.json').read_text(encoding='utf-8'))
    comparison = dict(applicable=False, reason='No historical comparison is run for RNA enrichment jobs',
                      evidence_level='rna', mouse_summary=summary)
    (out / 'archive-comparison.json').write_text(json.dumps(comparison, indent=2) + '\n', encoding='utf-8')
    return out / 'candidates.tsv'
