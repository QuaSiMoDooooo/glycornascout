#!/usr/bin/env python3
# Purpose: Independently validate all statistical outputs and reported literature metrics
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
from __future__ import annotations
import csv
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'main/03-compare/result'


def read(path):
    with path.open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def main():
    checks = []

    def check(name, passed, detail):
        checks.append({'check': name, 'status': 'PASS' if passed else 'FAIL', 'detail': detail})

    samples = read(ROOT / 'main/config/samples.tsv')
    for mode, folder in [('ont', OUT), ('default', OUT / 'salmon_default')]:
        summary = read(folder / 'edgeR_summary.tsv')
        check(f'{mode}_18_analysis_summary', len(summary) == 18, len(summary))
        for level in ['transcript', 'gene', 'label']:
            for material in ['HeLa', 'HeLaExosome', 'HEK293T']:
                expected_runs = {s['run_accession'] for s in samples if s['cell_material'] == material}
                for filtering in ['nonzero', 'filterByExpr']:
                    suffix = f'{level}_{material}_{filtering}'
                    table = read(folder / f'edgeR_{suffix}.tsv')
                    finite = all(all(math.isfinite(float(row[key])) for key in ['logFC', 'logCPM', 'PValue', 'FDR']) for row in table)
                    unique = len({r['feature_id'] for r in table}) == len(table)
                    probabilities = all(0 <= float(r['PValue']) <= float(r['FDR']) + 1e-12 <= 1 + 1e-12 for r in table)
                    check(f'{mode}_{suffix}_statistics', bool(table) and finite and unique and probabilities,
                          f'rows={len(table)};finite={finite};unique={unique};valid_P_FDR={probabilities}')
                    norm = read(folder / f'TMM_{suffix}.tsv')
                    norm_ok = ({r['run_accession'] for r in norm} == expected_runs and len(norm) == len(expected_runs)
                               and all(float(r['lib_size']) > 0 and float(r['TMM_factor']) > 0
                                       and math.isclose(float(r['effective_lib_size']), float(r['lib_size']) * float(r['TMM_factor']), rel_tol=1e-10)
                                       for r in norm))
                    check(f'{mode}_{suffix}_TMM_alignment', norm_ok, f'runs={len(norm)}')
                    stats = [r for r in summary if r['level'] == level and r['material'] == material and r['filter'] == filtering]
                    summary_ok = len(stats) == 1 and int(stats[0]['tested']) == len(table)
                    if summary_ok:
                        summary_ok = (int(stats[0]['log2FC_gt4']) == sum(float(r['logFC']) > 4 for r in table)
                                      and int(stats[0]['log2FC_gt3']) == sum(float(r['logFC']) > 3 for r in table)
                                      and int(stats[0]['FDR_lt0.05_log2FC_gt4']) == sum(float(r['logFC']) > 4 and float(r['FDR']) < .05 for r in table))
                    check(f'{mode}_{suffix}_summary_recomputed', summary_ok, 'effect and FDR counts recomputed from complete table')
    author = read(ROOT / 'main/config/author_figure4f.tsv')
    expected_cell = {r['author_label'] for r in author if r['author_group'] in ['cell_unique', 'shared']}
    expected_exosome = {r['author_label'] for r in author if r['author_group'] in ['exosome_unique', 'shared']}
    check('paper_sets_96_68_union112', len(expected_cell) == 96 and len(expected_exosome) == 68 and len(expected_cell | expected_exosome) == 112,
          f'cell={len(expected_cell)};exosome={len(expected_exosome)}')
    cell = {r['feature_id'] for r in read(OUT / 'edgeR_label_HeLa_nonzero.tsv') if float(r['logFC']) > 4}
    exosome = {r['feature_id'] for r in read(OUT / 'edgeR_label_HeLaExosome_nonzero.tsv') if float(r['logFC']) > 4}
    check('primary_recovery_83_54', len(cell & expected_cell) == 83 and len(exosome & expected_exosome) == 54,
          f'cell={len(cell & expected_cell)};exosome={len(exosome & expected_exosome)}')
    counts = (len(cell - exosome), len(cell & exosome), len(exosome - cell))
    check('primary_reported_counts_are_39_89_17', counts == (39, 89, 17), str(counts))
    hek = read(OUT / 'author_HEK293T_figure3c.tsv')
    check('HEK_reported_detection_and_effect', len(hek) == 36 and all(float(r['IP_sum_NumReads']) > 0 and float(r['reproduced_HEK293T_log2FC']) > 0 for r in hek)
          and sum(float(r['reproduced_HEK293T_log2FC']) > 3 for r in hek) == 18, '36 detected/positive;18 above log2FC 3')
    for path in [ROOT / 'README.md', *sorted(ROOT.glob('main/**/README.md')), ROOT / 'docs/README.md']:
        links = re.findall(r'\]\(([^)]+)\)', path.read_text())
        missing = [link for link in links if not link.startswith(('https:', 'http:', '#')) and not (path.parent / link).exists()]
        check('links_' + str(path.relative_to(ROOT)), not missing, f'links={len(links)};missing={missing}')
    for name in ['paper_comparison', 'sample_qc']:
        for ext in ['png', 'pdf']:
            path = ROOT / f'main/03-compare/figure/{name}.{ext}'
            check('figure_' + path.name, path.is_file() and path.stat().st_size > 1000, 'nonempty generated figure')
    path = OUT / 'final_artifact_checks.tsv'
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['check', 'status', 'detail'], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(checks)
    failures = [r for r in checks if r['status'] == 'FAIL']
    print(f'Final artifact checks PASS={len(checks) - len(failures)} FAIL={len(failures)}')
    for failure in failures:
        print(failure)
    if failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
