#!/usr/bin/env python3
# Purpose: Aggregate independent counts and compare raw reproduction with GEO and paper tables
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-26
import argparse
from collections import Counter
import json
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pysam
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[3]
RAW = Path('/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq')
ALIGN = ROOT / 'main/02-align-quantify/result'
RESULT = ROOT / 'main/03-differential-compare/result'
FIGURE = ROOT / 'main/03-differential-compare/figure'
SAMPLES = json.loads((ROOT / 'main/config/samples.json').read_text())


def group_name(value):
    value = value.replace('OCI-AML', 'AML').replace(' (mus)', '').replace(', cellular', '')
    return value.replace(', sEV', ' sEV').replace(', exomere', ' Exomere').replace(', supermere', ' Supermere')


def group_id(value):
    return re.sub('[^a-z0-9]+', '-', value.lower())


def overlap(left, right):
    common = len(left & right)
    return dict(paper_hits=len(left), reproduced_hits=len(right), shared=common,
                recall=common / len(left) if left else np.nan,
                precision=common / len(right) if right else np.nan,
                jaccard=common / len(left | right) if left | right else 1.)


def aggregate(partial=False):
    qc = []
    matrices = {}
    comparison = []
    for sp in ['homo', 'mus', 'canis']:
        columns = {}
        for sm in SAMPLES:
            if sm['species'] != sp:
                continue
            name = sm['library_name']
            path = ALIGN / name / 'complete.json'
            if not path.is_file():
                if partial:
                    continue
                raise FileNotFoundError(f'Library incomplete: {name}')
            status = json.loads(path.read_text())
            meta = json.loads((path.parent / 'em-meta.json').read_text())
            status['em_implementation_version'] = meta['version']
            with pysam.AlignmentFile(str(path.parent / 'hard.coord.bam'), 'rb') as bam:
                pg = [x for x in bam.header.to_dict().get('PG', []) if x.get('ID') == 'umi_em_dedup']
                status['hard_implementation_version'] = pg[-1]['VN'] if pg else 'unknown'
            status.update(gsm=sm['gsm'], group=sm['experiment_group'], condition=sm['condition'], replicate=int(sm['replicate']), run_count=int(sm['run_count']))
            text = (path.parent / 'bowtie2.log').read_text()
            percent = re.search(r'([\d.]+)% overall alignment rate', text)
            status['alignment_percent'] = float(percent[1]) if percent else np.nan
            emlog = (path.parent / 'em.log').read_text()
            status['em_converged'] = 'Converged.' in emlog
            iterations = re.findall(r'Iter\s+(\d+): L1 change=([\d.]+)', emlog)
            status['em_iterations'] = int(iterations[-1][0]) if iterations else 0
            status['em_last_relative_l1'] = float(iterations[-1][1]) / status['umi_groups'] if iterations and status['umi_groups'] else np.nan
            qc.append(status)
            df = pd.read_csv(path.parent / 'counts.tsv', sep='\t', index_col=0)
            if df.index.duplicated().any():
                raise ValueError(f'Duplicate transcript key: {name}')
            columns[name] = df['count']
        if not columns:
            continue
        fractional = pd.DataFrame(columns).fillna(0).sort_index()
        fractional.index.name = 'transcript_id'
        rounded = fractional.round().astype(np.int64)
        rounded.to_csv(ALIGN / f'count-matrix-{sp}.csv.gz', compression='gzip')
        fractional.to_csv(ALIGN / f'fractional-count-matrix-{sp}.csv.gz', compression='gzip')
        matrices[sp] = rounded
        author = pd.read_csv(RAW / f'GSE308686/processed/GSE308686_count_matrix_{sp}.csv.gz', index_col=0)
        union = author.index.union(rounded.index)
        for name in rounded:
            a = author[name].reindex(union, fill_value=0).to_numpy(dtype=float)
            b = rounded[name].reindex(union, fill_value=0).to_numpy(dtype=float)
            nonzero = (a > 0) | (b > 0)
            comparison.append(dict(library=name, species=sp, paper_umi_total=a.sum(), reproduced_umi_total=b.sum(),
                                   total_ratio=b.sum() / a.sum(), pearson=float(pearsonr(a, b).statistic),
                                   log1p_pearson=float(pearsonr(np.log1p(a), np.log1p(b)).statistic),
                                   spearman=float(spearmanr(a, b).statistic),
                                   exact_fraction_all=float((a == b).mean()),
                                   exact_fraction_nonzero=float((a[nonzero] == b[nonzero]).mean()),
                                   total_variation_distance=float(np.abs(a / a.sum() - b / b.sum()).sum() / 2),
                                   union_transcripts=len(union)))
    pd.DataFrame(qc).sort_values('sample').to_csv(ALIGN / 'library-qc.tsv', sep='\t', index=False)
    pd.DataFrame(comparison).to_csv(RESULT / 'count-comparison.tsv', sep='\t', index=False)
    if not partial and (len(qc) != 244 or sum(q['raw_reads'] for q in qc) != 8053285560):
        raise ValueError('Incomplete raw library aggregation')
    return pd.DataFrame(qc), pd.DataFrame(comparison)


def paper_families():
    records = []
    for file, table in [('media-4.xlsx', 'Supplementary Table 2'), ('media-5.xlsx', 'Supplementary Table 3')]:
        wb = openpyxl.load_workbook(RAW / 'supplementary' / file, data_only=True, read_only=True)
        for sh in wb:
            hit_class = 'strict'
            for number, row in enumerate(sh.values, 1):
                if isinstance(row[0], str) and row[0].startswith('Below = TP_directional'):
                    hit_class = 'directional'
                    continue
                if not isinstance(row[0], str) or row[0] == 'family' or not isinstance(row[1], (int, float)):
                    continue
                records.append(dict(table=table, source_sheet=sh.title, excel_row=number, hit_class=hit_class,
                                    family=row[0], avg_log2FC_pI=row[1], avg_log10padj=row[2], combined_zscore=row[3]))
    df = pd.DataFrame(records)
    if df.duplicated(['table', 'source_sheet', 'hit_class', 'family']).any():
        raise ValueError('Duplicate family within a paper hit class')
    df.to_csv(RESULT / 'paper-family-hits-separated.tsv', sep='\t', index=False)
    return df


def compare_families(modes=('author-paper-reanalysis', 'raw-reanalysis')):
    author = paper_families()
    rows, differences, consistency = [], [], []
    for (table, sheet, hit_class), frame in author.groupby(['table', 'source_sheet', 'hit_class'], sort=False):
        group = group_name(sheet)
        for mode in modes:
            file = RESULT / mode / group_id(group) / ('family-tp.csv' if hit_class == 'strict' else 'family-directional.csv')
            reproduced = pd.read_csv(file)
            left, right = set(frame.family), set(reproduced.family)
            row = dict(source_table=table, source_sheet=sheet, hit_class=hit_class, group=group, mode=mode, **overlap(left, right))
            shared = frame.merge(reproduced, on='family', suffixes=('_paper', '_ours'), validate='one_to_one')
            row['lfc_pearson_shared'] = shared.avg_log2FC_pI_paper.corr(shared.avg_log2FC_pI_ours) if len(shared) > 1 else np.nan
            rows.append(row)
            for family in sorted(left | right):
                differences.append(dict(source_table=table, source_sheet=sheet, hit_class=hit_class, group=group, mode=mode, family=family, in_paper=family in left, in_reproduction=family in right))
    # Independently test the paper's internal Source Data -> Supplementary Table consistency.
    annotation = {sp: pd.read_csv(RAW / f'rPAL-seq-source/data/annotation/transcript2family_{sp}.csv') for sp in ['homo', 'mus', 'canis']}
    for filename in ['media-1.xlsx', 'media-2.xlsx']:
        workbook = openpyxl.load_workbook(RAW / 'supplementary' / filename, data_only=True, read_only=True)
        for sheet in workbook.sheetnames:
            values = workbook[sheet].values
            frame = pd.DataFrame(values, columns=next(values))
            frame = frame.loc[frame.transcript_id.notna()]
            group = group_name(sheet)
            sp = next(s['species'] for s in SAMPLES if s['experiment_group'] == group)
            for hit_class in ['strict', 'directional']:
                reported = author.loc[(author.source_sheet == sheet) & (author.hit_class == hit_class), 'family']
                if reported.empty and group == 'DiFi':
                    reported = author.loc[(author.source_sheet == 'DiFi') & (author.hit_class == hit_class), 'family']
                if reported.empty:
                    continue
                eligible = frame.Significant_IPvsControl == True
                eligible &= (frame.Significant_IPvsInput == True) if hit_class == 'strict' else (pd.to_numeric(frame.log2FoldChange_pI, errors='coerce') > .5)
                tp = frame.loc[eligible]
                mapped = tp.merge(annotation[sp][['transcript_id', 'family']], on='transcript_id', how='left', validate='one_to_one')
                consistency.append(dict(workbook=filename, source_sheet=sheet, group=group, hit_class=hit_class,
                                        source_data_tp_transcripts=len(tp), source_data_tp_families=mapped.family.nunique(),
                                        **overlap(set(reported), set(mapped.family.dropna()))))
    pd.DataFrame(rows).to_csv(RESULT / 'family-comparison.tsv', sep='\t', index=False)
    pd.DataFrame(differences).to_csv(RESULT / 'family-membership-comparison.tsv', sep='\t', index=False)
    pd.DataFrame(consistency).to_csv(RESULT / 'paper-internal-family-consistency.tsv', sep='\t', index=False)
    return pd.DataFrame(rows)


def compare_source_data(modes=('author-paper-reanalysis', 'raw-reanalysis')):
    summaries = []
    metrics = ['baseMean_pI', 'log2FoldChange_pI', 'lfcSE_pI', 'padj_pI', 'log2FoldChange_cI', 'delta_log2FC', 'z_delta', 'padj_delta']
    for filename in ['media-1.xlsx', 'media-2.xlsx']:
        workbook = openpyxl.load_workbook(RAW / 'supplementary' / filename, data_only=True, read_only=True)
        for sheet in workbook.sheetnames:
            values = workbook[sheet].values
            paper = pd.DataFrame(values, columns=next(values))
            paper = paper.loc[paper.transcript_id.notna()]
            group = group_name(sheet)
            tp_paper = set(paper.loc[(paper.Significant_IPvsInput == True) & (paper.Significant_IPvsControl == True), 'transcript_id'])
            for mode in modes:
                reproduced = pd.read_csv(RESULT / mode / group_id(group) / 'wald-all.csv')
                merged = paper.merge(reproduced, on='transcript_id', suffixes=('_paper', '_ours'), validate='one_to_one')
                tp_ours = set(reproduced.loc[reproduced.true_positive, 'transcript_id'])
                for metric in metrics:
                    x = pd.to_numeric(merged[metric + '_paper'], errors='coerce')
                    y = pd.to_numeric(merged[metric + '_ours'], errors='coerce')
                    good = np.isfinite(x) & np.isfinite(y)
                    summaries.append(dict(workbook=filename, source_sheet=sheet, group=group, mode=mode, metric=metric,
                                          paper_tested=len(paper), ours_tested=len(reproduced), shared_tested=len(merged),
                                          comparable=int(good.sum()), pearson=x[good].corr(y[good]),
                                          median_abs_error=float((x[good] - y[good]).abs().median()),
                                          max_abs_error=float((x[good] - y[good]).abs().max()),
                                          **overlap(tp_paper, tp_ours)))
    pd.DataFrame(summaries).to_csv(RESULT / 'source-data-comparison.tsv', sep='\t', index=False)


def compare_variants(modes=('author', 'raw')):
    wb = openpyxl.load_workbook(RAW / 'supplementary/media-6.xlsx', data_only=True, read_only=True)
    table_map = [('Hematopoietic, total variants', 'hematopoietic', 'total'),
                 ('Non-hemat., total variants', 'non-hematopoietic', 'total'),
                 ('Hematopoietic, SGID%', 'hematopoietic', 'sgidshare'),
                 ('Non-hemat., SGID%', 'non-hematopoietic', 'sgidshare')]
    rows, members = [], []
    for sheet, sg, test in table_map:
        values = wb[sheet].values
        paper = pd.DataFrame(values, columns=next(values))
        paper = paper.loc[paper.chr_pos.notna()]
        for mode in modes:
            ours = pd.read_csv(RESULT / f'{mode}-variants' / f'{sg}.{test}.all.csv')
            hits = ours.loc[ours.hit]
            shared = paper.merge(hits, on='chr_pos', suffixes=('_paper', '_ours'), validate='one_to_one')
            paper_col = 'logOR_total' if test == 'total' else 'logOR_sgidshare'
            refs = pd.read_csv(ROOT / f'main/03-differential-compare/data/{mode}-variant-matrices/site-reference.csv.gz')
            annotated = hits.merge(refs, on='chr_pos', how='left', validate='one_to_one')
            left, right = set(paper.chr_pos), set(hits.chr_pos)
            rows.append(dict(source_sheet=sheet, mode=mode, super_group=sg, test=test, tested_sites=len(ours),
                             paper_U_fraction=(paper.ref_base == 'T').mean(), reproduced_U_fraction=(annotated.ref_base == 'T').mean(),
                             logOR_pearson_shared=shared[paper_col].corr(shared.logOR) if len(shared) > 1 else np.nan,
                             **overlap(left, right)))
            for site in sorted(left | right):
                members.append(dict(super_group=sg, test=test, mode=mode, chr_pos=site, in_paper=site in left, in_reproduction=site in right))
    pd.DataFrame(rows).to_csv(RESULT / 'variant-comparison.tsv', sep='\t', index=False)
    pd.DataFrame(members).to_csv(RESULT / 'variant-membership-comparison.tsv', sep='\t', index=False)
    return pd.DataFrame(rows)


def biological_summaries():
    all_hits = []
    for sm in SAMPLES:
        group = sm['experiment_group']
        if any(x['group'] == group for x in all_hits):
            continue
        hits = pd.read_csv(RESULT / 'raw-reanalysis' / group_id(group) / 'family-tp.csv')
        ann = pd.read_csv(RAW / f'rPAL-seq-source/data/annotation/transcript2family_{sm["species"]}.csv')
        biotypes = ann.groupby('family').biotype.agg(lambda x: ';'.join(sorted(set(x.dropna())))).to_dict()
        all_hits.append(dict(group=group, species=sm['species'], category=sm['category'], families=set(hits.family), biotypes=biotypes))
    rows = []
    for x in all_hits:
        for family in sorted(x['families']):
            rows.append(dict(group=x['group'], species=x['species'], category=x['category'], family=family, biotype=x['biotypes'].get(family, 'unmapped')))
    long = pd.DataFrame(rows)
    long.to_csv(RESULT / 'reproduced-family-hits.tsv', sep='\t', index=False)
    core_groups = {s['experiment_group'] for s in SAMPLES if s['species'] == 'homo' and s['category'] == 'cellular' and 'low-input' not in s['experiment_group']}
    core = long.loc[long.group.isin(core_groups)].groupby(['family', 'biotype']).group.agg(['nunique', lambda x: ';'.join(sorted(x))]).reset_index()
    core.columns = ['family', 'biotype', 'cell_lines_detected', 'cell_lines']
    core.sort_values(['cell_lines_detected', 'family'], ascending=[False, True]).to_csv(RESULT / 'human-cellular-core.tsv', sep='\t', index=False)
    ev_rows = []
    for cell in ['DiFi', 'MDCK']:
        cell_set = next(x['families'] for x in all_hits if x['group'] == cell)
        ev = [x for x in all_hits if x['group'] in {cell + ' sEV', cell + ' Exomere', cell + ' Supermere'}]
        secreted = set().union(*(x['families'] for x in ev))
        annotation = next(x['biotypes'] for x in all_hits if x['group'] == cell)
        for label, names in [('cellular-unique', cell_set - secreted), ('shared', cell_set & secreted), ('secreted-unique', secreted - cell_set)]:
            types = Counter(annotation.get(f, 'unmapped') for f in names)
            for bio, number in sorted(types.items()):
                ev_rows.append(dict(cell_line=cell, membership=label, biotype=bio, families=number, membership_total=len(names), fraction=number / len(names)))
    pd.DataFrame(ev_rows).to_csv(RESULT / 'extracellular-biotypes.tsv', sep='\t', index=False)


def compare_context_and_clustering():
    rows = []
    for sg in ['hematopoietic', 'non-hematopoietic']:
        author = pd.read_csv(RESULT / 'author-sequence-context' / f'{sg}.delta-gc.csv')
        raw = pd.read_csv(RESULT / 'raw-sequence-context' / f'{sg}.delta-gc.csv')
        joined = author.merge(raw, on='position', suffixes=('_author', '_raw'), validate='one_to_one')
        if len(joined) != 11:
            raise ValueError(f'Incomplete 11-mer comparison: {sg}')
        error = abs(joined.delta_gc_author - joined.delta_gc_raw)
        rows.append(dict(super_group=sg, delta_gc_pearson=joined.delta_gc_author.corr(joined.delta_gc_raw),
                         mean_absolute_error=error.mean(), maximum_absolute_error=error.max(),
                         author_center_delta_gc=joined.loc[joined.position == 0, 'delta_gc_author'].iloc[0],
                         raw_center_delta_gc=joined.loc[joined.position == 0, 'delta_gc_raw'].iloc[0],
                         significant_position_agreement=float(((joined.permutation_q_author < .05) == (joined.permutation_q_raw < .05)).mean())))
    pd.DataFrame(rows).to_csv(RESULT / 'sequence-context-comparison.tsv', sep='\t', index=False)
    clustering = []
    for mode in ['author-paper-reanalysis', 'raw-reanalysis']:
        frame = pd.read_csv(RESULT / f'{mode}-clustering/statistics.csv')
        if len(frame) != 4:
            raise ValueError(f'Incomplete clustering statistics: {mode}')
        frame.insert(0, 'mode', mode)
        clustering.append(frame)
    targets = pd.read_csv(ROOT / 'main/config/published-plot-targets.tsv', sep='\t')
    comparison = pd.concat(clustering).merge(targets, on=['comparison', 'metric'], validate='many_to_one')
    comparison['manova_significance_agrees'] = (comparison.manova_Wilks_p < .05) == (comparison.paper_manova_p < .05)
    comparison.to_csv(RESULT / 'clustering-comparison.tsv', sep='\t', index=False)


def figures(qc, counts, family, variants):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colors = ['#83639f', '#ea7827', '#c22f2f', '#449945', '#1f70a9']
    FIGURE.mkdir(exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    axes[0, 0].hist(qc.trimmed_reads / qc.raw_reads, bins=25, color=colors[0], edgecolor='white')
    axes[0, 0].set(xlabel='Reads retained after two-pass trimming', ylabel='Libraries', title='A. FASTQ preprocessing')
    for i, (sp, frame) in enumerate(counts.groupby('species')):
        axes[0, 1].scatter(frame.total_ratio, frame.pearson, label=sp, color=colors[i], s=20, alpha=.7)
    axes[0, 1].set(xlabel='Reproduced / author total UMI counts', ylabel='Pearson correlation', title='B. Independent counts vs GEO')
    axes[0, 1].legend(frameon=False)
    f = family.loc[(family['mode'] == 'raw-reanalysis') & (family.hit_class == 'strict')]
    family_points = axes[1, 0].scatter(f.paper_hits, f.reproduced_hits, c=f.jaccard, cmap='viridis', vmin=0, vmax=1, s=35)
    fig.colorbar(family_points, ax=axes[1, 0], label='Family Jaccard', shrink=.8)
    maximum = max(f.paper_hits.max(), f.reproduced_hits.max()) * 1.05
    axes[1, 0].plot([0, maximum], [0, maximum], color='gray', linestyle='--', linewidth=1)
    axes[1, 0].set(xlabel='Supplementary Table family hits', ylabel='Reproduced family hits', title='C. GlycoRNA hit calling')
    v = variants.loc[variants['mode'] == 'raw']
    x = np.arange(len(v))
    axes[1, 1].bar(x - .18, v.paper_hits, width=.36, label='Paper', color=colors[0])
    axes[1, 1].bar(x + .18, v.reproduced_hits, width=.36, label='Reproduced', color=colors[1])
    axes[1, 1].set_xticks(x, [f'{s}\n{t}' for s, t in zip(v.super_group, v.test)], fontsize=8)
    axes[1, 1].set(yscale='log', ylabel='IP-enriched sites (log scale)', title='D. Variant enrichment')
    axes[1, 1].legend(frameon=False)
    for suffix in ['png', 'pdf']:
        fig.savefig(FIGURE / f'reproduction-summary.{suffix}', dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    for i, comparison in enumerate(['lineage', 'extracellular']):
        for j, metric in enumerate(['weighted-z', 'expression']):
            frame = pd.read_csv(RESULT / 'raw-reanalysis-clustering' / f'{comparison}.{metric}.coordinates.csv')
            from scipy.spatial import ConvexHull
            for _, part in frame.groupby('cluster'):
                points = part[['UMAP1', 'UMAP2']].to_numpy()
                if len(points) >= 3 and np.linalg.matrix_rank(points - points.mean(axis=0)) == 2:
                    hull = ConvexHull(points)
                    axes[i, j].fill(points[hull.vertices, 0], points[hull.vertices, 1], color='gray', alpha=.12)
            for color, (category, part) in zip(colors, frame.groupby('origin')):
                axes[i, j].scatter(part.UMAP1, part.UMAP2, color=color, label=category, s=42)
                for row in part.itertuples():
                    axes[i, j].annotate(row.group, (row.UMAP1, row.UMAP2), xytext=(3, 4), textcoords='offset points', fontsize=8)
            axes[i, j].margins(x=.18, y=.12)
            axes[i, j].set(xlabel='UMAP1', ylabel='UMAP2', title=f'{comparison}: {metric}')
            axes[i, j].legend(frameon=False, fontsize=8)
    for suffix in ['png', 'pdf']:
        fig.savefig(FIGURE / f'raw-clustering-summary.{suffix}', dpi=180)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--aggregate-only', action='store_true')
    ap.add_argument('--partial', action='store_true')
    args = ap.parse_args()
    qc, counts = aggregate(partial=args.partial)
    if args.aggregate_only:
        print(f'Aggregated {len(qc)} libraries')
        return
    families = compare_families()
    compare_source_data()
    variants = compare_variants()
    compare_context_and_clustering()
    biological_summaries()
    figures(qc, counts, families, variants)
    input_status = json.loads((ROOT / 'main/01-preprocess/result/input-verification.json').read_text())
    pileups = [json.loads(p.read_text()) for p in (ROOT / 'main/03-differential-compare/data/pileup').glob('*.complete.json')]
    expected = {s['library_name'] for s in SAMPLES}
    if {p['library'] for p in pileups} != expected or any(p['status'] != 'PASS' for p in pileups):
        raise ValueError('Incomplete or failed pileup validation')
    if input_status['passed'] != 624 or input_status['runs'] != 624:
        raise ValueError('Input integrity verification incomplete')
    for mode in ['raw-reanalysis', 'author-paper-reanalysis']:
        if len(pd.read_csv(RESULT / mode / 'group-summary.csv')) != 23:
            raise ValueError(f'Incomplete DESeq2 groups: {mode}')
    if not np.all(abs(qc.count_sum - qc.umi_groups) < .02) or not np.all(qc.hard_bam_reads == qc.umi_groups):
        raise ValueError('Library conservation check failed')
    summary = dict(libraries=len(qc), runs=sum(qc.run_count), raw_reads=int(qc.raw_reads.sum()),
                   trimmed_reads=int(qc.trimmed_reads.sum()), umi_groups=int(qc.umi_groups.sum()),
                   minimum_count_pearson=float(counts.pearson.min()), median_count_pearson=float(counts.pearson.median()),
                   median_count_log1p_pearson=float(counts.log1p_pearson.median()),
                   minimum_total_umi_ratio=float(counts.total_ratio.min()), maximum_total_umi_ratio=float(counts.total_ratio.max()),
                   em_converged_libraries=int(qc.em_converged.sum()), em_maxiter_libraries=int((~qc.em_converged).sum()),
                   input_integrity=input_status, pileups=len(pileups), deseq2_groups=23,
                   technical_status='PASS', comparison_status='quantified; exact equality assessed per table and hit class',
                   all_em_counts_conserved=bool(np.all(abs(qc.count_sum - qc.umi_groups) < .02)),
                   all_hard_bams_conserved=bool(np.all(qc.hard_bam_reads == qc.umi_groups)))
    (RESULT / 'acceptance-summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
