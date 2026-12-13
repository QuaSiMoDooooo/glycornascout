#!/usr/bin/env python3
# Purpose: Document small-RNA design, quantification and exact type-level comparisons
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-11-06
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT.parents[1] / 'rawdata/newdata/24-Cell-rerun-GSE224128'
SAMPLES = ['HoxB8_Input', 'HoxB8_Bio', 'HoxB8_WGA', 'DiffHoxB8_Input',
           'DiffHoxB8_Bio', 'DiffHoxB8_WGA', 'DiffHoxB8_BioPNG', 'pMN_Input', 'pMN_WGA']
PAIRS = [('HoxB8_Input', 'HoxB8_Bio'), ('HoxB8_Input', 'HoxB8_WGA'),
         ('DiffHoxB8_Input', 'DiffHoxB8_Bio'), ('DiffHoxB8_Input', 'DiffHoxB8_WGA'),
         ('DiffHoxB8_Input', 'DiffHoxB8_BioPNG'), ('pMN_Input', 'pMN_WGA')]
TYPE_ORDER = ['rRNA', 'tRNA', 'snoRNA', 'snRNA', 'miRNA', 'pre_miRNA', 'ncRNA',
              'precursor_RNA', 'sRNA', 'antisense_RNA', 'SRP_RNA', 'Y_RNA',
              'RNase_MRP_RNA', 'RNase_P_RNA', 'other', 'Genome']


def save(frame, name):
    frame.to_csv(ROOT / 'result' / name, sep='\t', index=False)


def markdown(frame):
    def fmt(value):
        if isinstance(value, (float, np.floating)):
            return f'{value:.6f}'
        return str(value).replace('|', '\\|')
    rows = ['| ' + ' | '.join(map(str, frame.columns)) + ' |',
            '| ' + ' | '.join(['---'] * len(frame.columns)) + ' |']
    rows += ['| ' + ' | '.join(fmt(v) for v in row) + ' |'
             for row in frame.itertuples(index=False, name=None)]
    return '\n'.join(rows)


def type_count(frame, types):
    return frame.RNAtype.value_counts().reindex(types, fill_value=0).astype(int)


def write_pmn_report(rerun, raw, author, s2, qc, types):
    """Report the complete PMN candidate set and recall against published S2 calls."""
    selected = (rerun.pMN_WGA_FDR < .05) & (rerun.pMN_WGA_fold >= 4)
    pmn = rerun.loc[selected].copy()
    assert selected.equals(rerun.pMN_WGA_Enriched)
    assert len(pmn) == 1915
    author_calls = set(s2.index[pd.to_numeric(s2.PMN_WGA_Enriched, errors='coerce').eq(1)])
    ids = set(pmn.index)
    recovered = ids & author_calls
    in_s2 = ids & set(s2.index)
    shared = pmn.index.intersection(author.index)
    detail = pmn[['RNAname', 'RNAtype', 'stage', 'Start', 'End', 'ReverseStrand',
                  'pMN_Input', 'pMN_WGA', 'pMN_WGA_fold', 'pMN_WGA_P', 'pMN_WGA_FDR']].copy()
    detail['length_nt'] = detail.index.str.len()
    detail['pMN_Input_raw_reads'] = raw.loc[detail.index, 'pMN_Input']
    detail['pMN_WGA_raw_reads'] = raw.loc[detail.index, 'pMN_WGA']
    detail['in_author_GEO'] = detail.index.isin(author.index)
    detail['in_author_S2'] = detail.index.isin(s2.index)
    detail['author_S2_PMN_enriched'] = detail.index.isin(author_calls)
    detail['author_GEO_RNAtype'] = author.RNAtype.reindex(detail.index)
    detail['author_GEO_pMN_Input_RPM'] = author.pMN_Input.reindex(detail.index)
    detail['author_GEO_pMN_WGA_RPM'] = author.pMN_WGA.reindex(detail.index)
    detail['author_S2_RNAtype'] = s2.RNAtype.reindex(detail.index)
    detail['author_S2_PMN_flag'] = s2.PMN_WGA_Enriched.reindex(detail.index)
    detail['author_S2_PMN_FDR'] = s2.PMN_WGA_FDR.reindex(detail.index)
    detail.reset_index().to_csv(ROOT/'result/pmn-glycorna-candidates.tsv', sep='\t', index=False, na_rep='NA')

    distribution, recall_rows = [], []
    for typ in types:
        native = pmn.loc[pmn.RNAtype.eq(typ)]
        a = {seq for seq in author_calls if s2.at[seq, 'RNAtype'] == typ}
        found = a & ids
        same = {seq for seq in found if pmn.at[seq, 'RNAtype'] == typ}
        fixed_s2 = {seq for seq in in_s2 if s2.at[seq, 'RNAtype'] == typ}
        distribution.append({'RNAtype': typ, 'candidate_sequences': len(native),
                             'percent_1915_sequences': len(native)/len(pmn)*100,
                             'pMN_WGA_raw_reads': int(raw.loc[native.index, 'pMN_WGA'].sum()),
                             'percent_all_PMN_WGA_mapped_reads': native.pMN_WGA.sum()/10000,
                             'in_author_GEO': int(native.index.isin(author.index).sum()),
                             'in_author_S2': int(native.index.isin(s2.index).sum())})
        recall_rows.append({'RNAtype': typ, 'author_S2_candidates': len(a),
                            'recovered_sequences': len(found), 'missed_sequences': len(a-ids),
                            'sequence_recall_pct': len(found)/len(a)*100 if a else np.nan,
                            'same_type_recovered': len(same), 'reclassified_recovered': len(found-same),
                            'same_type_recall_pct': len(same)/len(a)*100 if a else np.nan,
                            'rerun_S2_candidates_author_type': len(fixed_s2),
                            'additional_S2_candidates_author_type': len(fixed_s2-a)})
    distribution = pd.DataFrame(distribution)
    recalls = pd.DataFrame(recall_rows)
    save(distribution, 'pmn-glycorna-type-distribution.tsv')
    recalls.to_csv(ROOT/'result/pmn-glycorna-type-recall.tsv', sep='\t', index=False, na_rep='NA')
    benchmark = s2.loc[sorted(author_calls)].copy()
    benchmark = benchmark[['RNAtype', 'PMN_Input', 'PMN_WGA', 'PMN_WGA_FDR', 'PMN_WGA_Enriched']]
    benchmark = benchmark.rename(columns={'RNAtype': 'author_RNAtype'})
    benchmark['rerun_selected'] = benchmark.index.isin(ids)
    benchmark['rerun_RNAtype'] = rerun.RNAtype.reindex(benchmark.index)
    benchmark['same_type_recovered'] = benchmark.rerun_selected & benchmark.author_RNAtype.eq(benchmark.rerun_RNAtype)
    benchmark.reset_index().to_csv(ROOT/'result/pmn-glycorna-author-recall-details.tsv', sep='\t', index=False)
    reclassified = benchmark.loc[benchmark.rerun_selected & ~benchmark.same_type_recovered]
    transitions = reclassified.groupby(['author_RNAtype', 'rerun_RNAtype']).size().rename('sequences').reset_index()
    save(transitions, 'pmn-glycorna-recovered-type-transitions.tsv')
    extra_ids = sorted(in_s2-author_calls)
    extras = s2.loc[extra_ids, ['RNAtype', 'PMN_Input', 'PMN_WGA', 'PMN_WGA_FDR', 'PMN_WGA_Enriched']].copy()
    extras['rerun_RNAtype'] = pmn.loc[extra_ids, 'RNAtype']
    extras['rerun_fold'] = pmn.loc[extra_ids, 'pMN_WGA_fold']
    extras['rerun_FDR'] = pmn.loc[extra_ids, 'pMN_WGA_FDR']
    extras.reset_index().to_csv(ROOT/'result/pmn-glycorna-s2-additional.tsv', sep='\t', index=False)
    same_type = int(benchmark.same_type_recovered.sum())
    metrics = []
    for sample in ['pMN_Input', 'pMN_WGA']:
        x, y = author.loc[shared, sample], pmn.loc[shared, sample]
        metrics.append({'sample': sample, 'shared_candidates': len(shared),
                        'RPM_pearson': float(x.corr(y)),
                        'log2_RPM_plus1_pearson': float(np.log2(x+1).corr(np.log2(y+1))),
                        'max_absolute_RPM_error': float((x-y).abs().max())})
    metrics = pd.DataFrame(metrics)
    save(metrics, 'pmn-glycorna-rpm-comparison.tsv')
    summary = {'candidate_sequences': len(pmn), 'native_annotation_categories': int(pmn.RNAtype.nunique()),
               'in_author_GEO': len(shared), 'absent_from_author_GEO': len(pmn)-len(shared),
               'in_author_S2': len(in_s2), 'outside_author_S2': len(ids-in_s2),
               'author_S2_candidates': len(author_calls), 'recovered_author_S2_candidates': len(recovered),
               'missed_author_S2_candidates': len(author_calls-ids),
               'S2_sequence_recall_pct': len(recovered)/len(author_calls)*100,
               'S2_call_agreement_precision_pct': len(recovered)/len(in_s2)*100,
               'S2_call_jaccard_pct': len(recovered)/len(ids.intersection(s2.index)|author_calls)*100,
               'same_type_recovered_author_S2_candidates': same_type,
               'same_type_recall_pct': same_type/len(author_calls)*100,
               'reclassified_recovered_author_S2_candidates': len(reclassified),
               'additional_S2_candidates': len(extra_ids),
               'PMN_Input_zero_candidates': int(pmn.pMN_Input.eq(0).sum()),
               'candidate_percent_all_PMN_WGA_mapped_reads': float(pmn.pMN_WGA.sum()/10000),
               'PMN_WGA_total_mapped_reads': int(qc.at['pMN_WGA', 'total_mapped']),
               'full_set_author_recall': None,
               'full_set_author_recall_reason': 'Published full GEO table has RPM but no full PMN FDR/call truth set; S2 is a high-abundance subset.'}
    (ROOT/'result/pmn-glycorna-reproduction-summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2)+'\n')
    display_recall = recalls.loc[(recalls.author_S2_candidates+recalls.rerun_S2_candidates_author_type+
                                 distribution.candidate_sequences)>0].copy()
    totals = {col: recalls[col].sum() for col in recalls.columns if col != 'RNAtype' and not col.endswith('_pct')}
    totals.update(RNAtype='合计', sequence_recall_pct=summary['S2_sequence_recall_pct'], same_type_recall_pct=summary['same_type_recall_pct'])
    display_recall = pd.concat([display_recall, pd.DataFrame([totals])], ignore_index=True)
    shown = display_recall[['RNAtype', 'author_S2_candidates', 'recovered_sequences', 'missed_sequences',
                            'sequence_recall_pct', 'same_type_recovered', 'reclassified_recovered',
                            'same_type_recall_pct', 'additional_S2_candidates_author_type']].rename(columns={
        'RNAtype': '作者RNA类型', 'author_S2_candidates': '作者S2候选', 'recovered_sequences': '序列找回',
        'missed_sequences': '遗漏', 'sequence_recall_pct': '序列召回率(%)',
        'same_type_recovered': '同类型找回', 'reclassified_recovered': '找回但类型改变',
        'same_type_recall_pct': '同类型召回率(%)', 'additional_S2_candidates_author_type': 'S2额外候选(作者类型)'})
    shown = shown.astype(object).where(pd.notna(shown), '—')
    metrics_shown = metrics.copy()
    for col in ['RPM_pearson', 'log2_RPM_plus1_pearson']:
        metrics_shown[col] = metrics_shown[col].map(lambda value: f'{value:.16g}')
    lines = ['### 5.0 论文九库>100口径：PMN 1,915条候选的复现与逐类型召回', '',
             '**本节保存论文九库总count>100口径的1,915条PMN候选。正式30×默认结果为PMN两库3,244条，见根目录README.md。** 统计单位为精确ReadSeq片段/异构体，不是1,915个基因；16,999条是九文库可检验小RNA集合，12,346条是跨细胞来源六比较并集。七物种参考条数与索引PASS属于参考资源验收。', '',
             '筛选：剪切后长度≥16 nt、九文库总counts>100；以全部mapped read权重归一化RPM，PMN-WGA/PMN-Input右尾Fisher检验并在全部16,999条序列中BH校正，FDR<0.05且RPM比≥4。直接从本次独立检验表重选，未以作者候选名单限制发现。', '',
             f"1,915条占PMN-WGA全部mapped reads的 **{summary['candidate_percent_all_PMN_WGA_mapped_reads']:.6f}%**；其中{summary['PMN_Input_zero_candidates']}条input计数为0，按既定规则fold=Inf，仍须满足FDR阈值。共{summary['in_author_GEO']:,}条在作者GEO全量序列表中出现，另{summary['absent_from_author_GEO']}条未出现；这是序列覆盖核对，不能当成完整glycoRNA召回率或将未出现条目直接判为假阳性。", '',
             '#### 完整候选集合的类型与丰度', '',
             markdown(distribution.loc[distribution.candidate_sequences>0].rename(columns={
                 'RNAtype': '本次RNA类型', 'candidate_sequences': '候选序列数',
                 'percent_1915_sequences': '占1915条(%)', 'pMN_WGA_raw_reads': 'PMN-WGA reads',
                 'percent_all_PMN_WGA_mapped_reads': '占全部PMN-WGA mapped reads(%)',
                 'in_author_GEO': '作者GEO中存在', 'in_author_S2': 'S2内本次候选'})), '',
             '类型取本次独立代表注释，Genome表示ncRNA未命中后的基因组比对类别。条数百分比以1,915为分母，reads百分比以全部PMN-WGA mapped reads为分母；两者不可混用。', '',
             '#### 与原文可直接比较的范围及复现效果', '',
             f"1,915条中 **{len(in_s2)}条在作者S2的865条高丰度展示范围内，{len(ids-in_s2):,}条在其范围外**。作者S2原始PMN富集标记102条，本次找回102/102，序列召回率100%；S2内本次105条与原始标记的precision/Jaccard均为{summary['S2_call_agreement_precision_pct']:.6f}%。这是S2标记的一致性指标，不是1,915条候选的生物学真阳性率。", '',
             '**作者GEO全表公开RPM，但没有覆盖全量序列的PMN FDR/富集标记真值表，因此1,915条全量候选相对作者完整glycoRNA集合的召回率无法直接计算（NA）。** 不用102作为全量1,915条的分母，也不把S2之外1,810条称为复现新增或错误。', '',
             markdown(metrics_shown), '',
             '上表只比较作者GEO与本次共同的1,899条PMN候选，分别核对input与WGA的RPM；表达相关性不替代富集标记或类型一致性。', '',
             '#### 逐RNA类型召回表（作者S2的PMN候选为基准）', '',
             '按ReadSeq精确匹配；每行分母为该作者RNA类型的S2原始PMN候选数。序列召回允许本次类型变化；同类型召回同时要求序列找回及类型一致。额外候选也按作者S2类型归类，零分母记为—。完整1,915条的独立类型分布见上表，不与此表分母混合。', '',
             markdown(shown), '',
             f"102条作者候选中 **{same_type}条同类型找回（{summary['same_type_recall_pct']:.6f}%），{len(reclassified)}条找回但类型改变**。因此本次序列召回为100%，RNA类型复现并非完全一致；对应转换如下。", '',
             markdown(transitions), '',
             'S2额外3条的作者PMN_Input均为0，原始PMN_WGA_Enriched为#DIV/0!，作者FDR与RPM按本次相同阈值重算也应入选；本次按数值1定义作者原始calls，保留该差异。逐条序列、作者标记及本次fold/FDR见 [S2额外候选](result/pmn-glycorna-s2-additional.tsv)。', '',
             '文件：[完整1,915条候选与逐序列作者核对](result/pmn-glycorna-candidates.tsv)、[完整类型分布](result/pmn-glycorna-type-distribution.tsv)、[逐类型召回表](result/pmn-glycorna-type-recall.tsv)、[作者102条逐序列召回及类型核对](result/pmn-glycorna-author-recall-details.tsv)、[类型转换](result/pmn-glycorna-recovered-type-transitions.tsv)、[候选RPM对照](result/pmn-glycorna-rpm-comparison.tsv)、[复现汇总](result/pmn-glycorna-reproduction-summary.json)、[1,915条FASTA](result/glycorna-enriched-pmn-wga.fasta)。', '',
             '这些结果定义为实验纯化相对input富集的glycoRNA候选；测序富集与RNA来源注释不等于逐分子糖基化化学验证。', '']
    (ROOT/'docs/pmn-glycorna-reproduction.md').write_text('\n'.join(lines), encoding='utf-8')


def main():
    rerun = pd.read_csv(ROOT / 'result/small-rna-normalized-and-tests.tsv.gz', sep='\t').set_index('ReadSeq')
    raw = pd.read_csv(ROOT / 'result/small-rna-raw-counts.tsv.gz', sep='\t').set_index('ReadSeq')
    author = pd.read_csv(SOURCE / 'GSE224128/processed/GSE224128_Mouse_nonmiR_isoform_Normalized_Unique_Seq_summary_f100.txt.gz', sep='\t').set_index('ReadSeq')
    s2 = pd.read_csv(SOURCE / 'author-results/table-s2-all-sequence-isoforms.tsv', sep='\t').set_index('ReadSeq')
    qc = pd.read_csv(ROOT / 'result/small-rna-mapping-qc.tsv', sep='\t').set_index('sample')
    samples = pd.read_csv(ROOT / 'config/samples.tsv', sep='\t').set_index('GEO_RPM_column')
    assert all(x.index.is_unique for x in [rerun, raw, author, s2])
    assert raw.index.equals(rerun.index) and s2.index.isin(rerun.index).all()
    types = TYPE_ORDER + sorted((set(author.RNAtype) | set(rerun.RNAtype)) - set(TYPE_ORDER))

    designs = []
    stages = []
    for sample in SAMPLES:
        row = samples.loc[sample]
        cell = 'HOXB8 未分化细胞' if sample.startswith('HoxB8') else ('HOXB8 分化中性粒细胞' if sample.startswith('Diff') else '小鼠原代骨髓中性粒细胞 PMN')
        route = 'Input：总 RNA 中 <300 nt 凝胶纯化组分' if sample.endswith('Input') else ('WGA 凝集素亲和纯化' if sample.endswith('WGA') else 'Ac4ManNAz/DBCO-biotin/streptavidin 纯化')
        inp = ('HoxB8_Input' if sample.startswith('HoxB8') else 'DiffHoxB8_Input' if sample.startswith('Diff') else 'pMN_Input')
        designs.append({'sample': sample, 'GSM': row.GSM, 'SRR': row.SRR, 'cell_source': cell,
                        'purification': route, 'PNGase_F': '纯化后、建库前消化并再提取' if sample.endswith('BioPNG') else '未标记为 PNG 文库',
                        'input_control': '自身为输入对照' if sample.endswith('Input') else inp,
                        'layout': 'SE101', 'instrument': row.instrument, 'raw_reads': int(row.ENA_read_count_spots_or_pairs),
                        'FASTQ': Path(row.fastq_files).name, 'FASTQ_bytes': int(row.fastq_total_bytes),
                        'deposited_libraries': 1})
        prep = pd.read_csv(ROOT / 'result' / f'{sample}.preprocess.tsv', sep='\t').set_index('metric').value
        stages.append({'sample': sample, 'raw_reads': int(prep.raw_reads), 'adapter_trimmed_reads': int(prep.adapter_trimmed_reads),
                       'discarded_length_lt16_reads': int(prep.raw_reads - prep.retained_reads),
                       'retained_ge16_reads': int(prep.retained_reads), 'collapsed_unique_queries': int(prep.unique_retained),
                       'adapter_filter_reads': int(qc.loc[sample, 'adapter_reads']), 'ncRNA_mapped_reads': int(qc.loc[sample, 'ncrna']),
                       'mm10_fallback_reads': int(qc.loc[sample, 'genome']), 'all_mapped_reads': int(qc.loc[sample, 'total_mapped']),
                       'unmapped_reads': int(qc.loc[sample, 'unmapped_reads']),
                       'all_mapped_pct_raw': qc.loc[sample, 'total_mapped'] / prep.raw_reads * 100,
                       'all_mapped_pct_retained': qc.loc[sample, 'total_mapped'] / prep.retained_reads * 100,
                       'post_total100_nonzero_sequences': int((raw[sample] > 0).sum()),
                       'post_total100_reads': int(raw[sample].sum())})
    design = pd.DataFrame(designs)
    stage = pd.DataFrame(stages)
    save(design, 'small-rna-experiment-design.tsv')
    save(stage, 'small-rna-stage-qc.tsv')
    comparisons = pd.DataFrame([{'purified_sample': p, 'input_sample': i,
                                 'purpose': 'PNGase F 建库影响对照，同时仍与 input 检验富集' if p.endswith('BioPNG') else '相对同来源 input 的序列富集'} for i, p in PAIRS])
    save(comparisons, 'small-rna-comparison-design.tsv')

    author_sets = {}
    rerun_sets = {}
    for _, pur in PAIRS:
        author_sets[pur] = set(s2.index[pd.to_numeric(s2[pur.replace('pMN', 'PMN') + '_Enriched'], errors='coerce').eq(1)])
        rerun_sets[pur] = set(rerun.index[rerun[pur + '_Enriched']])
    author_sets['union_S2'] = set().union(*author_sets.values())
    full_union = set().union(*rerun_sets.values())
    rerun_sets['union_S2'] = full_union
    high = set(rerun.index[rerun[SAMPLES].max(axis=1) > 200])
    scopes = [('GEO_all', author), ('rerun_all', rerun), ('author_S2_all', s2),
              ('rerun_maxRPM_gt200', rerun.loc[sorted(high)]),
              ('rerun_full_enriched_union', rerun.loc[sorted(full_union)]),
              ('rerun_full_enriched_PMN', rerun.loc[sorted(rerun_sets['pMN_WGA'])]),
              ('author_S2_enriched_union', s2.loc[sorted(author_sets['union_S2'])]),
              ('rerun_S2_enriched_union', rerun.loc[sorted(full_union & set(s2.index))]),
              ('author_S2_enriched_PMN', s2.loc[sorted(author_sets['pMN_WGA'])]),
              ('rerun_S2_enriched_PMN', rerun.loc[sorted(rerun_sets['pMN_WGA'] & set(s2.index))])]
    dist = []
    scope_rows = []
    for name, frame in scopes:
        scope_rows.append({'scope': name, 'sequence_isoforms': len(frame), 'annotation_categories_including_Genome': frame.RNAtype.nunique(),
                           'representative_RNAnames': frame.RNAname.nunique(),
                           'label_source': 'author' if name.startswith(('GEO', 'author')) else 'rerun'})
        for typ in types:
            sub = frame.loc[frame.RNAtype == typ]
            dist.append({'scope': name, 'RNAtype': typ, 'sequence_isoforms': len(sub),
                         'sequence_percent': 100 * len(sub) / len(frame),
                         'representative_RNAnames': sub.RNAname.nunique(), 'scope_total': len(frame)})
    dist = pd.DataFrame(dist)
    save(dist, 'small-rna-type-distribution.tsv')
    save(pd.DataFrame(scope_rows), 'small-rna-counting-universes.tsv')
    full_types = []
    for _, pur in PAIRS:
        sub = rerun.loc[sorted(rerun_sets[pur])]
        for typ in types:
            chosen = sub.loc[sub.RNAtype == typ]
            full_types.append({'comparison': pur, 'RNAtype': typ,
                               'sequence_isoforms': len(chosen),
                               'representative_RNAnames': chosen.RNAname.nunique(),
                               'percent_comparison_sequences': 100*len(chosen)/len(sub),
                               'purified_RPM_sum': chosen[pur].sum(),
                               'purified_pct_all_mapped': chosen[pur].sum()/10000})
    save(pd.DataFrame(full_types), 'small-rna-full-type-calls-by-comparison.tsv')

    shared = author.index.intersection(rerun.index)
    annotation = author.loc[shared, ['RNAname', 'RNAtype']].add_prefix('author_').join(
        rerun.loc[shared, ['RNAname', 'RNAtype', 'stage', 'NumOfMatch']].add_prefix('rerun_'))
    annotation['type_equal'] = annotation.author_RNAtype == annotation.rerun_RNAtype
    annotation['representative_name_equal'] = annotation.author_RNAname == annotation.rerun_RNAname
    annotation['in_S2'] = annotation.index.isin(s2.index)
    annotation.to_csv(ROOT / 'result/small-rna-shared-annotation-comparison.tsv.gz', sep='\t')
    transitions = annotation.groupby(['author_RNAtype', 'rerun_RNAtype']).size().rename('sequence_isoforms').reset_index()
    save(transitions, 'small-rna-type-transitions.tsv')
    geo_type = []
    for typ in types:
        ac = int((author.RNAtype == typ).sum()); rc = int((rerun.RNAtype == typ).sum())
        same = int(((annotation.author_RNAtype == typ) & (annotation.rerun_RNAtype == typ)).sum())
        lost = int(((annotation.author_RNAtype == typ) & (annotation.rerun_RNAtype != typ)).sum())
        gained = int(((annotation.author_RNAtype != typ) & (annotation.rerun_RNAtype == typ)).sum())
        missing = int((author.loc[~author.index.isin(rerun.index)].RNAtype == typ).sum())
        new = int((rerun.loc[~rerun.index.isin(author.index)].RNAtype == typ).sum())
        assert rc - ac == -missing + new - lost + gained
        geo_type.append({'RNAtype': typ, 'author_GEO_sequences': ac, 'rerun_sequences': rc, 'delta': rc-ac,
                         'shared_same_type': same, 'author_only_sequences': missing, 'rerun_only_sequences': new,
                         'shared_reclassified_out': lost, 'shared_reclassified_in': gained})
    geo_type = pd.DataFrame(geo_type)
    save(geo_type, 'small-rna-geo-type-comparison.tsv')

    call_rows = []
    pmn_abundance = []
    for comp in [p for _, p in PAIRS] + ['union_S2']:
        aseq = author_sets[comp]
        rseq = rerun_sets[comp] & set(s2.index)
        for typ in types:
            aa = {s for s in aseq if s2.at[s, 'RNAtype'] == typ}
            rr_native = {s for s in rseq if rerun.at[s, 'RNAtype'] == typ}
            rr_fixed = {s for s in rseq if s2.at[s, 'RNAtype'] == typ}
            call_rows.append({'comparison': comp, 'RNAtype': typ, 'author_calls': len(aa),
                              'rerun_native_type_calls': len(rr_native), 'native_delta': len(rr_native)-len(aa),
                              'rerun_author_type_calls': len(rr_fixed), 'fixed_delta': len(rr_fixed)-len(aa),
                              'shared_calls_fixed_type': len(aa & rr_fixed), 'missed_author_calls': len(aa-rr_fixed),
                              'additional_rerun_calls': len(rr_fixed-aa)})
            if comp == 'pMN_WGA':
                pmn_abundance.append({'RNAtype': typ, 'author_S2_calls': len(aa), 'rerun_S2_native_calls': len(rr_native),
                                      'author_enriched_pct_all_mapped': s2.loc[sorted(aa), 'PMN_WGA'].sum()/10000,
                                      'rerun_enriched_native_pct_all_mapped': rerun.loc[sorted(rr_native), 'pMN_WGA'].sum()/10000,
                                      'rerun_enriched_fixed_pct_all_mapped': rerun.loc[sorted(rr_fixed), 'pMN_WGA'].sum()/10000})
    call_rows = pd.DataFrame(call_rows)
    pmn_abundance = pd.DataFrame(pmn_abundance)
    save(call_rows, 'small-rna-s2-type-call-comparison.tsv')
    save(pmn_abundance, 'small-rna-pmn-enriched-type-abundance.tsv')

    mapped = []
    for sample in SAMPLES:
        for col in qc.columns:
            if not col.startswith('type_'):
                continue
            mapped.append({'sample': sample, 'RNAtype': col[5:], 'raw_read_weight': int(qc.loc[sample, col]),
                           'percent_all_mapped': qc.loc[sample, col]/qc.loc[sample, 'total_mapped']*100})
    mapped = pd.DataFrame(mapped)
    assert mapped.groupby('sample').raw_read_weight.sum().reindex(SAMPLES).equals(qc.loc[SAMPLES, 'total_mapped'].astype('int64'))
    save(mapped, 'small-rna-all-mapped-type-abundance.tsv')
    abundance = []
    for sample in SAMPLES:
        for typ in types:
            ashared = annotation.index[annotation.author_RNAtype == typ]
            rshared = annotation.index[annotation.rerun_RNAtype == typ]
            abundance.append({'sample': sample, 'RNAtype': typ,
                              'author_GEO_pct_all_mapped': author.loc[author.RNAtype == typ, sample].sum()/10000,
                              'rerun_filtered_pct_all_mapped': rerun.loc[rerun.RNAtype == typ, sample].sum()/10000,
                              'author_shared_pct_all_mapped': author.loc[ashared, sample].sum()/10000,
                              'rerun_shared_native_pct_all_mapped': rerun.loc[rshared, sample].sum()/10000,
                              'rerun_shared_author_type_pct_all_mapped': rerun.loc[ashared, sample].sum()/10000})
    abundance = pd.DataFrame(abundance)
    save(abundance, 'small-rna-geo-type-abundance-comparison.tsv')

    change = int((~annotation.type_equal).sum())
    s2change = int((s2.RNAtype != rerun.loc[s2.index, 'RNAtype']).sum())
    key = ['TCTTAGATCGATGTGGTGCTC', 'CTCTTAGATCGATGTGGTGCTC']
    keys = pd.DataFrame({'ReadSeq': key, 'length_nt': [len(x) for x in key],
                         'rerun_PMN_WGA_raw_reads': raw.loc[key, 'pMN_WGA'].values,
                         'author_PMN_WGA_pct': s2.loc[key, 'PMN_WGA'].values/10000,
                         'rerun_PMN_WGA_pct': rerun.loc[key, 'pMN_WGA'].values/10000})
    save(keys, 'small-rna-45s-key-count-comparison.tsv')
    summary = {'shared_sequences': len(shared), 'shared_type_changes': change,
               'shared_representative_name_changes': int((~annotation.representative_name_equal).sum()),
               'S2_type_changes': s2change, 'rerun_high_abundance_sequences': len(high),
               'final_full_union': len(full_union), 'final_PMN': len(rerun_sets['pMN_WGA']),
               'author_S2_union': len(author_sets['union_S2']), 'rerun_S2_union': len(full_union & set(s2.index)),
               'all_mapped_weight': int(qc.total_mapped.sum()),
               'type_call_rows': len(call_rows), 'all_author_calls_recovered': bool((call_rows.missed_author_calls==0).all())}
    (ROOT/'result/small-rna-type-summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2)+'\n')

    write_pmn_report(rerun, raw, author, s2, qc, types)
    write_experiment(design, stage, comparisons)
    write_type_report(rerun, raw, s2, types, dist, scope_rows, geo_type, transitions,
                      call_rows, pmn_abundance, mapped, abundance, keys, summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def write_experiment(design, stage, comparisons):
    text = '''### 2.1 小 RNA 实验设计与处理目的

研究对象是小鼠未分化 HOXB8 细胞、HOXB8 分化得到的中性粒细胞，以及原代骨髓中性粒细胞（PMN）。实验从对应细胞的总 RNA 出发，以两种不同原理富集 glycoRNA，并与同细胞来源的 input 小 RNA 比较；它不是 poly(A) 转录组，也不是四个 exRNaseA/mock RNA-seq 文库。

| 组分/处理 | 实际实验步骤 | 回答的问题 |
| --- | --- | --- |
| Input | TRIzol 提取总 RNA，按论文进行 Proteinase K 处理并再次纯化；GEO 明确 input 经丙烯酰胺凝胶选取 <300 nt 小 RNA | 同一细胞来源的小 RNA 丰度背景；不是未剪切总 RNA 文库 |
| Bio | Ac4ManNAz 代谢标记；提取的 RNA 通过 DBCO-PEG4-biotin 点击反应连接生物素，以 streptavidin beads 纯化 | 通过含糖链标记富集 glycoRNA |
| WGA | label-free 的 wheat germ agglutinin（麦胚凝集素）亲和纯化；论文描述无需 Ac4ManNAz | 用不同亲和原理交叉支持富集谱，评估标记法依赖 |
| BioPNG | Bio 纯化后 PNGase F 去糖、TRIzol 再纯化，再制备小 RNA 文库 | 检查建库前去糖是否显著改变测得的序列谱；不是富集前的去糖阴性对照 |

GEO 给出 Ac4ManNAz 100 μM、Gal 10 μM、GalNAc 100 μM、36 h；这是一段重复用于各样本的通用 treatment protocol，不能据此认定 WGA 文库也做了代谢标记。WGA 路线按正文/STAR Methods 的 label-free 说明解释。HOXB8 分化在去除 β-estradiol 的培养条件下进行。论文的亲和纯化包括封闭、4°C 孵育、分级洗涤、TRIzol 洗脱和再提取。建库遵循作者已发表流程，与 Illumina TruSeq Small RNA 步骤一致，使用 NovaSeq 测序；公开 FASTQ 是单端 101 nt。

九个条件各只有一个公开测序文库；Bio 与 WGA 是不同纯化路线，不能当作生物学重复。Fisher 检验利用文库 read counts，衡量纯化相对 input 的 read 富集，不能据此估计跨生物学重复的变异。公开小 RNA 数据没有额外的 beads-only/mock 富集文库，也没有 HOXB8 BioPNG；未将未公开条件补为零。人 H9/HeLa 的 GSE136967 只属于原文跨物种比较，不计入本次九个小鼠文库。

证据来自指定原始目录的 [正文与 STAR Methods 文本](../../rawdata/newdata/24-Cell-rerun-GSE224128/metadata/article-published.txt)（正文约 426–528 行；实验方法约 1005–1021、1213–1228、1281–1307 行；Figure S6 图注约 1453–1474 行）及 [GEO 样本元数据](../../rawdata/newdata/24-Cell-rerun-GSE224128/metadata/GSE224128_series-and-samples.soft)。这是本地归档证据，不是从其它复现任务取得。

### 2.2 九个小 RNA 文库和测序文件

所有文库均为 Mus musculus、ncRNA-Seq、Illumina NovaSeq 6000、SE101；表中 reads 为完整 FASTQ 实测且与 ENA 相同。FASTQ 文件均位于指定原始目录的 GSE224128/fastq/，本任务不修改输入。

'''
    show = design[['sample','GSM','SRR','cell_source','purification','PNGase_F','raw_reads','FASTQ']]
    text += markdown(show)+'\n\n完整可机读表含文件 bytes、仪器、对照和公开文库数：[small-rna-experiment-design.tsv](result/small-rna-experiment-design.tsv)。\n\n'
    text += '### 2.3 六个富集比较\n\n'+markdown(comparisons)+'\n\n'
    text += '''每个 purified 仅与对应来源的 input 比较；同一 input 可被多个纯化路线复用。DiffHoxB8_BioPNG 的富集仍相对 DiffHoxB8_Input；检查 PNGase F 对建库的影响时，应另看 BioPNG 与 Bio 的表达谱，不能把两者当作一个 input/purified Fisher 比较。\n'''
    (ROOT/'docs/small-rna-experiment-and-quantification.md').write_text('> 本节为论文原始设计与九库总count>100口径的复现记录；当前正式30×结果见根目录README.md。\n\n'+text)

    method = '''### 4.1 从 FASTQ 到候选的实际决策顺序

~~~text
完整 SE101 FASTQ
  → 作者 mode2 接头剪切、相同序列 collapse、保留 >=16 nt
  → Bowtie1 去除标准接头库命中的 query
  → Bowtie2 比对 RNAcentral20/GRCm39 重建 ncRNA + 45S（最多报告3个位点、正向）
  → 仅 ncRNA 未比对 query 再比对 mm10（最多报告10个位点、双向）
  → 两阶段均未比对的 query 丢弃；mapped query 恢复原始 read 权重
  → ReadSeq 精确合并、每文库取 max；九个公开文库总 count >100
  → 用全 mapped read 权重归一化 RPM；逐纯化/input 右尾 Fisher + BH
  → FDR<0.05 且 RPM 比>=4：该比较的富集候选
  → 六比较去重并集：12,346 个精确序列；PMN-WGA：1,915 个
~~~

Bowtie2 使用默认 end-to-end 模式，未启用 --local；因此比对不是任意局部截取。--score-min L,0,-0.6 是与长度相关的评分阈值，不等同于“固定允许几个错配”。-N 0 指 seed 内错配，不能解释为整条 read 零错配。-k 3 / -k 10 为最多报告的比对数，不是必须唯一比对或排除多位点。没有额外 MAPQ、NM、唯一比对、UMI、PCR duplicate 或碱基质量阈值。collapse 聚合重复序列用于效率和计数，未删除其丰度。

筛选分三层：①建库参考去除 lncRNA/piRNA/misc 并补 45S，这是参考构建选择，不是对最终表再删除这些标签；②保留 >=16 nt 且九文库总 counts>100 的可检验序列，未要求每个文库都>100；③逐比较 FDR/fold 富集。S2 的“任一文库>200 RPM”是高丰度展示子集，不是全量富集的额外必要条件。文件名含 nonmiR 不等于移除了 miRNA；实际参考和最终表都含 miRNA/pre_miRNA。

### 4.2 软件如何计数、处理多位点与归一化

这里的小 RNA 定量不是 RSEM/Salmon/featureCounts：Bowtie1/2 负责比对；本任务的 collapse-fastq.cpp、summarize-small-rna.py 按作者 Perl/MATLAB 逻辑恢复精确序列 raw count。RSEM 只用于本报告后面的 poly(A) 分支。

对于序列 s、文库 j：c(s,j) 为原始 FASTQ 中该剪切后序列出现次数。query 名称 _x<count> 保留该次数；多个比对位置不重复增加 count，不把同序列分配到每个基因。本次保留每 query 同一阶段的第一条有效 SAM 比对作为代表注释，正反链序列转换回原始 ReadSeq；ncRNA 优先于 genome fallback。跨文库合并以 ReadSeq 为键，每样本同序列取 max；不按基因长度校正、不做 TPM、不做 EM 概率分配。

~~~text
N(j) = ncRNA mapped read 权重 + mm10 fallback mapped read 权重
RPM(s,j) = c(s,j) / N(j) × 1,000,000
Fisher 2×2 表 = [[c(s,pur), N(pur)-c(s,pur)],
                 [c(s,input), N(input)-c(s,input)]]，取右尾
BH 家族 = 每个比较的全部 16,999 条过滤后序列
fold = RPM(pur)/RPM(input)
input=0、pur>0 → Inf；二者都0 → 不富集
~~~

N(j) 包含低于最终>100阈值的 mapped reads，排除 adapter 和 unmapped。不能以最终矩阵列和替代 N(j)；RPM 列和通常小于100万。对照论文中 read count 的 Fisher 检验，不使用 RPM 作为 Fisher 输入。绘图用 log2(RPM+1) 的 +1 仅为展示，不进入 fold 或检验。

类型由代表 RNAname 的前缀注释给出，Genome 仅表示未命中本次 ncRNA 参考、但可比对 mm10；它不是一种已确定的 RNA 生物类型。RNAcentral 中跨类型同源/重叠参考、flank、同分位置和参考版本会改变代表类型；没有将多位点序列强制转为唯一来源。详见第5.1–5.5节的逐序列类型核对。

### 4.3 九文库的逐阶段 read 账目

下表所有 read 栏均为原始权重，collapsed_queries 为唯一 query 数，两者不可混加。接头剪切数与后续保留数可以重叠，不能将它们作为互斥分类求和。

'''
    shown = stage[['sample','raw_reads','adapter_trimmed_reads','discarded_length_lt16_reads','retained_ge16_reads','collapsed_unique_queries']]
    method += markdown(shown)+'\n\n'
    method += markdown(stage[['sample','adapter_filter_reads','ncRNA_mapped_reads','mm10_fallback_reads','all_mapped_reads','unmapped_reads','all_mapped_pct_raw']])+'\n\n'
    method += '''每个文库验证 retained_ge16 = adapter_filter + ncRNA_mapped + mm10_fallback + unmapped；raw = retained_ge16 + length<16。比对软件日志的 alignment rate 以 collapsed query 为单位，与此表按 reads 权重的百分比不同。完整表含过滤后非零序列数、保留 read 权重与两种比对率分母：[small-rna-stage-qc.tsv](result/small-rna-stage-qc.tsv)。\n'''
    (ROOT/'docs/small-rna-mapping-and-counting.md').write_text('> 本节为论文九库总count>100口径的比对与计数记录；正式模板采用总count>30×N，当前结果见根目录README.md。\n\n'+method)


def write_type_report(rerun, raw, s2, types, dist, scope_rows, geo_type, transitions,
                      calls, pmn, mapped, abundance, keys, summary):
    lines = ['### 5.1 数量的统计单位与候选集合', '',
             '本节“条数”均为 ReadSeq 精确序列异构体数。不同端点/长度分别计数；既不是原始 reads 数，也不是独立基因数。RNAname 数只是代表注释去重数，Genome 类的 RNAname 是染色体而非 RNA 基因。', '',
             markdown(pd.DataFrame(scope_rows)), '',
             'GEO 18,385 条、复现16,999条属于过滤后可检验集合；S2 865 条属于任一作者文库>200 RPM的高丰度集合；398/400和PMN102/105是S2范围内富集数。独立复现同阈值>200 RPM为866条，其集合不强制套用作者865条。12,346和1,915是未限制>200 RPM的全量富集数，不能用它们减398或102来描述错误。', '',
             '[范围定义及计数](result/small-rna-counting-universes.tsv)、[所有范围的类型分布](result/small-rna-type-distribution.tsv)。', '',
             '### 5.2 最终全量 glycoRNA 候选：类型和数量', '',
             '下表保留本次独立代表类型。百分比以对应候选集合的序列条数为分母；union对六个比较去重，不是六列相加。PMN列以PMN-WGA相对PMN-Input的1,915条为分母。', '']
    union = dist.loc[dist.scope=='rerun_full_enriched_union'].set_index('RNAtype')
    p = dist.loc[dist.scope=='rerun_full_enriched_PMN'].set_index('RNAtype')
    frame = pd.DataFrame({'RNAtype': types, 'union_sequences': union.loc[types,'sequence_isoforms'].values,
                          'union_sequence_pct': union.loc[types,'sequence_percent'].values,
                          'union_representative_RNAnames': union.loc[types,'representative_RNAnames'].values,
                          'PMN_sequences': p.loc[types,'sequence_isoforms'].values,
                          'PMN_sequence_pct': p.loc[types,'sequence_percent'].values})
    lines += [markdown(frame), '',
              'rRNA包括45S来源片段；pre_miRNA与miRNA分别保留，不能擅自合并；ncRNA、precursor_RNA、sRNA、antisense_RNA为数据库原始类别，不代表新发现的RNA家族。snoRNA为小核仁RNA，snRNA为小核RNA，SRP_RNA为信号识别颗粒RNA，RNase_P/MRP_RNA为相应核糖核酸酶RNA，Y_RNA为Y RNA；other保持原始未细分类。类型代表比对来源，不证明每一个富集序列都独立验证过共价糖基化。', '',
              '#### 六个全量富集比较各自的类型条数', '',
              '下表不限制S2高丰度范围，每列合计对应该比较的全量calls数；同一序列可出现在多列。类型列包含Genome这一未细分的基因组比对类别，因此“类别数”不能直接称为已鉴定的RNA家族数。', '',
              markdown(pd.read_csv(ROOT/'result/small-rna-full-type-calls-by-comparison.tsv',sep='\t').pivot(index='RNAtype',columns='comparison',values='sequence_isoforms').reindex(types)[[p for _,p in PAIRS]].reset_index()), '',
              '[六比较全量类型条数、代表RNAname和各类RPM贡献](result/small-rna-full-type-calls-by-comparison.tsv)。', '',
              '### 5.3 GEO全表逐类型数量比较与类型变更', '',
              'author_only/rerun_only按精确序列是否存在定义，不是类型变更。delta同时包含集合差异和共有序列类型重分配；完整TSV将这两部分分开，且逐类型验证 delta=-author_only+rerun_only-reclassified_out+reclassified_in。', '',
              markdown(geo_type[['RNAtype','author_GEO_sequences','rerun_sequences','delta','shared_same_type','author_only_sequences','rerun_only_sequences']]), '',
              f"共有{summary['shared_sequences']:,}条中，{summary['shared_type_changes']:,}条代表类型不同，{summary['shared_representative_name_changes']:,}条代表RNAname不同；S2的865条中{summary['S2_type_changes']}条类型不同。类型变化不等于该序列丢失，也不能以极高RPM相关性替代类型一致性验收。以下是数量最多的跨类型变更，全部转换含同类型对角线见TSV。", '']
    off = transitions.loc[transitions.author_RNAtype!=transitions.rerun_RNAtype].sort_values('sequence_isoforms',ascending=False)
    lines += [markdown(off.head(12)), '', '[完整GEO类型数量差异](result/small-rna-geo-type-comparison.tsv)、[类型转换矩阵长表](result/small-rna-type-transitions.tsv)、[共有序列逐条RNAname/RNAtype核对](result/small-rna-shared-annotation-comparison.tsv.gz)。', '',
              '### 5.4 S2同范围：六比较与并集逐类型验收', '',
              '每张表均固定在作者S2的865个ReadSeq，保留作者原始Enriched标记（仅数值1计入；零input的非数值/异常标记另见差异表）。author_calls是作者类型+作者calls；rerun_native_type_calls是本次类型+本次calls；rerun_author_type_calls仅为比较时对本次calls套用S2类型，未修改独立结果。fixed_delta只反映序列选择差异，native_delta还包含注释转移。missed_author_calls/additional_rerun_calls也在固定作者类型下按ReadSeq核对。', '']
    for comp in [p for _,p in PAIRS]+['union_S2']:
        sub=calls.loc[calls.comparison==comp].drop(columns='comparison')
        sub=sub.loc[(sub.author_calls+sub.rerun_native_type_calls+sub.rerun_author_type_calls)>0]
        lines += ['#### '+comp, '', markdown(sub), '']
    lines += ['六比较的全部作者calls均找回；固定作者类型后各类missed=0。PMN为102→105，S2并集398→400；新增加的类型计数与共有序列重注释必须分开解释。原文 Figure6C/补充S2的逐类型数量以S2可机读原始标记重算，不靠目测饼图。所有类型含零值见 [small-rna-s2-type-call-comparison.tsv](result/small-rna-s2-type-call-comparison.tsv)。', '',
              '### 5.5 reads丰度分布及原文同口径对照', '',
              '候选条数分布与reads丰度分布不同。下表为本次所有mapped reads的类型百分比，包含未通过>100阈值的低计数序列，最接近原文FigureS6C的分母；每个文库各类合计100%。类型来自每个文库自己的代表比对，因此不同文库同一ReadSeq的代表类型可能不同，不强制以全局第一条注释代替。', '']
    pivot=mapped.pivot(index='RNAtype',columns='sample',values='percent_all_mapped').fillna(0)
    order=[t for t in types if t in pivot.index]+sorted(set(pivot.index)-set(types))
    lines += [markdown(pivot.reindex(order)[SAMPLES].reset_index()), '',
              '原文FigureS6C没有公开逐文库、全mapped reads的精确类型计数底表；因此不把图中读数当成精确验收数字。下面从GEO公开RPM逐类型求和，和本次过滤后矩阵作同定义比较：每格为“作者GEO / 本次过滤表”占全部mapped reads百分比，分子仅含各自公开/保留的序列，所以合计可小于100%。它不是上一张全mapped表，也不是在各自保留集合中重新归一到100%。', '']
    both=abundance.copy()
    both['author / rerun (%)']=[f'{a:.4f} / {b:.4f}' for a,b in zip(both.author_GEO_pct_all_mapped,both.rerun_filtered_pct_all_mapped)]
    shown=both.pivot(index='RNAtype',columns='sample',values='author / rerun (%)').reindex(types)[SAMPLES].reset_index()
    lines += [markdown(shown), '',
              '全部样本逐类型原始read权重与百分比见 [all-mapped类型丰度](result/small-rna-all-mapped-type-abundance.tsv)。GEO类型丰度对照另提供共同序列、各自类型及固定作者类型三种分解，见 [small-rna-geo-type-abundance-comparison.tsv](result/small-rna-geo-type-abundance-comparison.tsv)。', '',
              '#### PMN富集候选的类型reads贡献（S2范围）', '',
              '这里每类是其富集候选的PMN-WGA RPM和/10000，占全部mapped reads百分比；不是类型条数百分比。native列同时受新增calls与代表类型影响，fixed列固定作者类型。其余未列入S2富集集合的reads不能计作这些富集候选。', '',
              markdown(pmn.loc[(pmn.author_S2_calls+pmn.rerun_S2_native_calls)>0]), '',
              '#### 两条45S关键异构体的原始reads与丰度', '', markdown(keys), '',
              '两条合计本次25.680029%（作者25.680123%），都归rRNA，但只对应一个45S参考RNA，不是两个独立基因。原文描述小鼠Y RNA含量低；本次过滤表Y_RNA仅1条且未进入全量富集并集，类型丰度可在上述各文库表中直接核对。', '',
              '本节由 script/summarize-small-rna-types.py 从冻结输入和独立结果自动生成；write-report.py会重新运行并嵌入SUPPLEMENTARY.md。本节为论文九库>100口径的技术记录；主README首先报告正式30×结果：PMN两库3,244条及作者101/102召回，随后保存1,915条论文口径比较。']
    (ROOT/'docs/small-rna-type-comparison.md').write_text('> 本节的1,915条及全部小RNA统计属于论文九库>100复现口径；正式30×两库3,244条见根目录README.md。\n\n'+'\n'.join(lines)+'\n')


if __name__ == '__main__':
    main()
