#!/usr/bin/env python3
# Purpose: Rebuild RNA biotype distributions and complete paper-label comparisons in README
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-27
from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path
import re

import pysam

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / 'main/02-align-count/data'
ALIGN = ROOT / 'main/02-align-count/result'
OUT = ROOT / 'main/03-compare/result'
RAW = ROOT.parents[1] / 'rawdata/newdata/25 NCB GalNAz-seq exosome ONT/SRA'
MATERIALS = ['HeLa', 'HeLaExosome', 'HEK293T']
GROUP_NAMES = {'cell_unique': '细胞特异', 'shared': '共有', 'exosome_unique': '外泌体特异', 'neither': '均未过阈值'}
BEGIN = '<!-- BEGIN RNA TYPE REPORT -->'
END = '<!-- END RNA TYPE REPORT -->'


def read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f'Empty report: {path}')
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def table(headers: list[str], rows: list[list]) -> str:
    return '\n'.join(['| ' + ' | '.join(headers) + ' |', '| ' + ' | '.join(['---'] * len(headers)) + ' |',
                      *['| ' + ' | '.join(str(v).replace('|', '/') for v in row) + ' |' for row in rows]])


def effect(row: dict, material: str) -> str:
    if row[material + '_log2FC'] == 'NA':
        return '未检验（该材料全零）'
    return f"{float(row[material + '_log2FC']):.3f} / {float(row[material + '_FDR']):.2g}"


def main() -> None:
    samples = read(ROOT / 'main/config/samples.tsv')
    gene_meta = read(DATA / 'gene_metadata.tsv')
    gene_type = {r['gene_id']: r['gene_type'] for r in gene_meta}
    types_by_label = defaultdict(set)
    for row in gene_meta:
        types_by_label[row['gene_name']].add(row['gene_type'])
    label_type = {name: ';'.join(sorted(types)) for name, types in types_by_label.items()}
    transcript_type = {}
    attr_pattern = re.compile(r'([A-Za-z_]+) "([^"]+)"')
    with gzip.open(RAW / 'reference/gencode.v43.annotation.gtf.gz', 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if fields[2] == 'transcript':
                attrs = dict(attr_pattern.findall(fields[8]))
                transcript_type[attrs['transcript_id']] = attrs['transcript_type']
    all_stats = {}
    for level in ['label', 'gene', 'transcript']:
        for material in MATERIALS:
            all_stats[level, material] = read(OUT / f'edgeR_{level}_{material}_nonzero.tsv')
    types = {'label': label_type, 'gene': gene_type, 'transcript': transcript_type}
    by_type = []
    for (level, material), rows in all_stats.items():
        grouped = defaultdict(list)
        for row in rows:
            if row['feature_id'] not in types[level]:
                raise ValueError(f'Unmapped {level}: {row["feature_id"]}')
            grouped[types[level][row['feature_id']]].append(row)
        for biotype, subset in sorted(grouped.items()):
            by_type.append(dict(level=level, material=material, rna_type=biotype,
                                detected_IP_or_control=len(subset),
                                log2FC_gt4=sum(float(r['logFC']) > 4 for r in subset),
                                log2FC_gt3=sum(float(r['logFC']) > 3 for r in subset),
                                log2FC_gt4_FDR_lt0_05=sum(float(r['logFC']) > 4 and float(r['FDR']) < .05 for r in subset)))
    write(OUT / 'rna_type_distribution.tsv', by_type)
    counts = read(DATA / 'label_numreads.tsv')
    detection = []
    abundance = []
    for material in MATERIALS:
        for group in ['IP', 'negCtrl']:
            runs = [s['run_accession'] for s in samples if s['cell_material'] == material and s['label_capture'] == group]
            detection.append(dict(material=material, group=group, libraries=len(runs),
                                  detected_labels=sum(any(float(r[run]) > 0 for run in runs) for r in counts),
                                  assigned_NumReads=sum(sum(float(r[run]) for run in runs) for r in counts)))
            values = defaultdict(float)
            for r in counts:
                values[label_type[r['feature_id']]] += sum(float(r[run]) for run in runs)
            total = sum(values.values())
            abundance.extend(dict(material=material, group=group, rna_type=t, assigned_NumReads=v,
                                  percent_assigned=100 * v / total) for t, v in sorted(values.items()))
    write(OUT / 'rna_detection_by_group.tsv', detection)
    write(OUT / 'rna_type_assigned_abundance.tsv', abundance)

    author = read(ROOT / 'main/config/author_gencode43_mapping.tsv')
    actual = {m: {r['feature_id']: r for r in all_stats['label', m]} for m in MATERIALS}
    predicted = {m: {n for n, r in actual[m].items() if float(r['logFC']) > 4} for m in MATERIALS}
    expected = {
        'HeLa': {r['author_label'] for r in author if r['author_group'] in ['cell_unique', 'shared']},
        'HeLaExosome': {r['author_label'] for r in author if r['author_group'] in ['exosome_unique', 'shared']},
    }
    expected['union'] = expected['HeLa'] | expected['HeLaExosome']
    predicted['union'] = predicted['HeLa'] | predicted['HeLaExosome']
    relevant_types = sorted({label_type[n] for n in expected['union'] | predicted['union']})
    comparison = []
    for t in relevant_types:
        row = {'rna_type': t}
        for m in ['HeLa', 'HeLaExosome', 'union']:
            exp = {n for n in expected[m] if label_type[n] == t}
            pred = {n for n in predicted[m] if label_type[n] == t}
            row.update({m + '_paper': len(exp), m + '_reproduced': len(pred), m + '_overlap': len(exp & pred),
                        m + '_missing': len(exp - pred), m + '_additional': len(pred - exp)})
        comparison.append(row)
    write(OUT / 'rna_type_paper_comparison.tsv', comparison)
    partition_rows = []
    for t in relevant_types:
        row = {'rna_type': t}
        for group in ['cell_unique', 'shared', 'exosome_unique']:
            row['paper_' + group] = sum(r['gene_types'] == t and r['author_group'] == group for r in author)
            if group == 'cell_unique': pool = predicted['HeLa'] - predicted['HeLaExosome']
            elif group == 'shared': pool = predicted['HeLa'] & predicted['HeLaExosome']
            else: pool = predicted['HeLaExosome'] - predicted['HeLa']
            row['reproduced_' + group] = sum(label_type[n] == t for n in pool)
        partition_rows.append(row)
    write(OUT / 'rna_type_partition_comparison.tsv', partition_rows)
    detailed = []
    recovery = read(OUT / 'author_recovery.tsv')
    for row in recovery:
        detailed.append(dict(rna_type=label_type[row['author_label']], **row))
    write(OUT / 'rna_type_author_item_comparison.tsv', detailed)
    added = []
    for n in sorted(predicted['union'] - expected['union']):
        group = 'shared' if n in predicted['HeLa'] and n in predicted['HeLaExosome'] else 'cell_unique' if n in predicted['HeLa'] else 'exosome_unique'
        row = dict(label=n, rna_type=label_type[n], reproduced_class=group)
        for m in ['HeLa', 'HeLaExosome']:
            row[m + '_log2FC'] = actual[m].get(n, {}).get('logFC', 'NA')
            row[m + '_FDR'] = actual[m].get(n, {}).get('FDR', 'NA')
        added.append(row)
    write(OUT / 'rna_additional_labels.tsv', added)

    bam_rows = []
    quant_rows = []
    for sample in samples:
        run = sample['run_accession']
        for branch in ['genome', 'transcript']:
            c = Counter()
            bam = ALIGN / f'{branch}_bam/{run}.bam'
            with pysam.AlignmentFile(bam, 'rb') as handle:
                for a in handle.fetch(until_eof=True):
                    c['records'] += 1
                    c['secondary'] += int(a.is_secondary)
                    c['supplementary'] += int(a.is_supplementary)
                    c['unmapped_records'] += int(a.is_unmapped)
                    if not a.is_secondary and not a.is_supplementary:
                        c['primary_records'] += 1
                        if not a.is_unmapped:
                            c['primary_mapped'] += 1
                            c['primary_mapped_MAPQ0'] += int(a.mapping_quality == 0)
            bam_rows.append(dict(run_accession=run, branch=branch, **{k:c[k] for k in ['records', 'primary_records', 'primary_mapped', 'primary_mapped_MAPQ0', 'secondary', 'supplementary', 'unmapped_records']}))
        for mode in ['salmon', 'salmon_default']:
            folder = ALIGN / mode / run
            meta = json.loads((folder / 'aux_info/meta_info.json').read_text())
            log = (folder / 'logs/salmon_quant.log').read_text()
            def number(pattern):
                match = re.search(pattern, log)
                if match is None:
                    raise ValueError(f'Missing Salmon statistic {pattern}: {folder}')
                return int(match.group(1).replace(',', ''))
            unique = number(r'# of uniquely mapped reads\s*:\s*([\d,]+)')
            ambiguous = number(r'# ambiguously mapped reads\s*:\s*([\d,]+)')
            with (folder / 'quant.sf').open() as handle:
                qs = list(csv.DictReader(handle, delimiter='\t'))
            effective = {float(r['EffectiveLength']) for r in qs}
            quant_rows.append(dict(run_accession=run, mode=mode, num_processed=meta['num_processed'],
                                   num_mapped=meta['num_mapped'], unique=unique, ambiguous=ambiguous,
                                   assigned_NumReads=sum(float(r['NumReads']) for r in qs), opt_type=meta['opt_type'],
                                   valid_targets=meta['num_valid_targets'], effective_length_distinct=len(effective),
                                   effective_length_min=min(effective), effective_length_max=max(effective),
                                   seq_bias_correct=meta['seq_bias_correct'], gc_bias_correct=meta['gc_bias_correct']))
    write(OUT / 'alignment_record_audit.tsv', bam_rows)
    write(OUT / 'salmon_quantification_audit.tsv', quant_rows)

    fig2e = []
    count_map = {r['feature_id']: r for r in counts}
    hela_ip = [r['run_accession'] for r in samples if r['cell_material'] == 'HeLa' and r['label_capture'] == 'IP']
    for a in read(ROOT / 'main/config/author_figure2e_hela.tsv'):
        n = a['author_label']
        stats = actual['HeLa'].get(n, {})
        fig2e.append(dict(**a, rna_type=label_type[n],
                          reproduced_log2FC=stats.get('logFC', 'NA'), reproduced_FDR=stats.get('FDR', 'NA'),
                          IP_sum_NumReads=sum(float(count_map[n][run]) for run in hela_ip),
                          reproduced_above4=bool(stats and float(stats['logFC']) > 4)))
    write(OUT / 'author_HeLa_figure2e.tsv', fig2e)

    # Verify independent totals and set identities, rather than accepting a successful write.
    checks = []
    def check(name, passed):
        checks.append(dict(check=name, status='PASS' if passed else 'FAIL'))
    for m in MATERIALS:
        for level in ['label', 'gene', 'transcript']:
            subset = [r for r in by_type if r['material'] == m and r['level'] == level]
            check(f'{m}_{level}_biotype_conservation', sum(r['detected_IP_or_control'] for r in subset) == len(all_stats[level, m])
                  and sum(r['log2FC_gt4'] for r in subset) == sum(float(r['logFC']) > 4 for r in all_stats[level, m]))
    for m in ['HeLa', 'HeLaExosome', 'union']:
        check(m + '_paper_reproduction_partition', sum(r[m + '_paper'] for r in comparison) == len(expected[m])
              and sum(r[m + '_reproduced'] for r in comparison) == len(predicted[m])
              and sum(r[m + '_missing'] + r[m + '_overlap'] for r in comparison) == len(expected[m]))
    check('fig2e39_unique_detected_labels', len(fig2e) == len({r['author_label'] for r in fig2e}) == 39 and all(r['IP_sum_NumReads'] > 0 for r in fig2e))
    check('author112_item_labels', len(detailed) == len({r['author_label'] for r in detailed}) == 112)
    check('author_type_mapping_agrees', all(label_type[r['author_label']] == r['gene_types'] for r in author))
    check('new_candidates_are_set_difference', len(added) == len(predicted['union'] - expected['union']))
    raw_reads = {r['run_accession']: int(r['read_count']) for r in read(ROOT / 'main/01-input-audit/result/input_fastq_audit.tsv')}
    for row in bam_rows:
        check(row['run_accession'] + '_' + row['branch'] + '_raw_primary_records', row['primary_records'] == raw_reads[row['run_accession']])
    for row in quant_rows:
        check(row['run_accession'] + '_' + row['mode'] + '_salmon_read_conservation', row['num_processed'] == raw_reads[row['run_accession']]
              and row['unique'] + row['ambiguous'] == row['num_mapped'] and row['opt_type'] == 'vb'
              and (row['mode'] != 'salmon' or row['effective_length_distinct'] == 1 and row['effective_length_min'] == 100))
    write(OUT / 'rna_report_checks.tsv', checks)
    failed = [r for r in checks if r['status'] == 'FAIL']
    if failed:
        raise ValueError(f'RNA report integrity checks failed: {failed}')

    comparison_table_rows = [[r['rna_type'], *[' / '.join(str(r[m+'_'+k]) for k in ['paper', 'reproduced', 'overlap']) for m in ['HeLa', 'HeLaExosome', 'union']]] for r in comparison]
    comparison_table_rows.append(['合计', *[f"{len(expected[m])} / {len(predicted[m])} / {len(expected[m] & predicted[m])}" for m in ['HeLa', 'HeLaExosome', 'union']]])
    partition_table_rows = [[r['rna_type'], *[f"{r['paper_'+g]} / {r['reproduced_'+g]}" for g in ['cell_unique', 'shared', 'exosome_unique']]] for r in partition_rows]
    partition_table_rows.append(['合计', '44 / 39', '52 / 89', '16 / 17'])

    sections = [BEGIN, '## 11. RNA 类型、数量与文献逐项验收（自动汇总）',
        '本节由 `main/03-compare/script/report_rna_types.py` 从本任务现有 BAM、Salmon、GENCODE v43 和 edgeR 表重建；未重新选择比对或统计参数。类型为 GENCODE 注释，数量均说明统计单位。',
        '### 11.1 “鉴定数量”的层级与统计单位',
        '“检出”指本材料任一 IP 或对照文库 NumReads > 0；“富集候选”指 ONT 主模型、nonzero 过滤后 log2FC > 4；“FDR 候选”另外要求 FDR < 0.05。各材料单独拟合，细胞、外泌体和 HEK293T 不能直接相加当成不同 RNA 数。',
        table(['材料', '层级', '检出/进入检验', '>4 候选', '>4 且 FDR<0.05', '>3 候选'], [[m, level, len(all_stats[level,m]), sum(float(r['logFC'])>4 for r in all_stats[level,m]), sum(float(r['logFC'])>4 and float(r['FDR'])<.05 for r in all_stats[level,m]), sum(float(r['logFC'])>3 for r in all_stats[level,m])] for m in MATERIALS for level in ['transcript','gene','label']]),
        'transcript 是完整版本化 ENST；gene 是版本化 ENSG；label 为 gene_name 汇总（无名称时保留 ID）。5S_rRNA 等多基因座标签只计一个 label，不能把 label 数写成独立基因座数。',
        table(['材料', '组', '文库数', '该组检出 label 数', '合计 assigned NumReads'], [[r['material'],r['group'],r['libraries'],r['detected_labels'],f"{r['assigned_NumReads']:.3f}"] for r in detection]),
        '### 11.2 主分析候选的 RNA 类型数量分布',
        '按 gene_type 统计 label；同名全部参考基因的类型取唯一类型集合，不根据哪个位点在本次检出来选择注释。5S_rRNA 同时跨 rRNA 与 rRNA_pseudogene，单列 `rRNA;rRNA_pseudogene`，不强行选一个类型、不重复计数。表内“检出/候选/FDR”分别对应上一节三种口径。',
        table(['GENCODE gene_type', 'HeLa 检出/候选/FDR', '外泌体 检出/候选/FDR', 'HEK293T 检出/候选/FDR'], [[t,*[' / '.join(str(next((r[k] for r in by_type if r['level']=='label' and r['material']==m and r['rna_type']==t),0)) for k in ['detected_IP_or_control','log2FC_gt4','log2FC_gt4_FDR_lt0_05']) for m in MATERIALS]] for t in sorted({r['rna_type'] for r in by_type if r['level']=='label'})]),
        '候选集合 union 共 145 个 label；下表逐类型同时比较原文细胞 96、外泌体 68、联合 112 与本次细胞 128、外泌体 106、联合 145。每格是“原文 / 本次 / 重叠”，相同类型的数量接近并不代表相同 RNA 身份。',
        table(['RNA 类型', '细胞 原文/本次/重叠', '外泌体 原文/本次/重叠', '联合 原文/本次/重叠'], comparison_table_rows),
        '原文没有单独发布上述 gene_type 数量表；“原文”列是本任务对其 Extended Data Fig.4f 的全部 112 个标签，以同一 GENCODE v43 注释重新分类得到，不能称为作者公开的生物类型原始计数。',
        table(['RNA 类型', '细胞特异 原文/本次', '共有 原文/本次', '外泌体特异 原文/本次'], partition_table_rows),
        '### 11.3 RNA 种类数与测序丰度分开报告',
        '以下是 IP 组所有已分配 reads 的类型组成，不要求富集阈值；分母为该材料 IP 的 Salmon assigned NumReads，总和为 100%，不是原始 FASTQ reads，也不是候选标签比例。多重比对经 Salmon 概率分配，因此 NumReads 可为小数。原文没有逐类型 reads 丰度表，不能进行原文数值差值验收。',
        table(['RNA 类型', 'HeLa IP NumReads（%）', '外泌体 IP NumReads（%）', 'HEK293T IP NumReads（%）'], [[t,*[next((f"{r['assigned_NumReads']:.3f} ({r['percent_assigned']:.2f}%)" for r in abundance if r['material']==m and r['group']=='IP' and r['rna_type']==t),'0 (0.00%)') for m in MATERIALS]] for t in sorted({r['rna_type'] for r in abundance})]),
        '### 11.4 与论文散点图的类型口径对应',
        'Fig.2e 图例含 lncRNA、misc_RNA、Mt_tRNA、NMD、Pseudogene、Protein coding、CDS not defined、Retained_intron、rRNA、rRNA pseudogene、snoRNA、snRNA。这里 NMD、CDS not defined、Retained_intron 是转录本类型；对应 transcript_type 的 nonsense_mediated_decay、protein_coding_CDS_not_defined、retained_intron，不应作为额外的 gene_type 与 protein_coding 重复累加。下面直接列主分析 transcript 层候选，便于对照图例；原图无精确 ENST 清单及每类总数，原文数量记“未公开”，不从点数或标签推定。',
    ]
    legend = {'lncRNA':'lncRNA','misc_RNA':'misc_RNA','Mt_tRNA':'Mt_tRNA','nonsense_mediated_decay':'NMD','protein_coding':'Protein coding','protein_coding_CDS_not_defined':'CDS not defined','retained_intron':'Retained_intron','rRNA':'rRNA','rRNA_pseudogene':'rRNA pseudogene','snoRNA':'snoRNA','snRNA':'snRNA'}
    sections.append(table(['GENCODE transcript_type', 'Fig.2e 图例对应', '原文该类数量', 'HeLa >4 ENST', '外泌体 >4 ENST', 'HEK293T >4 ENST'], [[t,legend.get(t,'Pseudogene' if t.endswith('pseudogene') else '图例未单列'),'未公开',*[sum(r['log2FC_gt4'] for r in by_type if r['level']=='transcript' and r['material']==m and r['rna_type']==t) for m in MATERIALS]] for t in sorted({r['rna_type'] for r in by_type if r['level']=='transcript'})]))
    sections += ['#### Fig.2e 的全部 39 个 HeLa 标签逐项对照',
        '原图每个标签可有多个转录本散点；本表以 gene_name 汇总，不将标签数当作散点数。原图颜色类别由本任务视觉转录，精确 log2FC/ENST/每类完整计数未公开；因此可核对标签和类型，不能做逐散点数值误差计算。图例有 Pseudogene 不意味着该子图一定有该类别散点。',
        table(['原图标签','原图类别','GENCODE gene_type','本次 label log2FC','本次 FDR','IP NumReads','>4'], [[r['author_label'],r['author_plot_category'],r['rna_type'],f"{float(r['reproduced_log2FC']):.3f}" if r['reproduced_log2FC']!='NA' else '未检验',f"{float(r['reproduced_FDR']):.2g}" if r['reproduced_FDR']!='NA' else 'NA',f"{r['IP_sum_NumReads']:.3f}",'是' if r['reproduced_above4'] else '否'] for r in fig2e]),
        f"39/39 标签在 HeLa IP 检出，{sum(r['reproduced_above4'] for r in fig2e)}/39 的本次 label log2FC > 4。逐项表为 [author_HeLa_figure2e.tsv](main/03-compare/result/author_HeLa_figure2e.tsv)。TAF1D、RPS2 等同名标签包含不同 transcript_type 的散点，本次 label 的单个效应不等于其中任何一个原图散点。",
        'VTRNA1-1、VTRNA1-3 在该版 GENCODE 的 gene_type 是 misc_RNA；vault_RNA 单列中的标签由实际注释决定。RMRP/RPPH1 属于 ribozyme，SNORA/SNORD 按 snoRNA，线粒体 tRNA/rRNA 与核基因分别列出。没有根据名称前缀强行改写注释。此处按所用 GENCODE 转录本参考检出，tRNA 类为 Mt_tRNA；未增加专用核 tRNA/tsRNA 或 miRNA 成熟体参考，不能将某类无候选解释为样本中不存在该类 RNA。']
    sections += ['### 11.5 原文全部 112 个 RNA 标签逐项比较',
        '下表逐项列出原文分组、统一注释类型、本次两材料的 log2FC/FDR 与本次分组（严格 >4）。分组相同记“是”；“均未过阈值”仍可能检出或具有正向富集。效应显示三位小数，判定使用未舍入值，例如 RNA5S13=3.997 不算通过。完整 NumReads、非零重复数、映射 gene_id 见 [rna_type_author_item_comparison.tsv](main/03-compare/result/rna_type_author_item_comparison.tsv)。']
    for group in ['cell_unique','shared','exosome_unique']:
        subset = [r for r in detailed if r['author_group']==group]
        sections.append(f'#### 原文{GROUP_NAMES[group]}：{len(subset)} 个')
        sections.append(table(['原文 RNA','类型','细胞 log2FC / FDR','外泌体 log2FC / FDR','本次分组','分组相同'], [[r['author_label'],r['rna_type'],effect(r, 'HeLa'),effect(r, 'HeLaExosome'),GROUP_NAMES[r['reproduced_class_log2FC_gt4']],'是' if r['class_matches_author_log2FC_gt4']=='True' else '否'] for r in subset]))
    sections += ['### 11.6 本次新增且不在原文 112 标签中的候选',
                 f'共有 {len(added)} 个；“新增”仅表示与 Extended Data Fig.4f 的 112 标签联合集的集合差；不表示原文所有图均未报道，例如 WDR74 可见于 Fig.2e，也不等于已验证新 glycoRNA。反之，原文标签超出其原有材料边界的情况保留在上一节，不能重复算作新的标签身份。',
                 table(['RNA','类型','本次分组','细胞 log2FC / FDR','外泌体 log2FC / FDR'], [[r['label'],r['rna_type'],GROUP_NAMES[r['reproduced_class']],*[f"{float(r[m+'_log2FC']):.3f} / {float(r[m+'_FDR']):.2g}" if r[m+'_log2FC']!='NA' else '未检验' for m in ['HeLa','HeLaExosome']]] for r in added]),
                 '### 11.7 HEK293T 原图 36 个标签逐项比较',
                 'Extended Data Fig.3c 的标签不是完整全转录组清单；以下每个标签只统计一次。原图精确数值未公开，本次报告复现效应和 >3（8倍）判定；不以复现值冒充原文数值。']
    hek = read(OUT / 'author_HEK293T_figure3c.tsv')
    sections.append(table(['原文标签','类型','本次 log2FC','本次 FDR','IP NumReads','>3'], [[r['author_label'],label_type[r['author_label']],f"{float(r['reproduced_HEK293T_log2FC']):.3f}",f"{float(r['reproduced_HEK293T_FDR']):.2g}",f"{float(r['IP_sum_NumReads']):.3f}",'是' if float(r['reproduced_HEK293T_log2FC'])>3 else '否'] for r in hek]))
    sections += ['### 11.8 新增汇总文件与核验',
        '[rna_type_distribution.tsv](main/03-compare/result/rna_type_distribution.tsv) 保存三层、三材料的全部类型数；[rna_type_paper_comparison.tsv](main/03-compare/result/rna_type_paper_comparison.tsv) 保存原文/本次/重叠/缺失/新增；[rna_type_partition_comparison.tsv](main/03-compare/result/rna_type_partition_comparison.tsv) 保存分区；[rna_type_assigned_abundance.tsv](main/03-compare/result/rna_type_assigned_abundance.tsv) 保存 IP 和对照组丰度；[alignment_record_audit.tsv](main/03-compare/result/alignment_record_audit.tsv) 与 [salmon_quantification_audit.tsv](main/03-compare/result/salmon_quantification_audit.tsv) 独立读取所有 BAM/Salmon 产物。',
        f'[rna_report_checks.tsv](main/03-compare/result/rna_report_checks.tsv)：{len(checks)} 项检查全部 PASS，覆盖类型加和守恒、112 标签唯一性、集合差、18×2 分支 BAM 与原始 reads、18×2 Salmon 统计守恒。', END]
    content = '\n\n'.join(sections)
    readme = ROOT / 'README.md'
    text = readme.read_text()
    if BEGIN in text:
        text = text[:text.index(BEGIN)] + content + text[text.index(END)+len(END):]
    else:
        text = text.rstrip() + '\n\n' + content + '\n'
    readme.write_text(text)
    print(f'RNA report: {len(checks)} PASS; paper={len(expected["union"])}; reproduced={len(predicted["union"])}; additional={len(added)}')


if __name__ == '__main__':
    main()
