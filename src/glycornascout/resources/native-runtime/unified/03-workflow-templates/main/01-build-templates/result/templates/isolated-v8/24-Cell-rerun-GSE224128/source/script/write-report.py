#!/usr/bin/env python3
# Purpose: Report PMN glycoRNA as the primary result and archive full-library technical comparisons
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-11-06
import json
import pathlib
import subprocess
import sys
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
def table(df):
    def fmt(x):
        if isinstance(x,float):return f'{x:.10g}'
        return str(x)
    return '| '+' | '.join(df.columns)+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(fmt(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))


def selected_template_report():
    project=ROOT.parents[1]
    results=project/'test/multi-species-pipeline-validation/main/03-execution/result'
    folders=[results/'cell24-thresholds-2026-11-06/pmn-pair/cohort',
             results/'full-sample-validation/24-Cell-rerun-GSE224128/cohort']
    summaries=[]
    types=[]
    for folder in folders:
        definition=json.loads((folder/'glycorna-identification.json').read_text())
        if definition['policy']['counts_per_library']!=30:
            raise ValueError('Regenerate the selected 30-count template results before reporting')
        family,=definition['prefilter_families']
        author=json.loads((folder/'glycorna-author-summary.json').read_text())
        summaries.append({'文库范围':'PMN两库（正式主分析）' if family['library_count']==2 else '完整九库（设计对照）',
            '总count阈值':'>'+str(family['total_count_gt']),'受检背景':family['tested_sequences'],
            'PMN候选':author['current_full_candidates'],'作者序列召回':str(author['recovered'])+'/102',
            '同类型找回':str(author['same_type'])+'/102','S2内候选':author['current_S2_candidates']})
        types.append(pd.read_csv(folder/'glycorna-author-by-type.tsv',sep='\t').set_index('RNAtype'))
    shown=[]
    for typ in ['rRNA','tRNA','snoRNA','snRNA','miRNA','pre_miRNA','ncRNA','precursor_RNA','sRNA','antisense_RNA','SRP_RNA','Genome']:
        a,b=types[0].loc[typ],types[1].loc[typ]
        shown.append({'RNA类型':typ,'两库候选':int(a.current_full_candidates),'九库候选':int(b.current_full_candidates),
            '作者S2候选':int(a.author_candidates),'两库序列找回':int(a.recovered_author_sequences),
            '两库同类型找回':int(a.same_type_recovered),'九库序列找回':int(b.recovered_author_sequences),
            '九库同类型找回':int(b.same_type_recovered)})
    shown=pd.DataFrame(shown)
    total={key:int(shown[key].sum()) for key in shown.columns if key!='RNA类型'}
    shown=pd.concat([shown,pd.DataFrame([dict(RNA类型='合计',**total)])],ignore_index=True)
    return f'''# GSE224128：30×默认规则下的PMN glycoRNA候选与作者比较

**正式默认已选定为总 count>30×同物种实际输入文库数N。PMN两文库得到3,244条glycoRNA富集候选，作者S2原始候选召回101/102，同类型找回91/102。** 两库总count>60，5,478条序列进入右尾Fisher检验和完整背景上的BH校正，FDR<0.05且RPM(WGA)/RPM(Input)≥4入选。

## 正式结果与论文原始复现的口径

{table(pd.DataFrame(summaries))}

论文原始九库总count>100的复现结果仍为16,999条背景、1,915条PMN候选、作者102/102及同类型91/102，作为下文的论文口径复现记录保存。当前九库采用30×9即>270，当前两库采用30×2即>60；两者的计数求和范围和BH家族分别确定。1,915条属于论文口径，当前两库正式结果为3,244条。

## PMN实验设计、比对与筛选

PMN-Input为GSM7932316/SRR27034834，PMN-WGA为GSM7932317/SRR27034830；分别为同来源小RNA背景和WGA凝集素亲和纯化，SE101、各一个公开文库。两库全部mapped reads分母为3,112,025和9,922,695。全部小RNA定量为筛选提供背景，主结果为配对Input富集候选。

沿用原mode2去接头、精确序列collapse、≥16 nt、Bowtie1接头过滤及Bowtie2 ncRNA→未命中者genome级联比对。计数恢复原始read权重，每query每阶段计一次，不按多位置累加；完整软件、参数及样本账目见下文论文复现记录与[补充报告](SUPPLEMENTARY.md)。

总count为同一物种实际输入库的计数之和，无需每库分别>30；两库>60、三库>90、九库>270，等于阈值排除。每个比较使用同物种、同细胞来源Input，右尾Fisher表为[[WGA_count,WGA_mapped−WGA_count],[Input_count,Input_mapped−Input_count]]，在各自完整预过滤背景上BH。RPM分母包含各库全部ncRNA+genome mapped权重。Input=0、WGA>0时fold=Inf，仍须通过FDR；两者均0不入选。

## 逐RNA类型的正式候选与作者召回

{table(shown)}

两库作者序列召回99.02%，同类型召回89.22%；九库分别100%和89.22%。候选数量按本次代表类型，作者召回按作者类型分组。详细召回率、重分类和候选reads/RPM见[正式校正验收](../../test/multi-species-pipeline-validation/docs/cell24-glycorna-correction.md)。单位为精确片段/异构体，Genome为基因组来源未细分类。

两库未召回的作者Genome序列TCGCCATATTCCAGGTCCTTCAGTG在WGA/Input为52/3 count，总55，被>60预过滤排除；九库求和时该序列保留。两库S2内104条（101条作者原始候选+3条零Input公式差异），S2外3,140条。九库S2内105条、S2外680条。作者S2展示任一样本>200 RPM的865条序列，原始PMN富集标记为102条；召回在这一公开范围内评估，GEO全RPM表缺完整FDR/call，不估计全量作者precision/recall。

## 七物种模板与验收入口

[正式模板](../../test/multi-species-pipeline/24-Cell-rerun-GSE224128/README.md)对rat、zebrafish、fruit-fly、yeast、arabidopsis、mouse、human统一使用30×N，物种间分别确定N与背景。原PMN样本身份匹配时可对两库或九库执行作者S2比较，其它物种与队列标为不适用。

本次复用原样本定量，重新执行30×筛选与独立Fisher/BH验收；七物种参考比对/合成配对候选诊断7/7通过，16项专项测试通过。完整收据和执行命令见[校正验收](../../test/multi-species-pipeline-validation/docs/cell24-glycorna-correction.md)，10×/20×/30×/50×对照保留在[阈值比较](../../test/multi-species-pipeline-validation/docs/cell24-count-sensitivity.md)。本README由script/write-report.py生成，test/24-Cell-rerun-GSE224128入口指向本目录。

'''


def write_primary_report(pmn, samples, qc):
    current=json.loads((ROOT/'result/pmn-glycorna-current-vs-1915-summary.json').read_text())
    evidence=json.loads((ROOT/'result/pmn-glycorna-current-vs-author-summary.json').read_text())
    key_fraction=json.loads((ROOT/'result/small-rna-summary.json').read_text())['45s_PMN_WGA_percent']
    comparison=pd.read_csv(ROOT/'result/pmn-glycorna-current-vs-author-by-type.tsv',sep='\t')
    fields=['author_S2_candidates','current_full_candidates_native_type','current_S2_candidates_native_type',
            'recovered_author_sequences','same_type_recovered','missed_author_sequences',
            'additional_within_S2_author_type','current_outside_S2_native_type']
    shown=comparison.loc[(comparison.author_S2_candidates+comparison.current_full_candidates_native_type)>0].copy()
    totals={key:int(comparison[key].sum()) for key in fields}
    totals.update(RNAtype='合计',author_sequence_recall_pct=100*evidence['recovered_author_sequences']/evidence['author_original_candidates'],
                  author_same_type_recall_pct=100*evidence['same_type_recovered']/evidence['author_original_candidates'])
    shown=pd.concat([shown,pd.DataFrame([totals])],ignore_index=True)
    shown=shown[['RNAtype',*fields,'author_sequence_recall_pct','author_same_type_recall_pct']].rename(columns={
        'RNAtype':'RNA类型','author_S2_candidates':'作者PMN候选','current_full_candidates_native_type':'我们全量候选',
        'current_S2_candidates_native_type':'我们S2内(本次注释)','recovered_author_sequences':'作者序列找回',
        'same_type_recovered':'同类型找回','missed_author_sequences':'作者候选漏检',
        'additional_within_S2_author_type':'S2内额外(作者类型)','current_outside_S2_native_type':'我们在S2范围外',
        'author_sequence_recall_pct':'作者序列召回(%)','author_same_type_recall_pct':'作者同类型召回(%)'})
    shown=shown.astype(object).where(pd.notna(shown),'—')
    small_samples=samples.set_index('GEO_RPM_column')
    primary_samples=pd.DataFrame([{'用途':role,'文库':sample,'GSM':small_samples.at[sample,'GSM'],
        'SRR':small_samples.at[sample,'SRR'],'原始reads':int(small_samples.at[sample,'ENA_read_count_spots_or_pairs']),
        'mapped reads':int(qc.set_index('sample').at[sample,'total_mapped'])}
        for sample,role in [('pMN_WGA','WGA纯化glycoRNA候选来源'),('pMN_Input','同来源小RNA背景对照')]])
    text=f"""# GSE224128：我们鉴定的PMN glycoRNA候选与作者候选的逐RNA类型比较

**按论文九文库总count>100口径，本次鉴定出 {current['current_glycorna_candidates']:,} 条原代中性粒细胞（PMN）glycoRNA富集候选，并找回作者Table S2原始标记的全部 {evidence['author_original_candidates']} 条PMN候选。** 主分析以WGA纯化相对配对Input的富集为依据。在作者S2的同一展示范围内，本次得到105条候选；作者102条均恢复，其中91条RNA类型一致，同类型召回率为89.215686%。

本报告围绕候选鉴定、逐RNA类型组成和作者候选召回组织证据。全部小RNA的计数与注释提供检验背景，完整技术结果保存在[补充报告](SUPPLEMENTARY.md)。1,915条是论文>100口径的全量PMN发现结果；作者比较的基准是S2给出的PMN候选。当前通用模板采用总count>10×实际输入文库数，九库与两库的新结果见第6节。

## 1. 作者给出的候选与本次鉴定结果

| 对象 | 来源与数量 | 本报告用途 |
| --- | --- | --- |
| 作者提供的PMN glycoRNA候选 | 原始S2工作簿PMN_WGA_Enriched=1：102条 | 主比较的作者候选基准 |
| 我们鉴定的PMN glycoRNA候选 | 从raw counts重新计算Fisher/BH及RPM倍数：1,915条 | 本次全量发现结果 |
| 作者S2展示范围内的本次候选 | 本次候选与作者865个ReadSeq相交：105条 | 与作者102条作同范围比较 |
| 作者六比较候选并集 | S2各条件原始富集标记去重：398条 | 跨细胞/处理的补充比较，不能充当PMN候选 |
| 全部小RNA检验背景 | 九文库总counts>100：16,999条 | 计数背景和BH家族，不是glycoRNA鉴定总数 |
| 本次六比较候选并集 | 本次各条件富集calls去重：12,346条 | 补充条件结果，不是PMN鉴定总数 |

本轮直接重新读取[期刊原始Table S2工作簿](../../rawdata/newdata/24-Cell-rerun-GSE224128/supplementary/1-s2.0-S0092867423014435-mmc2.xlsx)的 {evidence['sheet']} 工作表，第{evidence['header_row']}行为表头；保留作者原始RNA类型、Excel行号和富集标记。作者865条表内还含未富集序列，不能把865条全部称为glycoRNA。作者PMN的102条原始候选导出为[pmn-author-original-candidates.tsv](result/pmn-author-original-candidates.tsv)，源工作簿SHA256见[作者比较汇总](result/pmn-glycorna-current-vs-author-summary.json)。

**为什么作者PMN只列102条：** S2第2行明确说明，只展示任一样本>200 RPM的高丰度序列；第11行再定义FDR<0.05、glycoRNA组分相对Input至少4倍为富集。先取865条高丰度展示序列，再按PMN富集标记得到102条。因此它们是高丰度展示范围内的PMN候选，并非所有PMN候选，也不是按PMN-WGA丰度排序取前102条。“任一样本”包括其它细胞/处理和Input，不要求每条在PMN-WGA中都>200 RPM。我们1,915条采用总counts>100及富集阈值，不附加这个高丰度展示限制。

## 2. PMN实验设计、比对和glycoRNA筛选

原代小鼠骨髓中性粒细胞的RNA分别经WGA凝集素亲和纯化及Input小RNA建库，公开数据均为SE101、每条件一个文库。Input是<300 nt小RNA背景；WGA为label-free亲和纯化。主对比为：

{table(primary_samples)}

九文库来自三种细胞：HOXB8（Input、Bio、WGA）、分化HOXB8（Input、Bio、WGA、BioPNG）、PMN（Input、WGA）。Bio采用Ac4ManNAz代谢标记、DBCO-biotin及streptavidin纯化；BioPNG是Bio纯化后、建库前PNGase F处理。六个对比分别与同细胞来源Input配对。完整[GSM/SRR及文库表](config/samples.tsv)和[九文库实验设计与read账目](SUPPLEMENTARY.md)记录各文库的来源与筛选背景。

1. 作者mode2剪接头，精确序列collapse、保留≥16 nt，恢复原始read权重。
2. Bowtie1过滤接头：-v 1 -k 3 --best --norc。
3. Bowtie2比对RNAcentral20/GRCm39 ncRNA transcript span双侧50 nt及45S：-D 20 -R 3 -N 0 -L 18 -i S,1,0.50 --score-min L,0,-0.6 -k 3 --norc。仅未命中query再比对mm10，同评分、-k 10、双链；多位点不重复增加count。
4. 九文库总counts>100定义16,999条检验序列。其它七个小RNA文库只参与全局预过滤，不将其富集calls合并进PMN结果。
5. 从原始counts构建[[WGA_count,WGA_mapped-WGA_count],[Input_count,Input_mapped-Input_count]]，右尾Fisher，在全部16,999条上BH校正。RPM分母为各文库全部ncRNA+genome mapped reads。
6. **FDR<0.05且RPM(WGA)/RPM(Input)≥4** 判为glycoRNA候选；Input=0且WGA>0时fold=Inf，仍须通过FDR。两者均0不入选。

2026-11-06补充分析直接读取[raw counts](result/small-rna-raw-counts.tsv.gz)和[mapped分母](result/small-rna-mapping-qc.tsv)，用SciPy fisher_exact与R stats::p.adjust(BH)重算统计；旧表仅提供RNAname/RNAtype/stage注释，不用旧P/FDR/call筛选。未重跑FASTQ比对。保存[全部背景的重算检验](result/pmn-glycorna-recomputed-tests.tsv.gz)及[当前glycoRNA候选](result/pmn-glycorna-current-candidates.tsv)。

## 3. 我们鉴定的glycoRNA与作者候选的逐RNA类型比较

**下表比较作者原始候选与本次富集候选。** “我们全量候选”合计1,915；“我们S2内(本次注释)”合计105，与作者102条作同范围比较。本次数量按本次代表类型分组，作者召回按作者类型分组；两种轴向在逐条类型转换表中衔接。序列召回逐ReadSeq精确匹配，分母为该作者RNA类型的候选；同类型召回进一步要求本次代表类型相同。额外3条按作者S2类型归类；零作者分母记为—。

{table(shown)}

作者102条全部找回（100%），其中91条类型一致（89.215686%），11条发生代表类型变化，详情见[类型转换](result/pmn-glycorna-recovered-type-transitions.tsv)。例如作者miRNA候选6条全部找回，但仅2条仍注释为miRNA，不能把序列召回100%写成类型复现100%。

S2内额外3条的作者Input均为0，作者原始flag为#DIV/0!；它们的作者RPM/FDR按同一数值阈值重算也应入选。保留“作者原始102条”及“按作者数值重算105条”两种口径，不改写作者名单。逐条见[额外3条](result/pmn-glycorna-s2-additional.tsv)。

1,810条本次候选位于S2展示范围外，作为扩展候选单列。作者GEO全表提供18,385条序列的RPM，完整PMN的FDR/富集标记未在该表提供。因此作者召回在S2范围内评估，全量集合相对作者的precision和recall记为未评估。

输出：[逐类型主比较表](result/pmn-glycorna-current-vs-author-by-type.tsv)、[逐序列主比较与范围标签](result/pmn-glycorna-current-vs-author-details.tsv)、[原始工作簿来源与比较汇总](result/pmn-glycorna-current-vs-author-summary.json)。统计单位是精确RNA片段/异构体，不是独立基因或逐条化学验证的糖基化分子。Genome为ncRNA未命中后的基因组来源未细分类，不是已知RNA家族。

## 4. PMN glycoRNA丰度与原文结果

我们1,915条候选占PMN-WGA全部mapped reads的{current['percent_all_PMN_WGA_mapped_reads']:.6f}%；两条关键45S片段合计占{key_fraction:.6f}%（作者25.680123%）。1,899条本次候选在作者GEO全序列表中出现，16条未出现；这是序列覆盖情况，不能据此判断16条为假阳性。逐类型丰度见[分布表](result/pmn-glycorna-type-distribution.tsv)，共同候选RPM核对见[比较表](result/pmn-glycorna-rpm-comparison.tsv)。

## 5. 运行、验收与补充材料

~~~bash
PY=/mnt/raid/wutian/.conda/envs/glycorna/bin/python
$PY script/write-report.py
$PY script/validate-delivery.py
~~~

主报告以当前PMN glycoRNA鉴定和作者S2候选比较为主。write-report.py刷新类型/S2表并从raw counts重算PMN筛选；validate-delivery.py核对筛选、逐类型分母、作者原始工作簿、序列交并集、来源SHA256及文档链接。

全部小RNA定量、九文库实验设计/逐阶段read账目、其它富集条件、四文库poly(A)技术复现及历史1,915条内部重算检查见[SUPPLEMENTARY.md](SUPPLEMENTARY.md)。[论文方法归档](../../rawdata/newdata/24-Cell-rerun-GSE224128/metadata/article-published.txt)与[GEO元数据](../../rawdata/newdata/24-Cell-rerun-GSE224128/metadata/GSE224128_series-and-samples.soft)支持实验设计。首次FASTQ处理：2026-10-30；本次补充分析：2026-11-06。记录见[docs/PROCESS.md](docs/PROCESS.md)，软件环境见[config/README.md](config/README.md)，验收见[delivery-validation.json](config/delivery-validation.json)。
"""
    text=text.replace('当前通用模板采用总count>10×实际输入文库数，九库与两库的新结果见第6节。',
        '当前通用模板采用总count>30×实际输入文库数，正式结果见本报告开头。')
    historical=text[text.index('\n\n'):].replace('\n## ','\n### ')
    text=selected_template_report()+'\n## 论文原始九库总count>100的复现记录\n'+historical
    (ROOT/'README.md').write_text(text,encoding='utf-8')
    internal=pd.read_csv(ROOT/'result/pmn-glycorna-current-vs-1915-by-type.tsv',sep='\t')
    with (ROOT/'SUPPLEMENTARY.md').open('a',encoding='utf-8') as handle:
        handle.write('\n\n## 11. 同一复现数据的历史1,915条重算一致性（内部技术核验）\n\n'
          '这里两侧都来自本任务，同一数据重算得到1915/1915序列及类型一致。该100%不作作者候选召回或独立生物学验证。\n\n'
          +table(internal.loc[(internal.reference_1915_candidates+internal.current_glycorna_candidates)>0])+
          '\n\n[冻结基准来源](config/pmn-baseline-1915.json)、[内部逐序列核对](result/pmn-glycorna-current-vs-1915-details.tsv)、[内部汇总](result/pmn-glycorna-current-vs-1915-summary.json)。\n')


def main():
    subprocess.run([sys.executable,str(ROOT/'script/summarize-small-rna-types.py')],check=True)
    subprocess.run([sys.executable,str(ROOT/'script/reanalyze-pmn-glycorna.py')],check=True)
    small=json.loads((ROOT/'result/small-rna-summary.json').read_text())
    type_summary=json.loads((ROOT/'result/small-rna-type-summary.json').read_text())
    pmn=json.loads((ROOT/'result/pmn-glycorna-reproduction-summary.json').read_text())
    current_pmn=json.loads((ROOT/'result/pmn-glycorna-current-vs-1915-summary.json').read_text())
    geo=pd.read_csv(ROOT/'result/small-rna-geo-comparison.tsv',sep='\t')
    calls=pd.read_csv(ROOT/'result/small-rna-s2-call-comparison.tsv',sep='\t')
    qc=pd.read_csv(ROOT/'result/small-rna-mapping-qc.tsv',sep='\t')
    diagnosis=json.loads((ROOT/'result/small-rna-diagnosis.json').read_text())
    rna=pd.read_csv(ROOT/'result/rnaseq-author-comparison.tsv',sep='\t')
    s1=pd.read_csv(ROOT/'result/rnaseq-s1c-comparison.tsv',sep='\t')
    checks=pd.read_csv(ROOT/'config/input-checksums.tsv',sep='\t')
    pairqc=pd.read_csv(ROOT/'result/rnaseq-mapping-qc.tsv',sep='\t')
    n_pairs=int(pd.to_numeric(pairqc['Number of input reads']).sum())
    pairpass=bool((pd.to_numeric(pairqc['Number of input reads'])==pd.to_numeric(pairqc['ENA_pairs'])).all())
    rawreads=0;rawpass=True
    samples=pd.read_csv(ROOT/'config/samples.tsv',sep='\t')
    for r in samples.loc[samples.assay=='ncRNA-Seq'].to_dict('records'):
        d=pd.read_csv(ROOT/'result'/f"{r['GEO_RPM_column']}.preprocess.tsv",sep='\t').set_index('metric')['value']
        rawreads+=int(d['raw_reads']);rawpass &= int(d['raw_reads'])==r['ENA_read_count_spots_or_pairs']
    strict=small['shared_sequences']==small['author_sequences'] and small['rerun_sequences']==small['author_sequences'] and bool((geo['max_absolute_RPM_error']<=.0001).all())
    acc=[
      {'item':'current PMN glycoRNA candidates versus prior 1915','status':'PASS' if current_pmn['missed_reference']==0 and current_pmn['current_only']==0 else 'DIFFERENT','value':f"{current_pmn['current_glycorna_candidates']} candidates; {current_pmn['intersection']}/1915 exact sequences; same-data recomputation"},
      {'item':'current PMN glycoRNA type agreement versus prior 1915','status':'PASS' if current_pmn['same_type_intersection']==1915 else 'DIFFERENT','value':f"{current_pmn['same_type_intersection']}/1915; same-data recomputation, not author full-set recall"},
      {'item':'FASTQ bytes/ENA MD5','status':'PASS' if checks['PASS'].all() and len(checks)==17 else 'FAIL','value':f'{len(checks)}/17'},
      {'item':'9 small-RNA raw read counts','status':'PASS' if rawpass else 'FAIL','value':str(rawreads)},
      {'item':'4 RNA-seq input pairs','status':'PASS' if pairpass else 'FAIL','value':str(n_pairs)},
      {'item':'author Perl trimming equivalence','status':'PASS' if json.loads((ROOT/'config/trimming-test.json').read_text())['exact_weighted_counts_equal'] else 'FAIL','value':'11247 sampled/synthetic records'},
      {'item':'Fisher/BH independent validation','status':'PASS' if all(json.loads((ROOT/'config/statistics-test.json').read_text())[k] for k in ['hypergeom_matches_scipy_fisher','BH_matches_R_p_adjust']) else 'FAIL','value':'SciPy Fisher / R p.adjust'},
      {'item':'mm10/M21 complete gene universe','status':'PASS' if (rna[['author_genes','rerun_genes','shared_genes']]==55536).all().all() else 'FAIL','value':'55,536 genes × 4 libraries'},
      {'item':'mm10/M21 log2 TPM correlation','status':'OBSERVED','value':f"{rna.log2_TPM_pearson.min():.8f}–{rna.log2_TPM_pearson.max():.8f}"},
      {'item':'strict full RNA-seq TPM/count equality','status':'PASS' if (rna.exact_TPM_genes==55536).all() and (rna.expected_count_MAE==0).all() else 'DIFFERENT','value':f"max log2 TPM RMSE {rna.log2_TPM_RMSE.max():.6g}"},
      {'item':'recover all author S2 enriched calls','status':'PASS' if int(calls.loc[calls.comparison=='union_S2','intersection'].iloc[0])==398 else 'DIFFERENT','value':str(int(calls.loc[calls.comparison=='union_S2','intersection'].iloc[0]))+'/398'},
      {'item':'PMN full candidate threshold/count contract','status':'PASS' if pmn['candidate_sequences']==1915 else 'FAIL','value':str(pmn['candidate_sequences'])+' sequence isoforms; FDR<0.05 and fold>=4'},
      {'item':'PMN author S2 candidate sequence recall','status':'PASS' if pmn['missed_author_S2_candidates']==0 else 'DIFFERENT','value':f"{pmn['recovered_author_S2_candidates']}/{pmn['author_S2_candidates']}; {pmn['S2_sequence_recall_pct']:.6f}%"},
      {'item':'PMN author S2 candidate same-type recall','status':'PASS' if pmn['reclassified_recovered_author_S2_candidates']==0 else 'DIFFERENT','value':f"{pmn['same_type_recovered_author_S2_candidates']}/{pmn['author_S2_candidates']}; {pmn['same_type_recall_pct']:.6f}%"},
      {'item':'PMN full candidate recall versus author full set','status':'NOT_ASSESSABLE','value':'NA; full author PMN FDR/call truth set not published'},
      {'item':'shared GEO representative RNA-type equality','status':'PASS' if type_summary['shared_type_changes']==0 else 'DIFFERENT','value':f"{type_summary['shared_type_changes']}/{type_summary['shared_sequences']} type labels differ"},
      {'item':'S2 representative RNA-type equality','status':'PASS' if type_summary['S2_type_changes']==0 else 'DIFFERENT','value':f"{type_summary['S2_type_changes']}/865 type labels differ"},
      {'item':'strict full GEO sequence/RPM equality','status':'PASS' if strict else 'DIFFERENT','value':f"{small['shared_sequences']}/{small['author_sequences']} shared; max error {geo.max_absolute_RPM_error.max():.6g} RPM"},
      {'item':'45S two isoforms >25% PMN WGA mapped reads','status':'PASS' if small['45s_PMN_WGA_percent']>25 else 'DIFFERENT','value':f"{small['45s_PMN_WGA_percent']:.6f}%"},
    ]
    pd.DataFrame(acc).to_csv(ROOT/'result/acceptance.tsv',sep='\t',index=False)
    (ROOT/'result/acceptance.json').write_text(json.dumps({'primary_object':'PMN glycoRNA candidates','current_pmn':current_pmn,'checks':acc,'small_rna':small,'rna_pairs':n_pairs},ensure_ascii=False,indent=2))
    md=f'''# GSE224128：Cell 2024 中性粒细胞 glycoRNA 从头复现与验收

本目录从完整 FASTQ 处理 **9 个小 RNA 文库与 4 个 poly(A) RNA-seq 文库**，获得独立计数、归一化和富集 calls，并与 GEO、补充表 S2 逐序列/逐基因比较。执行日期：2026-10-30；环境：glycorna。原始数据只读，未查看其它执行类似任务的并行工作文件夹。

小 RNA 复现获得 **{small['rerun_sequences']:,} 条**总计数 >100 的精确序列，与 GEO 的 {small['author_sequences']:,} 条共有 **{small['shared_sequences']:,} 条**。六个比较的全量富集并集为 **{small['rerun_glycorna_union']:,} 条**；与 S2 比较时固定在其 865 条高丰度序列范围。PMN 两条关键 45S 异构体占 WGA mapped reads 的 **{small['45s_PMN_WGA_percent']:.4f}%**（作者 25.6801%）。

**原代中性粒细胞（PMN）的完整 glycoRNA 富集候选为 {pmn['candidate_sequences']:,} 条。** 其中105条属于作者S2展示范围，作者原始102条全部找回；91条类型也一致，同类型召回率{pmn['same_type_recall_pct']:.6f}%。完整集合、逐RNA类型召回及11条类型变化见第5.0节。1,915条全量集合的作者真值未公开，不能将S2召回率写为全量召回率。报告补充日期：2026-11-05；此次从既有独立计数和检验结果补充统计与文档，未重跑FASTQ比对。

## 1. 验收结论

{table(pd.DataFrame(acc))}

严格数值验收要求序列集合相同，且每个 RPM 单元格误差 <=0.0001。相关性衡量表达图谱一致性，不替代逐值相同。全部复现计数从 FASTQ 得到；作者 RPM/FDR/calls 只在比较阶段读取。

## 2. 输入和实验设计

原始目录：/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/24-Cell-rerun-GSE224128。
Zhang et al., Cell 187, 846–860.e9 (2024)，[DOI 10.1016/j.cell.2023.12.033](https://doi.org/10.1016/j.cell.2023.12.033)，[GSE224128](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224128)。

17 个 FASTQ 共 {int(checks['bytes'].sum()):,} bytes，独立 MD5 与 ENA 全部一致并记录 SHA256。SE101 共 {rawreads:,} reads；PE101 共 {n_pairs:,} pairs。小 RNA 每条件一个公开文库，不能当作生物学重复。polyA mock/exRNaseA 各两重复。

{table(samples[['SRR','title','GEO_RPM_column','ENA_read_count_spots_or_pairs']])}

GSM、SRX、BioSample、配对与文件详见 [samples.tsv](config/samples.tsv)。S2 PMN_* 与 GEO pMN_* 显式对应；作者代码中的额外 HOXB8 BioPNG 没有公开数据，不增加虚拟样本。

## 3. 方法证据与参考

依据正式版 PDF 的 STAR Methods、GEO sample processing、作者 [Neutrophil_RNA](https://github.com/YaleLuLab/Neutrophil_RNA) commit b7cb1bb1fa20d952003c0974a768b33fafa41517。证据与预定义验收见 [method-evidence.md](docs/method-evidence.md)。

小 RNA 从项目公共 RNAcentral release20 GRCm39 GFF3 保留 transcript，去除 lncRNA/piRNA/misc（含 misc_RNA）。按作者索引名 noLPM_50flank_with45S，两端延伸 50 nt 后按链从 GRCm39 primary assembly 提取，含 **38,595 个 RNAcentral 区间 + NR_046233.1 45S**。GRCm39 genome 复用项目公共 Ensembl113 primary assembly；fallback 为 UCSC mm10。全部索引在本目录从头构建。参考记录、0-based half-open 区间和链见 [ncrna-reference-records.tsv](config/ncrna-reference-records.tsv)。

作者未归档完整建库程序、参考 FASTA、IlluminaAdaptor_SpikeIn 库。因此本次明确以 50 nt flank 重建，并在 align-small-rna.py 固定四条标准 Illumina 接头预过滤，不添加未知 spike-in。同分定位、flank 构建、参考内容和软件版本差异均可能影响部分分母与代表注释，不能声称完全相同的原始参考。

polyA 分支正文写 GRCm39+DESeq2；GEO/作者 HTML 为 mm10+GENCODE M21+STAR/RSEM。为直接按相同 gene_id 比较公开 genes.results，本次采用 **mm10/M21 STAR/RSEM**，再按正文用 DESeq2 归一化独立 counts。正文 GRCm39 分支另行全量执行，见第 10 节。M21 从官方 GENCODE 下载，将 M21 accession contig 转换为 UCSC mm10 名称，保留全部 55,536 个基因。原始未转换试跑遗漏的 86 个基因已通过重建 RSEM 参考并全量重算修正；映射见 config/m21-contig-aliases.tsv，STAR/RSEM 转录本集合一致性见 config/ucsc-fixture-test.json。

所有论文、源码、原始比较结果与参考输入 SHA256/来源见 [source-provenance.tsv](config/source-provenance.tsv)。

## 4. 小 RNA 从头处理流程

1. 流式读取完整 FASTQ，核对结构和序列/质量长度；按作者 mode2 剪标准接头 TGGAATTCTCGGGTGCCAAGG。先查 15 nt 非贪婪匹配，再查 14–5 nt 前缀（保留 >=18 nt、贪婪匹配）。不额外质量修剪。
2. 精确序列 collapse，保存 _x<count> 原始 read 权重，保留长度 >=16 nt。C++ 优化实现与原作者 Perl 在 9,000 条真实 reads+2,247 条边界记录上保留序列及计数完全相同。
3. Bowtie1 adapter 预过滤：-f -v 1 -k 3 --best --norc。
4. Bowtie2 ncRNA：-f -D 20 -R 3 -N 0 -L 18 -i S,1,0.50 -k 3 --score-min L,0,-0.6 --norc。
5. 余下序列比对 mm10：同参数，-k 10，允许两条链。默认 seed 0，每样本 8 threads，无随机抽样。
6. 每 query 每阶段只计一次原始权重，按精确 ReadSeq 整合，多位点取每样本 max，不相加；九文库总计数 **>100**。以过滤后的全量序列为每个比较的 BH 家族。
7. RPM=序列 counts / **全部 ncRNA+genome mapped reads** ×1e6。分母含低计数 reads，排除 adapter/unmapped，不能用过滤矩阵列和。
8. purified/input 两文库右尾 Fisher：[[pur_count,pur_total-pur_count],[input_count,input_total-input_count]]；逐比较 BH。等价超几何右尾已与 SciPy Fisher 验证；BH 与 R p.adjust 对照。
9. **FDR<0.05 且 RPM 比 >=4** 判富集；input=0 且 purified>0 为 Inf，两者都零不富集。不加伪计数或未公开的重复。

{table(qc[['sample','ncrna','genome','total_mapped','adapter_reads']])}

比对日志的百分比以 collapsed unique query 为单位；上表为原始 read 权重。全量 [raw counts](result/small-rna-raw-counts.tsv.gz)、[RPM/Fisher/BH](result/small-rna-normalized-and-tests.tsv.gz)、[逐比较 calls](result/glycorna-enriched-by-comparison.tsv)、[calls 并集](result/glycorna-enriched-union.tsv)。

## 5. 小 RNA 与原始结果比较

GEO 有 18,385 条精确序列、9 个 RPM 列；S2 为任一文库 >200 RPM 的 865 条高丰度子集。作者 S2 calls 并集 398 条、PMN 102 条。S2 零 input 公式异常单独保留，比较不修改作者数字标记。20 个逐比较 flag 差异均对应 input=0，详见 [calls 差异](result/s2-call-disagreements.tsv)。

### GEO RPM

{table(geo[['sample','shared_sequences','author_recall','RPM_pearson','log2_RPM_pearson','RPM_spearman','max_absolute_RPM_error']])}

缺失的 1,438 条序列已逐一回查独立 mapped counts：其中 1,433 条已比对、但九个公开文库总计数 <=100，另外 5 条没有比对计数；前者因作者代码规定的 >100 阈值未进入最终表。作者 MATLAB 的过滤涉及 10 个样本，其中 HOXB8 BioPNG 没有公开，GEO 输出只有九列；此外少量计数受比对版本/参考影响。该结果符合过滤输入不完全相同的情况；缺失文库未公开，无法逐值核验其对过滤的贡献。本次另有 52 条达到阈值的序列不在 GEO 中，保留于独立结果，不用原表集合约束发现。见 [缺失逐序列诊断](result/author-missing-sequence-diagnosis.tsv)、[诊断汇总](result/small-rna-diagnosis.json)。

共有序列九文库 RPM Pearson 均 >0.9999999，log2(RPM+1) Pearson 为 0.99807–0.99994。S2 865 条全部恢复，398 条作者 calls 全部找回；阈值规则重算的并集为 400 条，多出的两条是作者原表零 input 标记口径差异。PMN 原 102 条全找回，本次 105 条亦与原 S2 RPM/FDR 按阈值重算相同。全量检验得到的 12,346 条不能与 S2 的 398 条高丰度子集直接比较。

仅按 ReadSeq 精确连接，不以 RNAname/坐标模糊匹配。[完整误差表](result/small-rna-geo-comparison.tsv)、[作者序列缺失表](result/author-sequences-missing.tsv)。

![九文库 RPM 比较](figure/small-rna-author-rpm.png)

### S2 calls

{table(calls)}

rerun_all_calls 是全量检验发现数；rerun_S2_calls 才与作者 865 条子集直接比较。recall=交集/作者，precision=交集/复现子集，Jaccard=交集/并集。[逐条对照](result/s2-per-sequence-comparison.tsv)。

### PMN 45S 关键异构体

TCTTAGATCGATGTGGTGCTC（21 nt，45S 652–672）与 CTCTTAGATCGATGTGGTGCTC（22 nt，651–672）PMN WGA RPM 合计 **{small['45s_PMN_WGA_percent']*10000:.6f}**，占 mapped reads **{small['45s_PMN_WGA_percent']:.6f}%**。作者值 25.6801226%，论文“>25%”。[逐条 RPM/富集结果](result/45s-key-isoforms.tsv)。两个端点异构体不计作两个独立基因。

## 6. polyA RNA-seq 复现与比较

STAR 2.7.11b / RSEM 1.3.1，mm10/M21，完整 PE101；--paired-end --strandedness none --no-bam-output -p 12，修正后的正式定量同时四文库各 12 threads。作者未提供链特异性与完整命令，本次明确采用 RSEM 默认 unstranded、uniform RSPD 和 ENCODE3 STAR 参数；STAR 在既有 mm10 基因组索引上以完整修正 GTF 增补 junction/transcript 信息，小数据核对 STAR BAM header 与 RSEM 全部转录本 ID 完全相同：

~~~text
--outFilterType BySJout --outFilterMultimapNmax 20
--outFilterMismatchNmax 999 --outFilterMismatchNoverLmax 0.04
--alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000
--alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --sjdbScore 1
--quantMode TranscriptomeSAM
~~~

索引 sjdbOverhang=100；不额外剪切原始 FASTQ。RSEM expected_count/TPM/FPKM，未加 Gibbs 采样；带版本号 gene_id 精确对齐。为绕过共享磁盘的长时间写回阻塞，正式重算的 BAM 与 RSEM 大型临时文件写入匿名 RAM 文件，通过本目录内 symlink 访问，成功定量后关闭并移除链接；没有在任务以外目录写入。临时 BAM 不作为交付物保留，最终 genes/isoforms.results、模型、日志和 config/*memory-temporaries.json 的字节记录保留，可由完整命令重新生成。

{table(pairqc[['run','Number of input reads','Uniquely mapped reads %','% of reads mapped to multiple loci']])}

{table(rna[['run','author_genes','rerun_genes','shared_genes','TPM_pearson','log2_TPM_pearson','expected_count_pearson']])}

数值误差另列如下；result/SRR2328630*.gene-comparison.tsv.gz 保留四文库的全部逐基因 TPM、counts 和 log2 差值，零表达基因也在比较内。

{table(rna[['run','exact_TPM_genes','mean_abs_TPM_error','max_abs_TPM_error','log2_TPM_RMSE','expected_count_MAE']])}

![逐基因 TPM 比较](figure/rnaseq-author-tpm.png)

S1C 使用作者 HTML 的 log2(TPM+1) 口径，报告全基因及去除 gene_name 含 Gm 的子集。先各组两重复平均 TPM，再 log2(+1)：

{table(s1)}

![mock/exRNaseA](figure/rnaseq-mock-exrnase.png)

另存 [样本间相关](result/rnaseq-rerun-sample-correlations.tsv)，区分组均值和各对重复。整体相关性不替代逐基因差异检验。

DESeq2 将独立 RSEM expected counts 四舍五入，用 design=~condition、median-ratio size factors、默认 Wald 分析；[归一化 counts](result/rnaseq-deseq2-normalized-counts.tsv.gz)、[探索性差异结果](result/rnaseq-deseq2-results.tsv)、[size factors](result/rnaseq-deseq2-size-factors.tsv)。作者未公开对应 DESeq2 表，故此输出为本次重算，不声称原 DESeq2 数值完全复现。

## 7. 执行方式、版本与资源

~~~bash
cd /mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/6.1sol-24-Cell-rerun-GSE224128
source /mnt/raid/wutian/miniconda3/etc/profile.d/conda.sh
conda activate glycorna
bash script/reproduce.sh
# 使用完整比对，仅重算统计、比较和报告
bash script/reproduce.sh --compare-only
~~~

完整入口重新生成中间产物，原始输入只读。首次执行为参考构建、预处理和独立分支适当并发，参数与完整入口一致。索引：ncRNA 16 threads、mm10 24 threads、STAR 24 threads；小 RNA 九文库并发各 8 threads；polyA 修正版四文库并发各 12 threads；初始未转换试跑两文库各 16 threads 单独保留。正文 GRCm39 四文库并发各 12 threads。磁盘保存参考、SAM 和最终结果，正式 mm10/M21 的大型临时文件使用 RAM；默认四文库并发需要数百 GiB 可用内存，较小机器应设置 RNASEQ_JOBS=1，并减少其它分支并发。该实现依赖 Linux memfd 和 /proc。

Bowtie1 1.3.1，Bowtie2 2.5.5，STAR 2.7.11b，RSEM 1.3.1，samtools 1.24，Python 3.11.16。[软件版本](config/software-versions.txt)、[完整 conda 规格](config/glycorna-explicit.txt)、[R session](config/r-session-info.txt)。C++ 裁剪器由系统 g++/zlib 编译为本目录可再生程序；未安装额外软件。config/*.commands.json 保存实际每样本命令。

## 8. 目录与结果解释

| 目录 | 内容 |
|---|---|
| [script/](script/README.md) | 全量执行、参考、统计、比较、验证与报告代码 |
| [config/](config/README.md) | 样本、哈希、命令、环境规格 |
| [docs/](docs/README.md) | 一手方法证据、预定义验收和过程记录 |
| [reference/](reference/README.md) | 本目录重建的 FASTA/GTF/index |
| [data/](data/README.md) | collapsed reads、逐阶段 SAM、STAR/RSEM |
| [result/](result/README.md) | 独立计数、calls、逐项验收 |
| [figure/](figure/README.md) | 比较图 |
| [logs/](logs/README.md) | 实际执行日志 |

机器可读验收：[acceptance.tsv](result/acceptance.tsv)、[acceptance.json](result/acceptance.json)。研究单位是精确 RNA 序列候选，不是糖基化位点。代表注释不等于唯一定位。ncRNA Start/End 为参考转录本的 1-based inclusive；genome fallback 为 mm10 染色体相同格式，两种坐标空间不能互换。RNAcentral 的首条代表注释会受重复区间、同分比对和 query 名称影响；本次确定性 count/sequence 排序与作者 Perl 随机 hash 平局顺序不同，因此不以代表 RNAname/Start 的逐字相等作为主验收。
'''
    extra='\n\n## 9. 验证与交付\n\nvalidate-delivery.py 检查整数计数、总计数阈值、精确序列唯一性、逐文库 read 权重守恒、RPM 恒等式、FDR/fold calls、四文库 TPM 总量、PE 输入 pairs、成功退出标记和 README 链接。结果见 config/delivery-validation.json；输出 SHA256 见 config/output-manifest.tsv。SMALL_RNA_THREADS/SMALL_RNA_JOBS 和 RNASEQ_THREADS/RNASEQ_JOBS 可调整比对线程与并发数。\n'
    if (ROOT/'result/grcm39-summary.json').exists():
        g=json.loads((ROOT/'result/grcm39-summary.json').read_text())
        gm=pd.read_csv(ROOT/'result/grcm39-author-count-comparison.tsv',sep='\t')
        extra+='\n## 10. 正文 GRCm39 + DESeq2 独立分支\n\n四个完整 PE101 文库另行对 GRCm39 primary assembly 比对，使用 Ensembl113 注释（正文未指定注释版本），STAR 参数同上述 ENCODE3，GeneCounts unstranded 输出后直接 DESeq2。该分支完成正文的 GRCm39/DESeq2 处理；mm10/M21/RSEM 分支负责 GEO 原始结果直接比较。结果不是将 mm10 counts 重命名为 GRCm39。\n\n'
        extra+=f"共 {g['n_genes']:,} 个注释基因，组均值 log2(DESeq2 normalized counts+1) R²={g['DESeq2_group_mean_log2_normalized_counts_R2']:.8f}。这里是 normalized counts 相关，不能与 TPM 相关当作同一量。DESeq2 的 parametric dispersion trend 不适合本数据，程序按默认规则自动改用 local fit；该信息保留在 logs/paper-grcm39.log，未手动选择以改善结果。\n\n"
        extra+='GRCm39 与原始 mm10 RSEM counts 比较时去除 ENSMUSG 版本号并核对一对一，只比较相同稳定基因 ID；不做坐标转换，不能将 STAR uniquely mapped/unambiguous gene counts 与 RSEM 多重匹配 expected counts 要求逐值相同。\n\n'+table(gm)+'\n\n'
        extra+='输出：[raw counts](result/grcm39-raw-counts.tsv.gz)、[DESeq2 normalized counts](result/grcm39-deseq2-normalized-counts.tsv.gz)、[差异检验](result/grcm39-deseq2-results.tsv)、[GRCm39 汇总](result/grcm39-summary.json)、[mapping QC](result/grcm39-mapping-qc.tsv)。每样本 GRCm39 命令和 R 会话亦保留于 config/。\n\n![GRCm39 DESeq2 对照](figure/grcm39-deseq2-mock-exrnase.png)\n'
    experiment=(ROOT/'docs/small-rna-experiment-and-quantification.md').read_text()
    mapping=(ROOT/'docs/small-rna-mapping-and-counting.md').read_text()
    types=(ROOT/'docs/small-rna-type-comparison.md').read_text()
    pmn_report=(ROOT/'docs/pmn-glycorna-reproduction.md').read_text()
    md=md.replace('## 3. 方法证据与参考',experiment+'\n\n## 3. 方法证据与参考')
    md=md.replace('## 5. 小 RNA 与原始结果比较',mapping+'\n\n## 5. 小 RNA 与原始结果比较\n\n'+pmn_report)
    md=md.replace('## 6. polyA RNA-seq 复现与比较',types+'\n\n## 6. polyA RNA-seq 复现与比较')
    supplementary=md+extra
    supplementary=supplementary.replace('# GSE224128：Cell 2024 中性粒细胞 glycoRNA 从头复现与验收',
        '# GSE224128补充分析：全部小RNA定量、其它条件及poly(A)技术复现',1)
    supplementary=supplementary.replace('本目录从完整 FASTQ 处理',
        '当前30×正式结果及论文>100口径1,915条的逐类型比较见[主README](README.md)。本报告保留技术背景；其中第5.0节记录前次PMN/S2比较。\n\n本目录从完整 FASTQ 处理',1)
    (ROOT/'SUPPLEMENTARY.md').write_text(supplementary,encoding='utf-8')
    write_primary_report(pmn,samples,qc)
    print('PMN glycoRNA primary README, supplementary report and acceptance tables generated')
if __name__=='__main__':main()
