#!/usr/bin/env python3
# Purpose: Write a self-contained account of the complete scoped RNA analysis, references, identification and post hoc comparison
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30
import json
import os
import sys
from pathlib import Path
from urllib.parse import quote

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
from common import ARCHIVE, CALLS, COMPARE, CONFIG, PROJECT, RAW, READS, REF, ROOT, VEGF, read, save_json, sha


def link(path, label=None):
    path = Path(path)
    return '['+(label or path.name)+']('+quote(os.path.relpath(path, ROOT), safe='/')+')'


def table(rows):
    if not rows:
        return '无记录。\n'
    columns = list(rows[0])
    return '| '+' | '.join(columns)+' |\n| '+' | '.join('---' for _ in columns)+' |\n'+''.join(
        '| '+' | '.join(str(row[column]).replace('|', '\\|').replace('\n', ' ') for column in columns)+' |\n' for row in rows)


def figure(types):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    own = [row for row in types if int(row['stable_ids']) or int(row['coordinate_entities'])]
    names = [row['rna_type'] for row in own]
    fig, ax = plt.subplots(figsize=(10, 5.5))
    positions = list(range(len(own)))
    ax.barh([p-0.18 for p in positions], [int(row['stable_ids']) for row in own], height=0.35, color='#83639f', label='Stable RNA IDs')
    ax.barh([p+0.18 for p in positions], [int(row['coordinate_entities']) for row in own], height=0.35, color='#ea7827', label='ID-coordinate entities')
    ax.set_yticks(positions, names); ax.set_xlabel('Annotation candidates supported by enriched RT-stops')
    ax.invert_yaxis(); ax.legend(frameon=False); ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    for suffix in ['png', 'pdf']:
        fig.savefig(COMPARE / 'figure' / ('rna-type-counts.'+suffix), dpi=180)
    plt.close(fig)


def main():
    state = json.loads((CALLS / 'result/identification-complete.json').read_text())
    comparison = json.loads((COMPARE / 'result/comparison-complete.json').read_text())
    assert state['status'] == comparison['status'] == 'PASS'
    assert sha(CALLS / 'result/identification-complete.json') == comparison['identification_freeze_sha256']
    reference = json.loads((REF / 'result/reference-complete.json').read_text())
    counts = read(CALLS / 'result/rna-type-counts.tsv')
    source_counts = read(COMPARE / 'result/official-reference-type-comparison.tsv')
    old_refs = read(COMPARE / 'result/original-reference-type-comparison.tsv')
    canonical = read(REF / 'result/canonical-rRNA.tsv')
    outcomes = {row['primary_rna_id']: row for row in read(CALLS / 'result/reference-identification-outcomes.tsv')}
    sample_meta = {row['run_accession']: row for row in read(PROJECT / 'test/replication_26_09_15/config/samples-human.tsv')}
    prep = {row['run']: row for row in read(READS / 'result/preprocessing-counts.tsv')}
    accounting = read(READS / 'result/cascade-accounting.tsv')
    versions = read(COMPARE / 'result/version-counts.tsv')
    differences = read(COMPARE / 'result/rna-type-comparison.tsv')
    figure(counts)
    pieces = ['# GSE136967：限定RNA研究范围的参考重建与glycoRNA鉴定\n\n本分析从8个原始FASTQ出发，重建独立多序列RepeatRNA与tRNA参考，完成预处理、七层级联比对、三分支RT-stop富集计算和RNA坐标归属。研究范围限定为用户指定的13种RNA标签；rRNA参考与注释统一采用VEGF human curated标准，genome不mask。鉴定规则在读取原文结果前冻结，原文比较在鉴定独立验收完成后执行。\n']
    pieces.append('## 1. 实验设计和输入数据\n\n研究为 **GSE136967 / PRJNA564122**。H9 ES与HeLa细胞经100 μM Ac4-ManNAz处理24 h，RNA提取/纯化、Proteinase K处理、DBCO-biotin点击标记、小RNA分级和富集。每种细胞比较Input small RNA与ManNAz-enriched small RNA；Input同样来自糖前体处理细胞。'+link(PROJECT / 'test/replication_26_09_15/data/GSE136967_series_matrix.txt.gz', '原始GEO实验信息')+'。\n\n4个文库、8个NextSeq 500单端76 nt run；同条件两个run共享GSM/SRX，是同一文库的测序run。位点一致性要求作用于这两个run，不解释为两个独立生物学重复。H9和HeLa分别计算富集，最终取并集。\n')
    pieces.append(table([{'细胞': sample_meta[run]['cell_or_model'], '条件': sample_meta[run]['condition'],
                         'GSM': sample_meta[run]['gsm'], 'SRX': sample_meta[run]['experiment_accession'], 'run': run,
                         '原始reads': sample_meta[run]['read_count'], '原始FASTQ': link(PROJECT / 'rawdata/GSE136967' / (run+'.fastq.gz'), 'FASTQ')}
                        for run in sorted(sample_meta) if run in prep]))
    pieces.append('\n'+link(PROJECT / 'test/replication_26_09_15/config/samples-human.tsv', '官方测序元数据')+'；'+link(ROOT / 'main/config/samples.tsv', '本次run分组')+'。八个压缩FASTQ的MD5与官方元数据一致，并保存实际SHA-256。\n')
    pieces.append('## 2. 研究范围与预先固定的分析规则\n\n允许的RNA类型为：`'+', '.join(CONFIG['allowed_rna_types'])+'`。采用严格白名单，circRNA、piRNA、lncRNA、编码RNA及其它未列类型不参加本次RNA注释候选。YRNA与Y_RNA保留源标签分别统计。\n\nRepeatRNA分支用于snRNA、snoRNA、SRP_RNA、YRNA/Y_RNA及canonical rRNA；tRNA单独建库。白名单中的miRNA、pre_miRNA、scaRNA、RNase_P_RNA、telomerase_RNA及其它ncRNA没有各自独立级联参考，仍可由genome信号或RepeatRNA/tRNA投射位点对其注释的overlap识别；最终类型以目标注释为准。病毒与ERV层继续作为级联过滤层，不产生本次glycoRNA候选。\n\n'+link(ROOT / 'main/config/analysis.json', '冻结分析配置')+'规定MAPQ≥30、collapse记录权重1、两个run同位点各≥1、RPM/log2FC及严格log2FC>1阈值。参数不依赖原文候选数量。最终注释排除研究范围外条目；genome的比对和RPM仍以完整未mask基因组信号计算，不能将“范围限定”误读为先从FASTQ中识别并删除这些RNA的所有reads。\n')
    pieces.append('## 3. 数据库来源、参考选取和重建理由\n\n### 3.1 官方数据库与职责\n\n采用 **RNAcentral 28.0、taxid=9606、GRCh38坐标标签**。human FASTA提供序列；BED12提供转录本坐标、外显子块和类型；GFF3提供描述；专家数据库mapping提供来源与基因交叉引用。下表11个文件逐一核对下载manifest的大小和SHA-256。\n')
    pieces.append(table([{'源文件': link(row['resolved_path']), '版本': row['release'], '来源': '['+row['name']+']('+row['url']+')', 'bytes': row['bytes']}
                         for row in read(REF / 'result/database-source-manifest.tsv')]))
    pieces.append('\n'+link(REF / 'result/database-source-manifest.tsv', '官方来源和完整SHA-256')+'。序列由这些官方文件重新提取，未从docs_lite拼接参考提取。\n\n### 3.2 rRNA：VEGF human策略及统一注释标准\n\n依据 '+link(VEGF / 'README.md', 'VEGF human方案')+'、'+link(VEGF / 'main/config/curation-rules.tsv', '纳入规则')+' 与其已冻结curated集合。VEGF human实现先接受与作者参考精确一致的条目；其余路径要求合法ACGTN、长度≥10、有GRCh38位置，排除pseudogene/partial/fragment/related，再接受canonical RNA5S/RNA5-8S/RNA18S/RNA28S/RNA45S/RNR1/2或product精确为5S/5.8S的LOC条目。**本次20条均来自冻结的human作者兼容集合**，从RNAcentral28官方FASTA重新提取，逐条对照curated序列。\n\n同一标准同时作用于RepeatRNA参考与最终注释：仅纳入这20个rRNA ID对应的RNAcentral28位置；canonical ID即使源标签是ncRNA也按rRNA记录。泛化ncRNA条目若描述明确为ribosomal RNA/rRNA，也须通过同一名单；避免同一12S/16S信号被数千个片段/变体条目重复展开。具体SRP_RNA标签优先于历史“7S ribosomal RNA”描述，防止误删SRP RNA。\n')
    pieces.append(table([{'基因': row['gene_name'], 'RNAcentral ID': row['primary_rna_id'], '组分/product': row['product'], '长度nt': row['length']}
                         for row in canonical]))
    pieces.append('\n20条包括5S 3条、5.8S 3条、18S 2条、28S 5条、45S 5条、线粒体12S/16S各1条；共20个ID，对应94个注释坐标实体。45S为前体参考，不能把所有rRNA参考统称为成熟分子。'+link(REF / 'result/canonical-rRNA.tsv', '逐条参考与序列哈希')+'；'+link(REF / 'data/canonical-rRNA.fa', '20条rRNA FASTA')+'；'+link(REF / 'result/policy-source-manifest.tsv', '策略来源哈希')+'；'+link(REF / 'result/rRNA-identity-exclusions-under-other-types.tsv', '其它源标签下rRNA身份条目的排除审计')+'。\n\n### 3.3 RepeatRNA与tRNA序列构建\n\nRepeatRNA按官方BED与专家mapping中的指定类型选人类序列；rRNA统一替换为上述集合。tRNA严格取RNAcentral28 GTRNADB mapping中taxid=9606、database=GTRNADB、type=tRNA的集合。保留源序列方向，大写且U→T；不补CCA、不人工剪接或成熟化，不拼接spacer。空序列与非ACGTN条目单列排除。\n\n在各分支内按序列SHA-256精确去重，所有源ID保留在member表，近似变体独立保留。每个不同序列是FASTA中一个独立record，两套FASTA分别建立Bowtie2联合索引。这样增加序列只需更新记录和索引，不需要维护拼接家族边界；坐标投射使用每个源转录本的BED12。\n')
    pieces.append(table([{'分支': branch, '独立序列': value['unique_sequences'], '源RNA ID': value['source_ids'], '总nt': value['bases'],
                         'FASTA': link(REF / 'data' / (branch+'.fa'))} for branch, value in reference['branches'].items()]))
    pieces.append('\n'+link(REF / 'result/reference-members.tsv', '源ID与参考序列对照')+'；'+link(REF / 'result/reference-sequences.tsv', '唯一序列和类型')+'；'+link(REF / 'result/excluded-reference-sequences.tsv', '序列排除记录')+'；'+link(REF / 'result/reference-loci.tsv', '源转录本位置与投射资格')+'。\n\n### 3.4 统一注释和基因组\n\n注释只保留白名单类型；tRNA注释须含GtRNAdb或Ensembl来源（不区分数据库名大小写）。保留源外显子结构，用BED0半开坐标，统一chr前缀和MT名称。49条原始BED记录存在外显子块超出span等异常，逐行记录后排除。严格12列BED12的第4列保存审计号，其余元数据另表。\n\n基因组直接使用原GRCh38标签Bowtie2索引，**不mask RepeatMasker区域**；genome上的tRNA、rRNA继续进入相交，rRNA仍受统一名单限制。原索引未提供精确assembly accession，因此记录索引组件SHA-256标识实际版本。DV、ZV、HCV_JFH1和ERV同样引用原索引。'+link(REF / 'result/index-manifest.tsv', '全部索引路径、字节数和SHA-256')+'；'+link(REF / 'data/annotation.bed', '严格12列注释BED')+'；'+link(REF / 'result/annotation-metadata.tsv', '当前注释元数据')+'；'+link(REF / 'result/invalid-annotation-intervals.tsv', '异常原始坐标')+'；'+link(REF / 'result/annotation-exclusion-summary.tsv', '按类型和原因的注释筛选')+'。\n')
    pieces.append('\n标签冲突审计：RNAcentral源标签中有14条circRNA坐标记录（VEGF名单中的5.8S/MT-RNR2），另有4条ncRNA记录；这些记录依据已冻结的canonical rRNA身份统一标为rRNA，并非引入circRNA候选。其它circRNA仍全部排除。'+link(REF / 'result/annotation-type-reclassifications.tsv', '源标签与最终类型逐条对照')+'。\n')
    pieces.append('## 4. 重建参考与官方参考的逐类型比较\n\n### 4.1 与RNAcentral28官方注释比较\n\n“官方ID/实体”指原始human GRCh38 BED，尚未限定本研究范围；“纳入注释”是完成范围、来源、rRNA身份及坐标合法性筛选后的数据库；“级联参考”是实际比对的FASTA。三者是不同单位，某类型级联参考为0仍可由genome识别。\n')
    pieces.append(table([{'RNA类型': row['rna_type'], '官方ID/实体': str(row['official_RNAcentral_stable_ids'])+'/'+str(row['official_RNAcentral_entities']),
                         '纳入注释ID/实体': row['annotation_stable_ids']+'/'+row['annotation_coordinate_entities'],
                         '级联参考ID/序列': row['reference_stable_ids']+'/'+row['reference_unique_sequences']}
                        for row in source_counts]))
    pieces.append('\n'+link(COMPARE / 'result/official-reference-type-comparison.tsv', '完整官方数据库比较')+'；'+link(REF / 'result/official-annotation-type-counts.tsv', '全部官方类型，包含研究范围外条目')+'。\n\n### 4.2 与原FAST-iCLIP参考比较\n\n原RepeatRNA为19个家族片段拼成一条长序列；下表将其按原positions拆开用于比较，原tRNA由归档索引inspect恢复。原家族片段数不是原参考的稳定RNA ID数，不能与重建URS数量作同义解释。7SK在原参考中属于lncRNA，本研究范围将其排除。\n')
    pieces.append(table([{'RNA类型': row['rna_type'], '原片段/参考record': row['original_reference_records'],
                         '原序列在新同类型中精确存在': row['original_records_exactly_present_in_rebuilt'],
                         '重建独立序列': row['rebuilt_unique_sequences'], '本次范围内': row['in_current_scope']} for row in old_refs]))
    pieces.append('\n'+link(COMPARE / 'result/original-reference-sequence-coverage.tsv', '每条原参考的长度、哈希和精确序列覆盖')+'；'+link(COMPARE / 'result/original-reference-type-comparison.tsv', '原参考逐类型比较')+'。参考比较在鉴定冻结后执行，没有参与序列纳入或阈值选择。\n')
    pieces.append('## 5. 原始reads处理、级联比对和信号过滤\n\n### 5.1 从原始FASTQ重新预处理\n\n每个run重新执行：`fastq_quality_filter -Q33 -q25 -p80` → `fastx_collapser -Q33` → `fasta_to_fastq.pl` → `fastx_clipper -n -l32 -Q33` → `fastx_trimmer -f18 -Q33`。质量筛选要求至少80%碱基Q≥25；collapse在去接头与前17 nt之前按完整序列合并。3′ adapter为 `AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG`；去前17 nt后至少15 nt。converter写入I/Q40重建质量；不能用它判断真实原始测序质量。\n\ncollapse后每条记录权重1，不按标题中的_xN展开原始丰度。它不等同于引入UMI模型或定量糖基化占有率。质量筛选和collapse大中间文件完成后删除，保留计数、日志、原文件哈希和最终处理FASTQ。\n')
    pieces.append(table([{'run': run, '原始reads': row['raw_reads_official_metadata'], '质量通过': row['quality_pass_reads'],
                         'collapse独立记录': row['collapsed_unique_records'], '处理完成记录': row['processed_records'],
                         '处理FASTQ': link(row['output'], 'FASTQ')} for run, row in sorted(prep.items())]))
    pieces.append('\n原始预处理结果须通过检查点、计数及输出SHA-256验收；临时文件清理单独记录，不作为RNA鉴定条件。'+link(READS / 'result/preprocessing-complete.json', '预处理计算与清理状态')+'。\n')
    pieces.append('\n'+link(READS / 'result/preprocessing-counts.tsv', '预处理完整计数、MD5与SHA-256')+'；'+link(READS / 'result/preprocessing.log', '预处理日志')+'。\n\n### 5.2 七层级联顺序与实际参数\n\n**DV → ZV → HCV_JFH1 → RepeatRNA → ERV → tRNA → genome**。全部8 run×7层共56个stage重新运行；每层完全未比对的reads进入下一层，已比对但低MAPQ的reads不会下传。使用归档Bowtie2 **2.4.4** 的end-to-end/sensitive默认参数，每条read报告一个主比对，不设`--local`、`-k`、`-a`。\n\n实际基本命令：\n\n~~~bash\nbowtie2 --no-unal -p 16 -x INDEX -U INPUT --un-gz UNALIGNED\n~~~\n\n默认种子`-N 0`不代表整条read零错配。所有层可搜索到多个匹配；Bowtie2选择代表主比对，MAPQ反映匹配可区分性。未借用VEGF的local/-k10、UMI或DESeq2分析策略，VEGF在本研究只提供rRNA纳入标准。'+link(ARCHIVE / 'workflow/scripts/cascade_core.py', '实际级联与SAM处理函数')+'；'+link(READS / 'script/process-reads.py', '本次完整读段处理入口')+'。\n\n### 5.3 比对结果如何进入RT-stop\n\n跳过SAM flag 4/256/2048（未比对、次级、补充），主统计要求MAPQ≥30，不再要求无XS。无XS的unique和无XS且NM=0的perfect_unique诊断通道也保留；它们不取代MAPQ30主通道。日志aligned >1 times不等同于最终被统计；有次优匹配且仍通过MAPQ30的主比对可参与主统计。\n\nSAM POS转为0-based start；end按CIGAR消耗参考的M/D/N/=/X跨度计算。RT-stop采用正链`start−1`、负链`end+1`。负位置丢弃；短参考末端之外的非负位点保留在富集计数，但不能当作真实序列碱基投射，另列未投射原因。\n')
    stage_names = ['DV', 'ZV', 'HCV_JFH1', 'repeat', 'retroviral', 'trna', 'genome']
    pieces.append(table([{'层级': branch, '8run总输入记录': sum(int(row['input_reads']) for row in accounting if row['stage'] == branch),
                         '比对一次': sum(int(row['aligned_once_reads']) for row in accounting if row['stage'] == branch),
                         '多匹配日志记录': sum(int(row['aligned_multiple_reads']) for row in accounting if row['stage'] == branch),
                         'MAPQ30有效RT-stop': sum(int(row['mapq30_rtstops_before_mask']) for row in accounting if row['stage'] == branch),
                         '未比对': sum(int(row['unaligned_reads']) for row in accounting if row['stage'] == branch)} for branch in stage_names]))
    pieces.append('\n'+link(READS / 'result/cascade-accounting.tsv', '逐run逐层计数')+'。每层验证input=unaligned+aligned_once+aligned_multiple，且前层unaligned=后层input；genome mask前后计数一致。\n')
    pieces.append('## 6. 软件如何定量、筛选富集和归属RNA\n\n### 6.1 RT-stop位点计数与富集\n\nRepeatRNA、tRNA和genome三个分支都进入统计。每细胞、每条件的两个run，按同参考/链/位点要求各自≥1，保留后相加（both_ge1）。未在两个run共同出现的Input或Enriched位点在该条件计为0。RepeatRNA/tRNA按各自分支、细胞、条件的两链总数作为RPM分母；genome按链分别归一化。\n\n~~~text\nRPM = round(位点合并计数 / 对应分母 × 1,000,000, 2)\nlog2FC = round(log2((RPM_enriched + 0.001) / (RPM_input + 0.001)), 2)\n富集条件：log2FC > 1\n~~~\n\n先舍入RPM再计算和舍入log2FC；严格大于1。没有额外FDR、TPM或read数门槛；零Input位点的倍数由伪计数参与定义。H9和HeLa分别计算后取RNA候选并集。'+link(CALLS / 'result/normalization-denominators.tsv', '实际RPM分母')+'；'+link(CALLS / 'result/all-rtstop-sites.tsv', '全部位点计数、RPM和log2FC')+'；'+link(CALLS / 'result/enriched-source-sites.tsv', '富集源位点')+'。\n\n### 6.2 独立参考RT-stop投射到GRCh38\n\nRepeatRNA/tRNA使用源URS在RNAcentral28同release的BED12位置。仅当外显子块合法、外显子长度和等于FASTA参考长度，才可按转录本碱基偏移逐块换算；负链沿反方向走外显子，再与read相对链合成基因组链。所有不同候选位置保留，标记`projection_locus_count`及`shared_alternative_locus`。参考外位点或没有长度兼容位置的源信号单独保存，不补造坐标。genome富集位点直接使用比对坐标。\n\n这是RNAcentral提供的转录本坐标关系，长度兼容用于确认可直接换算，不额外声称经过新的全基因组序列重比对；多位置共享源信号，不能视为独立定位到每个拷贝。'+link(REF / 'result/reference-loci.tsv', '逐参考投射依据')+'；'+link(CALLS / 'result/projected-enriched-sites.tsv', '实际投射坐标')+'。\n\n### 6.3 同链外显子overlap与三分支整合\n\n将每个富集RT-stop作为1 nt BED位点，与严格12列注释执行 `bedtools intersect -wa -wb -split`，随后保留同链或注释链`.`的匹配，至少1 nt外显子重叠。保留所有合格目标；不要求目标ID等于源参考ID，也不以旧结果ID是否存在为条件。研究范围和rRNA标准已在注释准备时固定。\n\n同一投射记录×目标实体去重；实体键为`primary_rna_id + chromosome:start-end(strand)`，全部BED0半开坐标。各分支/细胞支持列按不同基因组位点去重；同一参考位点经多个参考重投射到同一位置不会重复累加。另保留源位点数和多位置共享数。H9_sites/HeLa_sites表示不同富集位点数，不是read数。\n\n多个重叠注释和多个候选位置可共享富集证据；稳定ID数是注释候选数，不能当作read能够独立区分的RNA分子数。最终每行都有实际注释坐标；未投射或没有同链外显子重叠的证据在单独表中，不用NA占位、不混入主RNA数量。'+link(CALLS / 'result/annotation-evidence.tsv', '逐条overlap证据')+'；'+link(CALLS / 'script/identify-rna.py', '完整定量和归属代码')+'。\n')
    pieces.append('## 7. 最终鉴定结果与RNA类型分布\n\n本次获得 **'+format(state['stable_ids'], ',')+'个稳定RNA ID、'+format(state['coordinate_entities'], ',')+'个ID–坐标实体**。稳定ID按目标注释URS去重，实体按URS＋具体坐标＋链去重。'+link(CALLS / 'result/rna-stable-ids.tsv', '稳定ID表')+'；'+link(CALLS / 'result/rna-coordinate-entities.tsv', '具体坐标实体表')+'。\n')
    pieces.append(table([{'RNA类型': row['rna_type'], '稳定ID': row['stable_ids'], '坐标实体': row['coordinate_entities'],
                         'H9 ID': row['H9_stable_ids'], 'HeLa ID': row['HeLa_stable_ids'],
                         'Repeat支持ID': row['repeat_supported_ids'], 'tRNA分支支持ID': row['trna_supported_ids'],
                         'genome支持ID': row['genome_supported_ids']} for row in counts]))
    pieces.append('\n不同细胞/分支可共同支持同一ID，各支持列不能直接相加。\n\n!['+'RNA类型数量分布'+']('+quote(os.path.relpath(COMPARE / 'figure/rna-type-counts.png', ROOT), safe='/')+')\n\n'+link(COMPARE / 'figure/rna-type-counts.pdf', 'PDF图')+'；'+link(CALLS / 'result/rna-type-counts.tsv', '类型数量原表')+'。\n\n### 7.1 rRNA参考层证据\n\n下表同时列20条参考的富集源位点、归属位点和overlap目标数量。参考层检出多少条与注释层获得多少ID/实体分开报告。某条rRNA来源信号可与其它允许类型的注释重叠，最终类型由目标注释给出。\n')
    pieces.append(table([{'基因': row['gene_name'], '参考ID': row['primary_rna_id'],
                         '富集源位点': outcomes[row['primary_rna_id']]['enriched_source_sites'],
                         '归属源位点': outcomes[row['primary_rna_id']]['assigned_source_sites'],
                         'overlap目标ID/实体': outcomes[row['primary_rna_id']]['overlap_target_ids']+'/'+outcomes[row['primary_rna_id']]['overlap_target_entities'],
                         '目标类型': outcomes[row['primary_rna_id']]['overlap_target_types']} for row in canonical]))
    pieces.append('\n'+link(CALLS / 'result/reference-identification-outcomes.tsv', '全部参考的逐条富集与归属结果')+'。\n\n### 7.2 所有富集源位点的去向\n')
    labels = {'annotated_candidate': '进入RNA候选', 'not_projectable': '不能投射', 'no_same_strand_exon_overlap': '无同链外显子重叠'}
    pieces.append(table([{'状态': labels[key], '源位点数': value} for key, value in state['source_site_assignment'].items()]))
    pieces.append('\n'+str(state['enriched_source_sites'])+'个富集源位点产生'+str(state['projected_locus_rows'])+'条候选位置记录；源位点与投射行不能混为计数单位。'+link(CALLS / 'result/source-site-assignment.tsv', '全部状态')+'；'+link(CALLS / 'result/unassigned-source-evidence.tsv', '未归属证据：含原始计数、RPM、log2FC与原因')+'。\n')
    pieces.append('## 8. 鉴定完成后与原文及归档结果逐项比较\n\n鉴定冻结时间：`'+state['frozen_utc']+'`；比较开始时间：`'+comparison['started_utc']+'`。比较程序要求鉴定与独立验证PASS并验证输出SHA-256后才读取历史表。原文/前人留下的589是ID–坐标记录数，稳定ID为524；归档genome569对应503个稳定ID。本次不以接近这两个数量为目标。\n')
    pieces.append(table([{'版本': {'predecessor589': '前人原始结果', 'archivedGenome569': '归档未重建genome', 'current': '本次重建鉴定'}[row['version']],
                         '稳定ID': row['stable_ids'], '坐标实体': row['coordinate_entities'], '文件': link(row['source'], 'TSV')} for row in versions]))
    pieces.append('\n### 8.1 每种RNA类型的数量比较\n\n每格为稳定ID / 坐标实体。历史类型标签保留原样；不为了比较改写原始结果。特别是MT-RNR1在旧表标为ncRNA，新注释按canonical rRNA标准记为rRNA，类型迁移另表记录。前人按生物身份包含MT-RNR1/12S与MT-RNR2/16S两条rRNA，不能把旧rRNA标签的1条误写为只检出一个rRNA生物身份。\n')
    kinds = sorted({row['rna_type'] for row in differences})
    pieces.append(table([{'RNA类型': kind, **{label: next(row['baseline_ids']+'/'+row['baseline_entities'] for row in differences if row['baseline'] == source and row['rna_type'] == kind)
                         for source, label in [('predecessor589', '前人原始'), ('archivedGenome569', '归档genome')]},
                         '本次': next(row['current_ids']+'/'+row['current_entities'] for row in differences if row['rna_type'] == kind)} for kind in kinds]))
    pieces.append('\n相较前人原始结果，ID增加主要集中在ncRNA（1→205）、snRNA（17→169）、SRP_RNA（5→56）和tRNA（154→191）。snoRNA稳定ID由289降至234，坐标实体却由289增至299，因此行数增加不等于不同RNA种类增加。rRNA按原类型标签为1→8个ID、1→38个实体；考虑旧ncRNA标签下的MT-RNR1，按rRNA生物身份则是2→8个ID。\n')
    pieces.append('\n'+link(COMPARE / 'result/rna-type-comparison.tsv', '逐类型共享、新增和缺少ID')+'；'+link(COMPARE / 'result/predecessor589.type-transitions.tsv', '原文到本次的类型迁移')+'。\n\n### 8.2 ID与坐标变化\n')
    pieces.append(table([{'基线': row['baseline'], '单位': row['unit'], '基线数量': row['before'], '本次数量': row['after'],
                         '共享': row['shared'], '新增': row['gained'], '缺少': row['lost']} for row in read(COMPARE / 'result/result-set-changes.tsv')]))
    pieces.append('\n精确实体共享要求ID及坐标字符串完全一致。旧注释部分起点采用1-based写法，新注释为BED0，此外还有数据库边界更新；精确实体不共享不能直接解释为RNA生物学消失。另给同ID、同染色体、同链且至少1 nt区间重叠的对应，保留原坐标、不静默修正一位差异。对应可以多对多，匹配对数不当作RNA数。\n')
    pieces.append(table([{'基线': row['baseline'], '基线有区间对应实体': row['baseline_entities_with_same_ID_interval_overlap'],
                         '本次有区间对应实体': row['current_entities_with_same_ID_interval_overlap'], '对应对数': row['overlap_pairs']}
                        for row in read(COMPARE / 'result/interval-overlap-comparison.tsv')]))
    pieces.append('\n'+link(COMPARE / 'result/result-set-details.tsv', '每个ID和精确实体的差异清单')+'；'+link(COMPARE / 'result/interval-overlap-comparison.tsv', '跨注释边界区间对应')+'。差异同时包含参考范围/序列竞争、基因组后级输入变化、RNAcentral注释版本及本次研究范围/rRNA标准的作用；不将总差异归因于单一机制。\n')
    pieces.append('### 8.3 前人原始结果各RNA类型的召回率\n\n以**前人原始结果**为分母，按其原始RNA类型分组；每个旧ID或旧坐标实体只计一次。稳定ID召回率＝本次仍检出的旧ID数÷该类旧ID总数；主召回率允许类型标签变化，另列“同类型ID召回”要求新旧类型也相同。比如旧ncRNA中的MT-RNR1本次归为rRNA，应计为ID召回，同时不计为同类型召回。YRNA与Y_RNA不合并标签。\n\n坐标实体召回要求**同ID、同染色体、同链且区间至少重叠1 nt**，按被覆盖的旧实体数计算，多个新实体匹配同一个旧实体只计一次。采用原表坐标数字做区间比较，不人为平移坐标；该指标允许注释边界更新，不代表精确边界或外显子结构完全一致。精确ID＋坐标相同的召回另列在TSV中。所有百分比均为微观计数之比，总计不是逐类型百分比的平均值；旧分母为0时显示“无基线”，不填写0%。\n')
    recalls = [row for row in read(COMPARE / 'result/historical-type-recall.tsv') if row['baseline'] == 'predecessor589']
    def recalled(row, flag, denominator):
        percentage = format(float(row[flag+'_percent']), '.2f') if int(row[denominator]) else ''
        return (row[flag]+'/'+row[denominator]+'（'+percentage+'%）') if int(row[denominator]) else '无基线'
    pieces.append(table([{'前人RNA类型': '总计' if row['baseline_rna_type'] == 'ALL' else row['baseline_rna_type'],
                         '稳定ID召回': recalled(row, 'id_recalled', 'baseline_ids'),
                         '同类型ID召回': recalled(row, 'id_recalled_same_type', 'baseline_ids'),
                         '坐标实体overlap召回': recalled(row, 'entity_overlap_recalled', 'baseline_entities')}
                        for row in recalls]))
    pieces.append('\n'+link(COMPARE / 'result/historical-type-recall.tsv', '逐类型召回率完整表（含归档对照、精确实体及同类型实体召回）')+'；'+link(COMPARE / 'result/historical-type-recall-details.tsv', '逐个旧实体的召回状态、类型迁移和新坐标对应')+'。这些是相对于历史结果集合的复现召回率，不是以实验真阳性集衡量的生物学灵敏度。\n')
    pieces.append('## 9. 全流程输入输出与人工核对\n')
    steps = [('研究配置', ROOT / 'main/config/analysis.json', REF / 'result/policy-source-manifest.tsv'),
             ('官方数据库校验', RAW / 'homo_sapiens.fasta.gz', REF / 'result/database-source-manifest.tsv'),
             ('rRNA纳入', VEGF / 'main/02-build/data/reference/curated/transcripts.tsv', REF / 'result/canonical-rRNA.tsv'),
             ('RepeatRNA参考', RAW / 'homo_sapiens.fasta.gz', REF / 'data/repeat.fa'),
             ('tRNA参考', RAW / 'gtrnadb.tsv', REF / 'data/trna.fa'),
             ('统一注释', RAW / 'homo_sapiens.GRCh38.bed.gz', REF / 'data/annotation.bed'),
             ('索引', REF / 'data/repeat.fa', REF / 'result/index-manifest.tsv'),
             ('原始FASTQ预处理', PROJECT / 'rawdata/GSE136967', READS / 'result/preprocessing-counts.tsv'),
             ('七层比对', READS / 'data/preprocess', READS / 'result/cascade-accounting.tsv'),
             ('三分支位点计数', READS / 'data/mapping', CALLS / 'result/all-rtstop-sites.tsv'),
             ('RPM分母', READS / 'data/mapping', CALLS / 'result/normalization-denominators.tsv'),
             ('富集位点', CALLS / 'result/all-rtstop-sites.tsv', CALLS / 'result/enriched-source-sites.tsv'),
             ('坐标投射', REF / 'result/reference-loci.tsv', CALLS / 'result/projected-enriched-sites.tsv'),
             ('同链外显子相交', REF / 'data/annotation.bed', CALLS / 'result/annotation-evidence.tsv'),
             ('ID–坐标实体整合', CALLS / 'result/annotation-evidence.tsv', CALLS / 'result/rna-coordinate-entities.tsv'),
             ('稳定ID统计', CALLS / 'result/rna-coordinate-entities.tsv', CALLS / 'result/rna-stable-ids.tsv'),
             ('未归属证据', CALLS / 'result/enriched-source-sites.tsv', CALLS / 'result/unassigned-source-evidence.tsv'),
             ('独立科学核验', CALLS / 'result/rna-coordinate-entities.tsv', CALLS / 'result/validation.json'),
             ('鉴定冻结', CALLS / 'result/validation.json', CALLS / 'result/identification-complete.json'),
             ('官方参考逐类型比较', REF / 'result/official-annotation-type-counts.tsv', COMPARE / 'result/official-reference-type-comparison.tsv'),
             ('原文比较', ARCHIVE / 'resources/validation/historical-final-589.tsv', COMPARE / 'result/rna-type-comparison.tsv')]
    pieces.append(table([{'步骤': name, '输入': link(source), '输出': link(target)} for name, source, target in steps]))
    pieces.append('## 10. 复运行方式与验收证据\n\n使用既有Conda `glycorna` 环境，从GlycoRNA_pipeline根目录运行：\n\n~~~bash\n/mnt/raid/wutian/.conda/envs/glycorna/bin/python \\\n  tmp/6.1sol-21-Cell-GSE136967/main/src/run-analysis.py\n~~~\n\n'+link(ROOT / 'main/src/run-analysis.py', '完整入口')+'依次检查/构建参考、处理原始数据、鉴定、独立验证、冻结结果，再执行比较和生成本文。已完成阶段仅在输入、配置和输出哈希一致时复用；不一致会报错，不静默接受旧结果。'+link(ROOT / 'main/config/software-versions.json', '软件版本')+'；'+link(ROOT / 'main/config/environment-explicit.txt', 'Conda环境锁定清单')+'。\n\n独立验证包括源文件/策略/索引哈希、两套FASTA与官方序列及索引roundtrip、严格研究范围与rRNA20集合、原始预处理哈希、56层输入输出守恒、全部位点both_ge1/RPM/舍入/log2FC重算、从原BED12逐碱基展开的投射验证、全部同链外显子overlap对重算，以及具体坐标/支持去重/未归属位点守恒。\n\n'+link(REF / 'result/validation.json', '参考验收')+'；'+link(CALLS / 'result/validation.json', '完整科学验收')+'；'+link(COMPARE / 'result/comparison-complete.json', '比较顺序与冻结哈希')+'；'+link(COMPARE / 'result/deliverable-audit.json', '交付审计')+'。本文记录完整主线，操作日志单独见 '+link(ROOT / 'docs/PROCESS.md', 'PROCESS.md')+'。\n')
    (ROOT / 'README.md').write_text('\n'.join(pieces))
    for stage, text in [(REF, '数据库筛选、独立多记录FASTA与统一范围注释构建'), (READS, '原始FASTQ预处理与七层级联比对'),
                        (CALLS, '三分支RT-stop定量、坐标投射、同链外显子相交与RNA鉴定'), (COMPARE, '鉴定冻结后的官方参考、原文和归档结果比较')]:
        (stage / 'README.md').write_text('# '+text+'\n\n本阶段的完整方法、结果及输入输出见[主线说明](../../README.md)。\n\n执行代码在script/，可重建中间文件在data/，表格及验收记录在result/，图形在figure/。\n')


if __name__ == '__main__':
    main()
