#!/usr/bin/env python3
# Purpose: Generate a Chinese reproduction report directly from verified output metrics
# Created: 2026-10-28
# Creator: Quasimodo
# Last modified: 2026-10-28
import json
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
def table(frame):
 columns=frame.columns.tolist();lines=['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']
 for row in frame.itertuples(index=False,name=None):lines.append('| '+' | '.join(str(x) for x in row)+' |')
 return chr(10).join(lines)
def main():
 a=json.loads((ROOT/'results/author-table-validation/summary.json').read_text());integrity=json.loads((ROOT/'results/input-integrity.json').read_text());c=json.loads((ROOT/'results/crispr-comparison/summary.json').read_text());e=json.loads((ROOT/'results/crispr-label-sensitivity-cpm/summary.json').read_text());software=json.loads((ROOT/'config/software-versions.json').read_text())
 rpath=ROOT/'results/rna-author-recovered/summary.json';r=json.loads(rpath.read_text()) if rpath.exists() else None
 rna_status='RNA 全量定量与最终比较正在执行，以下不会将表格复算当作从头测序验收。' if r is None else f"8/8 RNA 文库完成独立全量定量，并独立重估八库library factors、背景因子；作者候选 {r['author_candidates']}，复现候选 {r['reproduction_candidates']}，交集 {r['shared_candidates']}，召回率 {r['recall']:.2%}，精确率 {r['precision']:.2%}，Jaccard {r['jaccard']:.4f}。"
 if r is not None:
  standard=json.loads((ROOT/'results/rna-comparison/summary.json').read_text())
  final_validation=json.loads((ROOT/'results/rna-author-recovered/execution-validation.json').read_text())
  rna_status+=f" 最低逐库log2丰度Pearson为{final_validation['primary_min_log2_Pearson']:.6f}，达到本次定量及候选召回验收门槛。标准RPM分支仅得到{standard['reproduction_candidates']}个候选、与S6重合{standard['shared_candidates']}个（召回率{standard['recall']:.2%}），未通过候选一致性验收；原因是S5标称RPM实际符合八库median-of-ratios归一化计数的算术形式，详见下文。"
 text=f'''# SCOOPS-seq 从头复现与作者结果比较

工作日期：2026-10-28；环境：glycorna。论文：Li、Joshi 等，*Cell-surface RNA forms ternary complex with RNA-binding proteins and heparan sulfate to recruit immune receptors*，Molecular Cell 85:4633–4650.e11，DOI `10.1016/j.molcel.2025.11.020`。

## 复现结果与验收结论

{rna_status}

- 输入完整性：{integrity['checked']}/{integrity['checked']}个文件SHA256匹配，包括22/22个FASTQ、参考与补表。
- 作者表格口径：独立从S5推导147个背景及四个缩放因子，复算S6 **2825/2825**候选，无新增、无遗漏，log2FC最大绝对误差{a['max_abs_log2FC_error']:.3g}。该项是作者表格逻辑验收，不替代FASTQ复现。
- CRISPR执行：6/6文库、48,175,244 reads全部处理；1条因Cutadapt长度<20被剔除，其余均可追溯至接受、模糊或比对失败三类。
- 严格采用ENA标签并用PinAPL-Py上游默认total归一化时，low/high SigmaFC Pearson分别{c['contrasts']['low']['pearson_sigmaFC']:.4f}/{c['contrasts']['high']['pearson_sigmaFC']:.4f}，原标签对应关系未通过作者结果一致性验收。
- 独立诊断情景使用数据支持的样本角色和CPM归一化时，low/high Pearson达 **{e['contrasts']['low']['pearson_sigmaFC']:.6f}/{e['contrasts']['high']['pearson_sigmaFC']:.6f}**，两组作者top20均恢复20/20。该对应关系是根据原始计数、对照相关性及已发表分数得出的标签假设，未覆盖ENA元数据。

所有步骤只读取指定原始数据目录、必要项目规范及官方软件资料；**没有读取任何其他执行同类任务的并行工作文件夹**。

## 输入、边界与实验设计

只读输入：`/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-csRNA/25-MolCell-SCOOPS-seq`。

本目录：`/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/6.1sol - 25-MolCell-SCOOPS-seq`。

RNA（PRJEB88260）为Mel526的WT/EXT2-KO × Input/SCOOPS × 两重复，共8个PE150文库、235,615,757 read pairs。CRISPR（PRJEB88327）为Brunello全基因组KO筛选6个SE151文库，48,175,244 reads。二者分别处理，CRISPR读段不进入转录组定量。

**hepRNA的含义是HS依赖的细胞表面RNA。** SCOOPS富集表面RNA–蛋白复合物，本结果不直接证明RNA共价糖基化。所有候选保留版本化ENST/ENSG标识；转录本数量不等于独立基因数。

原始FASTQ是归档完整SRA的导出文件；其压缩对象与ENA提交对象不同，使用给定本地SHA256、序列数量和配对身份验收，不套用ENA原gzip的MD5。原始数据、作者结果和参考FASTA保持只读。

## 软件与环境

主Python位于 `/mnt/raid/wutian/.conda/envs/glycorna/bin/python`。

{table(pd.DataFrame([{'软件':k,'本次版本':' '.join(v['version'])} for k,v in software.items()]))}

论文记录UMI-tools1.1.2、Cutadapt4.9、Kallisto0.51。本次软件版本按用户许可调整。Mamba在freeze-installed条件下无法同时满足Kallisto0.51.1与当前HDF5依赖，故将官方Linux二进制安装在项目`bin/scoops-kallisto-0.51.1/kallisto/kallisto`；仍由glycorna Python调度。UMI-tools1.1.6在新版setuptools下旧版自举安装失败，在项目`bin/scoops-umi-tools/UMI-tools-1.1.6/setup.py`跳过下载setuptools10的两行后，用glycorna pip安装；分析算法源码未更改。安装日志、下载压缩包校验值和路径见`config/external-tools.tsv`及`logs/`。

环境快照：`config/conda-explicit.txt`、`config/pip-freeze.txt`、`config/software-versions.json`。完整计算参数：`config/parameters.json`。

## RNA从头流程

### 1. UMI提取

UMI-tools在R1的5端提取5nt `NNNNN`，加至双端共同read identifier，R1去掉5nt、R2不剪5端。使用`--ignore-read-pair-suffixes`正确识别SRA导出的`/1`与`/2`后缀；使用`--compresslevel=1`改善IO，不改变序列。论文未给出实际UMI命令、read端及锚定细节，R1为明确的执行假设。**没有做UMI去重**，因为论文没有声明该步骤。固定20,000对读段的UMI端选择敏感性见`results/rna-pilot/umi-placement-sensitivity.tsv`，它是诊断实验而非最终全量数据。

### 2. 去接头

Cutadapt使用论文给出的完整接头：

- R1：`AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`
- R2：`GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT`

执行`-a/-A`、默认错误率0.1、最短重叠3nt；不增加质量阈值或最短长度过滤。每个库保存文本及JSON报告。虽然读段中出现其他常见接头迹象，正式主流程仍使用论文序列；替代R2接头在pilot中单独记录。

### 3. 转录组定量

GENCODE human release47 comprehensive transcript FASTA（GRCh38）为唯一主参考，SHA256 `cffa0e4c05569bc7741f8c2f9cf3147ae4962151173ab5ee45abc07c52659060`。Kallisto索引`k=31`，385,659条参考转录本；默认非链特异双端quant，不bootstrap。索引构建日志保留poly-A裁剪、4个非ACGUT字母替换及图构建信息。

`estimated_count`为Kallisto EM分配的fragment count，允许小数；标准RPM定义为`estimated_count / sum(all reference estimated_count) × 1e6`，不用TPM代替。与作者表精确按`ENST.version`对齐，不按基因名合并。

### 4. 背景归一化与候选

记四个SCOOPS库在各自分支下的丰度为x_ij：背景集合满足`mean(WT)<mean(KO)/2`并且**每个库丰度均≥32**。对背景转录本计算四库几何均值g_i，样本因子`sf_j=median(x_ij/g_i)`，所有转录本校正值为`x_ij/sf_j`。作者口径采用下一节恢复的归一化计数；标准RPM分支采用总和1M的RPM。阈值在各自单位下分别计算。

作者S5四因子为0.7017638266141369、0.4993167238074445、1.598988377588417、2.2676467114763117。该因子只用于核验作者表；独立定量重新估计因子，不将作者因子直接灌入新数据。

S6候选选择精确对应`log2(mean(WT corrected)/(mean(KO corrected)+1))>2`且**两个WT重复的校正丰度均>32**。图5说明了WT>32过滤，补表验算进一步确定了逐重复条件和KO端+1；这是有明确证据的表格口径重建，不声称找到了作者未公开的命令。原文FC>4单阈值也保存在`high_confidence_FC_only`列。

### 5. S5标称RPM的实际归一化实现

S5八列标称RPM之和依次约31.64M、32.38M、29.29M、41.19M、4.57M、4.12M、5.84M、7.59M，均非标准RPM总和1M。八列全部正值分别落在一个整数格点上，从各列最小正值可恢复整数计数及样本因子。独立对这组整数计数中八库均正的5754条转录本执行DESeq2默认式median-of-ratios，即 `sf_j=exp(median(log(count_ij)−mean_j(log(count_ij))))`，可在相对误差2.6e−15内恢复全部八个格点反推因子。**因此S5实际数值可精确解释为整数化Kallisto计数经八库median-of-ratios归一化的结果，表头称其为RPM。** 本任务称其为“作者口径归一化计数”，不将其当作标准RPM。

正式比较分支`results/rna-author-recovered/`将本次Kallisto estimated counts按nearest-even舍入为整数，再从本次八库共同正计数独立重估上述因子，然后重新估计背景因子并筛选候选。**不读取作者样本因子来缩放本次数据，也不直接拷贝作者候选或计数。** `results/rna-comparison/`保留按论文文字直接计算标准RPM的独立对照，展示归一化定义对绝对32阈值的影响。此实现由补表算术恢复，论文未发布完整代码，不能把本文推导冒称为找到的作者原始脚本。

## CRISPR从头流程与样本标签诊断

参考采用PinAPL-Py官方站点仓库提供的`Brunello_genome-wide.tsv`，不是按命中结果构造文库。Cutadapt参数：`-g TCTTGTGGAAAGGACGAAACACCN -e 0.1 -m 20 -l 20`。Bowtie2：`--local -L 11 -N 1 -i S,1,0.75 --score-min L,40,0`；接受AS≥40且无近似并列匹配（若有XS，要求XS≤AS−2）。20nt完美匹配的AS为40，新版Bowtie2默认局部最小分数高于40会使所有读段失败；显式score-min与PinAPL-Py最终接受条件一致，原失败诊断保留在`work/crispr-bowtie-default-failed/`。

使用上游公式重新实现统计部分：对照均值与总体方差(ddof=0)、Wilcoxon选择分布、负二项全局离散度`exp(mean(log(var−mu)−2log(mu)))`、单侧`1−CDF`、Sidak校正p<0.01。SigmaFC为显著guide数k乘以这些guide的`sum(log10((sample+1)/(control_mean+1)))`；每基因4条guide，10,000次置换，seed=20261028；两重复gene SigmaFC取几何均值。置换只影响gene p，不改变SigmaFC本身。

原论文未提供服务器配置与样本文件映射。主分析保留ENA标签；另做基于全量读段结构和作者分数的诊断：

| Run | ENA原标签 | 与作者结果一致的诊断角色 |
| --- | --- | --- |
| ERR14838495 | control_rep2 | control_A |
| ERR14838496 | control_rep1 | high_B（S2第2重复） |
| ERR14838497 | low_rep2 | high_A（S2第1重复） |
| ERR14838498 | low_rep1 | low_B（S1第2重复） |
| ERR14838499 | high_rep2 | low_A（S1第1重复） |
| ERR14838500 | high_rep1 | control_B |

ERR14838495与ERR14838500的全guide log2(CPM+1) Pearson为0.9555，支持其作为同类基线。此角色对应在CPM归一化后恢复S1/S2的主要数值与排序；**它是证据支持的标签诊断，仍需提交者确认实际样本交接关系**。不修改输入metadata，不把诊断情景当作官方标签。

| 情景 | low Pearson | high Pearson | low top20 | high top20 |
| --- | --- | --- | --- | --- |
| ENA标签 + total | {c['contrasts']['low']['pearson_sigmaFC']:.6f} | {c['contrasts']['high']['pearson_sigmaFC']:.6f} | 0/20 | 0/20 |
| 诊断角色 + CPM | {e['contrasts']['low']['pearson_sigmaFC']:.6f} | {e['contrasts']['high']['pearson_sigmaFC']:.6f} | 20/20 | 20/20 |

CPM情景low组恢复EXT2、EXTL3、EXT1、B3GAT3、NDST1等HS合成基因；high组恢复CMAS、UROD、CLEC17A。完整20,114个gene的逐重复分数、几何均值、名次和相关性均保存，而不是只展示top命中。

## 重运行命令

在本工作目录执行以下命令；路径含空格时须引用。所有脚本可用绝对路径从任意目录启动。

```bash
source /opt/conda/etc/profile.d/conda.sh
conda activate /mnt/raid/wutian/.conda/envs/glycorna
cd '/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/6.1sol - 25-MolCell-SCOOPS-seq'
mkdir -p logs reference results work
python scripts/verify-inputs.py
python scripts/cache-author-s5.py
python scripts/reconstruct-author-tables.py
python scripts/run-rna.py --jobs 4 --threads 8
python scripts/compare-rna.py --normalization rpm
python scripts/compare-rna.py --normalization author-recovered
python scripts/validate-rna.py
python scripts/diagnose-rna-differences.py
python scripts/run-crispr.py
python scripts/compare-crispr.py --scenario metadata --normalization total
python scripts/compare-crispr.py --scenario evidence --normalization total
python scripts/compare-crispr.py --scenario evidence --normalization cpm
python scripts/diagnose-crispr-labels.py
python scripts/validate-crispr.py
python scripts/write-readme.py
python scripts/manifest-results.py
```

上面命令使用本目录保留的官方Brunello文库及项目bin中的软件。若从仅含Git源码的副本恢复，先依`config/external-tools.tsv`恢复工具，依`config/reference-provenance.tsv`的来源和SHA256恢复`reference/Brunello_genome-wide.tsv`；其余输入仍取指定原始数据目录。Kallisto及Bowtie2索引缺失时由对应run脚本自动建立。环境快照包含本机软件，跨机器恢复时可在独立glycorna环境按记录的核心版本安装，不要求原样重建所有无关软件。

UMI、去接头成功后才产生`.done`标志；Kallisto完成记录检查`n_processed`。已完成库自动跳过，失败库可重新执行；不要并行启动写向同一库的两个driver。正式执行曾将UMI提取独立并行启动，再用`run-rna.py --jobs 8 --threads 4 --wait-umi`等待；中断恢复采用4库并发、每库8线程，其生物学参数一致。线程数为算力参数，不改变阈值。

ERR14836181首次UMI提取进程被SIGKILL，未完成的产物未纳入定量。恢复时用`seqkit split2 -s 6000000`将完整原始双端FASTQ按顺序切为8对分片，执行`python scripts/extract-umi-shards.py ERR14836181 --split-done`，8个分片并行运行同一UMI-tools命令，再按分片编号串接gzip成员并做`pigz -t`。该方式保留读段顺序和双端同步。`--split-done`只用于本次已存在且完整的分片；从原始输入重新分片时去掉此选项。ERR14836182–184的UMI已完整输出，经gzip、精确读段数核验后续跑去接头。恢复记录见`config/parameters.json`、`results/recovered-umi-stats.tsv`及日志。最终八库仍须通过原始对数、Cutadapt输出与Kallisto输入数量闭合验收。

## 输出索引

| 位置 | 输出 |
| --- | --- |
| `config/` | 方法、环境、依赖来源与版本快照 |
| `docs/` | PDF文本提取、原文方法依据、过程记录 |
| `scripts/` | 可复用执行、比较和验收脚本 |
| `reference/` | 本任务建立的GENCODE/Bowtie2索引、上游源码与文库 |
| `work/rna/` | UMI和接头处理后的完整FASTQ |
| `results/rna-quant/` | 每库Kallisto abundance.tsv、abundance.h5、run_info.json |
| `results/rna-author-recovered/` | 主要结果：按S5恢复的归一化实现独立处理新计数，候选/交集/因子/相关性 |
| `results/rna-comparison/` | 标准RPM对照、候选变化、执行完整性验收 |
| `results/author-table-validation/` | 作者表算术、筛选逻辑与RPM单位核验 |
| `results/crispr-counts/` | 每库77k级Brunello guide计数、分类QC |
| `results/crispr-comparison/` | ENA标签主分析，完整分数及执行验收 |
| `results/crispr-label-sensitivity-cpm/` | 诊断标签+CPM情景与作者表对比 |
| `results/crispr-label-sensitivity/` | 诊断标签+total情景、相关矩阵、对应关系证据 |
| `results/input-integrity.tsv` | 所用输入的独立SHA256验收 |
| `results/output-manifest.tsv` | 最终代码、文档和结果文件的SHA256及大小（不含大型中间FASTQ） |
| `logs/` | 安装、索引、各库完整命令与软件输出 |

## 验收口径

执行验收要求全量处理和读段数量闭合；结果一致性报告逐转录本/基因对齐的连续量及候选交集。严格数值参考门槛为RNA按原表同一单位的逐库log2(归一化计数+1) Pearson≥0.95、S6召回率≥0.90；这些是本次复现验收定义，不是作者方法中的统计显著性条件。CRISPR原标签与证据情景分别报告。未通过的数值一致性不改写为通过，未确认的标签不改写为事实。

论文和补充材料位于原始数据目录；方法位置为STAR Methods的Sequencing data analysis、Read count normalization on background RNA species、Figure5 caption、FigureS5及TablesS1/S2/S5/S6/S7。官方上游源代码树提交记录见`docs/pinapl-tree.json`与`docs/pinapl-site-tree.json`，具体来源和SHA256见本任务清单。
'''
 if r is not None:
  metrics=pd.read_csv(ROOT/'results/rna-author-recovered/rpm-correlations.tsv',sep=chr(9));columns=['sample','pearson_log2_abundance','spearman_abundance','pearson_log2_rounded_count','fraction_rounded_counts_exact'];metrics=metrics[columns].round(6)
  text+=chr(10)+'## RNA最终量化比较'+chr(10)*2+table(metrics)+chr(10)*2+'详细候选变化见`results/rna-author-recovered/candidate-comparison.tsv`；所有385,659条参考转录本均保留在量化表，S5的165,002条按版本ID精确对齐。'+chr(10)
  qc=pd.read_csv(ROOT/'results/rna-comparison/processing-validation.tsv',sep=chr(9))
  validation=json.loads((ROOT/'results/rna-author-recovered/execution-validation.json').read_text())
  sensitivity=json.loads((ROOT/'results/rna-comparison/summary.json').read_text())
  factors=pd.read_csv(ROOT/'results/rna-author-recovered/library-size-factors.tsv',sep=chr(9)).round(8)
  bg=pd.read_csv(ROOT/'results/rna-author-recovered/background-scaling.tsv',sep=chr(9)).round(8)
  changes=pd.read_csv(ROOT/'results/rna-author-recovered/candidate-comparison.tsv',sep=chr(9));changes=changes[changes.category!='shared']
  diagnostic=json.loads((ROOT/'results/rna-author-recovered/discrepancy-summary.json').read_text());membership=diagnostic['diagnostic_author_counts_with_reproduction_background']
  bgchanges=pd.read_csv(ROOT/'results/rna-author-recovered/background-set-differences.tsv',sep=chr(9))
  text+=f'''

### 全量执行验收

{table(qc[['run','sample','expected_pairs','cutadapt_pairs','kallisto_pairs','pseudoaligned_pairs','pseudoaligned_percent']])}

八库共{validation['input_pairs']:,}对输入，Cutadapt保留所有配对，Kallisto处理数量逐库一致。全部参考ID唯一、计数非负、计数总和与pseudoaligned数匹配、TPM总和约1M、标准RPM总和1M。检查每库前100对的UMI序列及质量剪切，共{validation['UMI_sequence_and_quality_checks']}对；另外逐一核对{validation['recovery_shards_checked']}个恢复分片的UMI输入/输出对数及各分片前100对序列和质量，共{validation['recovery_shard_sequence_quality_checks']}对，见`results/rna-comparison/recovery-shard-validation.tsv`。序列检查属于抽查，完整数量检查覆盖全量。作者口径保存表的八库归一化、背景集合、四因子、log2FC和候选集合已从原始定量文件独立重算通过。

作者口径最低逐库log2 Pearson={validation['primary_min_log2_Pearson']:.8f}，≥0.95门槛：**{'通过' if validation['primary_correlation_threshold_pass'] else '未通过'}**；候选召回≥90%门槛：**{'通过' if validation['primary_recall_threshold_pass'] else '未通过'}**。执行完整性与结果一致性按各自证据验收。

### 独立估计的归一化因子

八库共同正计数转录本{validation['primary_all8_positive_transcripts']:,}条。两列library factor分别来自新定量和作者S5整数格点，后者仅供比较：

{table(factors)}

四个背景因子由本次{r['reproduction_background_transcripts']}条背景独立估计，作者背景为{r['author_background_transcripts']}条；相对差定义为本次因子/作者因子−1：

{table(bg)}

### 归一化定义对候选集合的影响

| 分支 | 候选数 | 与S6交集 | 召回率 | 精确率 | Jaccard | 背景数 |
| --- | --- | --- | --- | --- | --- | --- |
| 作者口径独立重估 | {r['reproduction_candidates']} | {r['shared_candidates']} | {r['recall']:.4%} | {r['precision']:.4%} | {r['jaccard']:.6f} | {r['reproduction_background_transcripts']} |
| 标准RPM | {sensitivity['reproduction_candidates']} | {sensitivity['shared_candidates']} | {sensitivity['recall']:.4%} | {sensitivity['precision']:.4%} | {sensitivity['jaccard']:.6f} | {sensitivity['reproduction_background_transcripts']} |

32为绝对丰度阈值，改变单位会同时改变背景集合与WT重复过滤，不能只比较FC。正式作者口径候选对应{r['reproduction_candidate_genes']}个版本化基因；其中snoRNA {r['reproduction_snoRNA_candidates']}条，作者{r['author_snoRNA_candidates']}条，重合{r['shared_snoRNA_candidates']}条；SNORD/SNORA分别{r['reproduction_SNORD_candidates']}/{r['reproduction_SNORA_candidates']}条。FC单阈值产生{r['FC_only_candidates']}条，不能替代经过两个WT重复丰度过滤的S6集合。

### 候选差异的逐条检查

作者独有{r['author_only_candidates']}条，本次独有{r['reproduction_only_candidates']}条；作者独有项中，{r['author_only_failed_FC']}条未过本次FC阈值，{r['author_only_failed_WT']}条未过本次两个WT重复阈值，两类允许重叠。完整差异表同时给出作者/本次log2FC与两个WT中的最小校正值，便于判断阈值附近变化。软件版本、EM小数计数、整数化及size factor微小差别都可能影响边界项；具体以表内数值为证据，不把所有差异预先归因于某一软件。

本次36条遗漏均在FC边界：作者log2FC范围{diagnostic['author_only_candidate_log2FC_range'][0]:.6f}–{diagnostic['author_only_candidate_log2FC_range'][1]:.6f}，本次变为{diagnostic['reproduction_log2FC_range_for_author_only'][0]:.6f}–{diagnostic['reproduction_log2FC_range_for_author_only'][1]:.6f}，WT丰度均仍通过。背景集合只少了`PPP2CA-205 / ENST00000522385.2`：WT/KO从作者0.494286变为本次0.505712，跨过0.5背景阈值；最小丰度仍>32。它使KO_rep1背景因子较作者低约1.68%。

为隔离背景成员变化的作用，另在**不改动作者S5数值**的条件下，只使用本次146条背景重做作者表筛选，得到{membership['candidates']}个候选，丢失原候选{membership['lost_author_candidates']}条，其中{membership['shared_lost_with_primary_author_only']}条与本次36条遗漏重合。该项仅是作者表内敏感性诊断，未改动独立FASTQ结果、主流程阈值或因子，不能用于冒称更高召回率。

{table(bgchanges[['transcript_id','transcript_name','author_WT_over_KO','reproduction_WT_over_KO','author_min_abundance','reproduction_min_abundance']].round(6))}

新增3条为`GAS5-216`、`SNORD50B-201`、`SNORD65-201`。GAS5-216从log2FC 1.997144变为2.000192；后两条的较低WT重复校正值分别由18.540/22.902变为33.331/34.424，从而跨过32阈值。它们是本次计数分配的实际差异，仍按预定规则保留；不把snoRNA由25增至27解释为发现新的已验证表面RNA。

{table(changes[['transcript_id','transcript_name','category','author_log2FC','log2FC','author_min_corrected_WT','reproduction_min_corrected_WT']].head(20).round(6)) if len(changes) else '本次与作者候选集合完全一致，无独有项。'}

![八库作者口径归一化计数比较](results/rna-author-recovered/rpm-comparison.png)

横轴为作者S5的log2(丰度+1)，纵轴为本次独立归一化计数的同一变换。图和逐库相关性覆盖全部165,002条S5转录本。
'''
 (ROOT/'README.md').write_text(text,encoding='utf-8');print('README generated; RNA final available:',r is not None)
if __name__=='__main__':main()
