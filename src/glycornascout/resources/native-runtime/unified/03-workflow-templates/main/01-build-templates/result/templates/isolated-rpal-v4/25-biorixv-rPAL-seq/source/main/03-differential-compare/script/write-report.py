#!/usr/bin/env python3
# Purpose: Write the complete Chinese rPAL-seq reproduction report from verified outputs
# Created: 2026-10-23
# Creator: Quasimodo
# Last modified: 2026-10-26
import datetime
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
RESULT = ROOT / 'main/03-differential-compare/result'


def table(frame):
    def value(x):
        if isinstance(x, float):
            return f'{x:.6g}' if pd.notna(x) else 'NA'
        return str(x).replace('|', '/').replace('\n', '<br>')
    lines = ['| ' + ' | '.join(frame.columns) + ' |', '| ' + ' | '.join(['---'] * len(frame.columns)) + ' |']
    lines.extend('| ' + ' | '.join(value(x) for x in row) + ' |' for row in frame.itertuples(index=False, name=None))
    return '\n'.join(lines)


def main():
    summary = json.loads((RESULT / 'acceptance-summary.json').read_text())
    validation = json.loads((RESULT / 'final-validation.json').read_text())
    if validation['status'] != 'PASS':
        raise ValueError('Final validation has not passed')
    counts = pd.read_csv(RESULT / 'count-comparison.tsv', sep='\t')
    total_outliers = counts.loc[(counts.total_ratio - 1).abs() > .01,
                                ['library', 'species', 'paper_umi_total', 'reproduced_umi_total', 'total_ratio', 'pearson', 'log1p_pearson']]
    family = pd.read_csv(RESULT / 'family-comparison.tsv', sep='\t')
    variants = pd.read_csv(RESULT / 'variant-comparison.tsv', sep='\t')
    source = pd.read_csv(RESULT / 'source-data-comparison.tsv', sep='\t')
    internal = pd.read_csv(RESULT / 'paper-internal-family-consistency.tsv', sep='\t')
    qc = pd.read_csv(ROOT / 'main/02-align-quantify/result/library-qc.tsv', sep='\t')
    refs = pd.read_csv(ROOT / 'main/config/reference-manifest.tsv', sep='\t')
    software = pd.read_csv(ROOT / 'main/config/software-versions.tsv', sep='\t')
    raw_fam = family.loc[family['mode'] == 'raw-reanalysis']
    strict = raw_fam.loc[raw_fam.hit_class == 'strict', ['source_sheet', 'paper_hits', 'reproduced_hits', 'shared', 'precision', 'recall', 'jaccard']]
    directional = raw_fam.loc[raw_fam.hit_class == 'directional', ['source_sheet', 'paper_hits', 'reproduced_hits', 'shared', 'precision', 'recall', 'jaccard']]
    baseline_strict = family.loc[(family['mode'] == 'author-paper-reanalysis') & (family.hit_class == 'strict')]
    raw_variants = variants.loc[variants['mode'] == 'raw']
    count_rows = []
    for species, frame in counts.groupby('species'):
        count_rows.append(dict(species=species, libraries=len(frame), median_Pearson=frame.pearson.median(), minimum_Pearson=frame.pearson.min(), median_log1p_Pearson=frame.log1p_pearson.median(), minimum_UMI_ratio=frame.total_ratio.min(), maximum_UMI_ratio=frame.total_ratio.max(), median_exact_fraction=frame.exact_fraction_all.median(), median_exact_nonzero_fraction=frame.exact_fraction_nonzero.median(), median_TVD=frame.total_variation_distance.median()))
    source_lfc = source.loc[(source['mode'] == 'raw-reanalysis') & (source.metric == 'log2FoldChange_pI'), ['source_sheet', 'shared_tested', 'pearson', 'median_abs_error', 'paper_hits', 'reproduced_hits', 'shared', 'jaccard']]
    problematic = internal.loc[internal.jaccard < .999999, ['workbook', 'source_sheet', 'hit_class', 'source_data_tp_transcripts', 'source_data_tp_families', 'paper_hits', 'shared', 'jaccard']]
    clustering = pd.read_csv(RESULT / 'clustering-comparison.tsv', sep='\t')
    context = pd.read_csv(RESULT / 'sequence-context-comparison.tsv', sep='\t')
    context_summary = pd.DataFrame(json.loads((RESULT / 'raw-sequence-context/summary.json').read_text()))
    core = pd.read_csv(RESULT / 'human-cellular-core.tsv', sep='\t').head(15)
    ev = pd.read_csv(RESULT / 'extracellular-biotypes.tsv', sep='\t')
    dt = datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(timespec='seconds')
    optimized = json.loads((ROOT / 'main/02-align-quantify/result/em-optimization-verification.json').read_text())
    cached = json.loads((ROOT / 'main/02-align-quantify/result/cache-optimization-verification.json').read_text())
    streamed = json.loads((ROOT / 'main/02-align-quantify/result/streamed-sort-verification.json').read_text())
    diagnostic = json.loads((ROOT / 'main/02-align-quantify/result/VA3h-technical-run-diagnostic.json').read_text())
    recovery_discards = sum(line.startswith('RECOVERY discard')
                            for path in (ROOT / 'main/02-align-quantify/result').glob('*/commands.log')
                            for line in path.read_text().splitlines())
    var_columns = ['mode', 'super_group', 'test', 'paper_hits', 'reproduced_hits', 'shared', 'precision', 'recall', 'jaccard', 'logOR_pearson_shared', 'reproduced_U_fraction']
    text = f'''# GSE308686 rPAL-seq：624 个 FASTQ 的独立从头复现与验收

本工作区从全部原始 FASTQ 重新执行两轮 Cutadapt、ncRNA 转录组比对、UMI-aware EM、hard-assigned BAM、逐位点 pileup、DESeq2 富集和 limma 位点检验，并将每一层结果与 GEO processed、Source Data 1–2、Supplementary Tables 2–4 分别对照。报告生成时间：{dt}（Asia/Shanghai）。

## 1. 完成状态与主要验收结果

- **原始输入完成**：624/624 个 FASTQ 重新计算 SHA-256，通过归档完整性比对；实际总大小 {summary['input_integrity']['bytes']:,} bytes。
- **从头处理完成**：{summary['libraries']} 个 GEO library，合并 {summary['runs']} 个技术 run，处理 {summary['raw_reads']:,} reads；两轮过滤后保留 {summary['trimmed_reads']:,} reads；得到 {summary['umi_groups']:,} 个 UMI–sequence 分组。
- **内部守恒检查**：所有文库 fractional EM count 之和等于其可用 UMI–sequence 组数；所有 hard BAM 的记录数也等于该组数。没有把 run 当作生物学重复。
- **与 GEO 的计数比较**：文库层 Pearson 中位数 {summary['median_count_pearson']:.8f}，最低 {summary['minimum_count_pearson']:.8f}；整数 counts 总和比值范围 {summary['minimum_total_umi_ratio']:.8f}–{summary['maximum_total_umi_ratio']:.8f}。
- **统计验收分层**：严格 glycoRNA、directional glycoRNA、total-variant 和 SGID-share 分开计算；一致程度见第 6–8 节。表中的差异均保留具体条目，未以作者 count matrix 代替本次从头 counts。
- **集合精确一致程度**：本次 FASTQ 重算的严格 family 有 {int(strict.jaccard.eq(1).sum())}/{len(strict)} 个原表工作表对照完全相同；四类原始位点集合 Jaccard 范围为 {raw_variants.jaccard.min():.6f}–{raw_variants.jaccard.max():.6f}。公开 counts 的独立统计实现对照有 {int(baseline_strict.jaccard.eq(1).sum())}/{len(baseline_strict)} 个严格 family 工作表完全相同，且四类位点全部完全相同。工作表数包含两个补充表重复列出的 DiFi cellular，并非新增生物组。

本报告将“技术流程完成”和“与论文结果完全一致”分开验收。集合相同记为完全一致；Jaccard 给出量化重叠，不将近似结果写成逐项相同。

下文简写 `result/` 指 `main/03-differential-compare/result/`；文库级计数、EM 和 BAM 另存于 `main/02-align-quantify/result/`。

独立最终检查为 **{validation['status']}**（`result/final-validation.json`）：重新读取两轮 Cutadapt 连续性、fractional counts 之和、BAM 完整性/坐标排序及 BAI 记录数、244 份 pileup 完成状态与大小、23 组 DESeq2/mean offset、8 份位点检验、8 份 embedding 和 4 个序列上下文集合；对 {validation['hashed_outputs']:,} 个分析输出/代码文件记录 SHA-256，总计 {validation['hashed_bytes']:,} bytes，清单 `result/output-sha256.tsv`。持续变化的运行监控快照不纳入科学输出哈希，其排除名单记录在 `final-validation.json` 的 `manifest_exclusions`。此处 PASS 指完整流程与内部一致性通过，科学一致性由下列各层差异表单独说明。

## 2. 输入、版本与实验设计

原始数据只读路径：

```text
/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata/25 biorixv rPAL-seq
```

工作与输出路径：

```text
/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/6.1sol - 25 biorixv rPAL-seq
```

论文为 Ge 等 *Catch and release of sialoglycoRNAs enables sequencing-based profiling across cellular and extracellular material*，bioRxiv v2，2025-10-05，DOI `10.1101/2025.10.04.680438`，PMC `PMC12622023`。本次使用 `GSE308686` / `SRP624273`，不混入后续修订版 `GSE313898` 的新增数据。正文依据本地 PDF 提取，见 `main/01-preprocess/data/paper.txt`（计算方法约位于原文 Methods）。作者代码和参考取自原始资料中附带的 FlynnLab/rPAL-seq，commit `05c7163d947b0d46336adc27ccdcb60dfcdb8b72`（2026-08-20）。该代码晚于预印本，因此对论文明确规定的参数优先按论文核对，差异逐项说明。

244 个 library = 13 个人细胞系标准组 153 + HeLa/AML3 低输入 16 + EMT6 12 + MDCK cellular 9 + DiFi/MDCK 的 sEV、exomere、supermere 54。DiFi 标准组与犬源组为 3 个生物学重复，其他标准人细胞系及 EMT6 为 4 个重复。Input/IP/Control 为实验条件；同一 library 的 2 或 4 个 SRR 是技术拆分，先合并再在整个 library 上作 UMI 去重。MDCK 的 GEO organism 标签有已归档的不一致，物种依照实验材料及作者犬源矩阵确定，原标签仍保留在配置清单。

`SRR35542922` 和 `SRR35543181` 为归档阶段由通过 `vdb-validate` 的 NCBI SRA 对象恢复的 FASTQ，本次重新核对其归档 SHA-256，并在完整 Cutadapt 解压读入时再次核对文库 read 总数。它们不标记为 ENA gzip MD5 一致；其余 622 个的归档方法为 ENA size/MD5。本次全部 624 个均经过新的 SHA-256 检验。

## 3. 环境与参考

运行环境为 `/mnt/raid/wutian/.conda/envs/glycorna`。实际软件清单和环境快照：`main/config/software-versions.tsv`、`main/config/conda-explicit.txt`。原文主要版本为 Cutadapt 4.9、Bowtie2 2.5.4、samtools 1.21、DESeq2 1.42.1、limma 3.58.1；本次允许更新版本，具体记录如下。

{table(software[['software', 'version']])}

参考是作者整理的 **ncRNA transcriptome**，不是全基因组比对。本次独立建立三套 Bowtie2 index；FASTA 内容和 SHA-256 固定如下。

{table(refs[['species', 'transcripts', 'sha256']])}

参考 FASTA 在 `main/02-align-quantify/data/reference/`；transcript→family 注释来自同一作者 commit。cpup 独立源码构建在父项目 `bin/rpal-cpup-source/`，commit `2b4e552d4a3d51c75d17c86ec4c1454ef93b1ebf`，`g++ -O3`，其二进制哈希见配置及父项目 `bin/software-manifest.tsv`。

论文 PDF、6 份原始 XLSX、三物种 annotation CSV、三份 GEO processed counts 矩阵和逐位点 counts_long 的大小/SHA-256 另记录于 `main/config/source-documents.tsv`；最终检查以流式 SHA256 重新核对这14份比较来源和本次 FASTA。早期运行曾采用24文库主队列及48文库尾部批次（历史清单 `tail-execution.json`），随后按共享服务器限制降为最多2个活跃文库，pileup限1 worker。当前完整重跑入口 `main/run-all.sh` 默认使用2个文库 worker与1个pileup worker，并在入口设置nice19/ionice idle；每个aligner仍为4线程。历史队列宽度不代表降载后的活跃计算数，运行并行度不改变生物学重复或科学参数。

2026-10-23运行轮次中断后，确认原进程均已退出，再于14:19将剩余文库合并为一个48-worker队列，优先恢复已有检查点（`--resume-first`），保留53个完成文库。恢复前核对FASTQ的Cutadapt JSON及gzip CRC、qname BAM的完整比对报告及BAM EOF，hard BAM再核对组数；累计{recovery_discards}份未完成FASTQ/BAM被明确丢弃后从该阶段重算，原始FASTQ保持只读。后台进程改为独立会话且无交互输入，运行PID/命令记录在 `resume-execution.json`。六项恢复边界验证见 `main/02-align-quantify/result/checkpoint-recovery-verification.json`；这一恢复仅改变运行调度和损坏中间文件处理，不改变科学参数。

恢复后独立诊断发现samtools 1.24在旧`-T`临时前缀已有文件时可能报告`File exists`但仍退出0：真实20000条记录的小样本变为19998条；新建独立临时目录后恢复20000条，全部SAM字段哈希与无旧文件运行相同。本次将30个曾出现name-sort碰撞的文库结果隔离，重新执行比对、EM和hard BAM；两份仅coordinate-sort碰撞的文库复用完整EM分配、重写hard BAM，并核对排序前后记录数及完整SAM的顺序无关SHA256 sum/XOR。最终验收强制检查32份修复/重算收据与当前文库complete记录一致；有任何缺失则不能生成本报告。诊断和收据位于`main/02-align-quantify/result/`，历史中间结果保留于data下的隔离目录。正式新排序使用每次唯一的临时目录，旧在运行任务使用已存在目录式前缀避开碰撞。

用户反馈共享服务器响应变慢后，运行限制调整为最多2个活跃文库；其余进程STOP保留进度，由资源控制器随空位自动CONT。所有本任务计算及新子进程设为nice19/ionice idle；后续pileup限1 worker。运行期间控制器使用`--seconds 0`持续限额。后台巡检每900秒记录状态，32项恢复门禁通过才启动下游；不调用语言模型。全量完成后巡检器自动退出；确认无剩余计算后以SIGTERM退出资源控制器，其最终状态记录为active=false、restored_all_processes=true。状态与PID记录在`scheduled-monitor-*.json`、`io-control-*.json`及日志。并行度与优先级只影响调度，不改变科学参数。

## 4. FASTQ 到 UMI counts 与 hard BAM

### 4.1 完整性与样本映射

`verify-inputs.py` 读取归档 manifest 并逐文件重新计算 SHA-256；`samples.json` 将 GSM、library name、物种、组别、重复、SRX、所有 SRR 和实际 FASTQ 路径连接。`run-libraries.py` 将同一 library 的所有 FASTQ 解压串接后送入 Cutadapt。每个文库 Cutadapt 的输入 read 总数必须与 ENA run 元数据加总相等，否则该文库失败。

### 4.2 两轮 Cutadapt

第一轮参数严格对应作者 worker：

```bash
cutadapt -j 4 -u 12 --rename '{{id}}_{{cut_prefix}}' \\
  -a 'A{{10}}' -a 'G{{10}}' -e 0.2 -O 8 -q 20 -m 15 \\
  --json pass1.json -o pass1.fastq.gz -
```

这一步将 5′ 12 nt UMI 放入 QNAME 最后一个下划线字段，并移除长 poly(A/G) 和低质量末端。第二轮去掉 RT 产生的 3 nt leader，处理 Illumina adapter：

```bash
cutadapt -j 4 -u 3 -a AGATCGGAAGAG -e 0.1 -O 12 -q 20 -m 15 \\
  --json pass2.json -o trimmed.fastq.gz pass1.fastq.gz
```

两轮均要求保留序列 ≥15 nt。每个文库两份 JSON 和完整命令日志保存在 `main/01-preprocess/result/<library>/`。polymer adapter 引发的 Cutadapt “incomplete adapter” 提示是该固定序列设计的工具提示，没有改动作者的 adapter 定义。

### 4.3 Bowtie2 与 UMI-aware EM

```bash
bowtie2 --very-sensitive-local -k 10 --norc --no-unal --seed 0 \\
  -p 4 -x reference/species -U trimmed.fastq.gz |
samtools sort -n -@ 2 -m 512M -o library.qname.bam -
```

保留多重比对、AS/NM 信息，不以 MAPQ 唯一比对过滤短 ncRNA。同一 `(12-nt UMI, 完整 query sequence)` 为一组；每个 read 仅保留 `AS ≥ bestAS − 2` 的候选，per-read top-k 禁用，min MAPQ=0。组内同一 transcript 合并最佳 AS，权重 `exp[0.1 × (AS − maxAS)]`；以唯一组为一次 UMI 贡献执行 EM，初始化和更新沿用作者实现，最多 30 轮，L1 相对容差 `1e-3`，64 shards。fractional counts 按作者 6 位小数输出，构建 DESeq2 矩阵时按 R 的 nearest-even 规则四舍五入。

hard assignment 依据 EM posterior 最大值，ties 按 AS、transcript 字典序处理；每个 UMI–sequence 组在整个文库 BAM 中仅写一条记录，清除 secondary/supplementary，设置 MAPQ=255，再作坐标排序与索引。EM 达到 30 轮而未到容差者为 {summary['em_maxiter_libraries']} 个，达到容差者 {summary['em_converged_libraries']} 个；这是作者指定迭代上限下的真实状态，逐文库末次相对 L1 在 QC 表中保留。

为控制共享机器资源，将上游 GNU sort 的 `-S 50% --parallel cpu_count` 改为 `-S 256M --parallel 1`；并将 EM E-step 的逐组 Python dot 循环改为等价的 NumPy segmented sum。实际 1p 前两个 reduced shards（{optimized['real_umi_groups']:,} 个真实组）与未经修改的上游实现验证：最大 count 差 {optimized['max_absolute_count_difference']:.3g}，按作者 6 位小数导出完全一致。分组、候选过滤、权重、停止条件和 hard-pick 规则均保持。原版及优化版的独立合成案例还验证了重复 UMI 去重、相同 UMI 不同 sequence 保留、无效 UMI 过滤及 count/BAM 守恒。

随后增加只限单一 QNAME 的纯 digest 缓存，并提前跳过已经写出的 hard group。对真实 23p 前 {cached['fixture']['qnames']:,} 个完整 QNAME（{cached['fixture']['alignment_records']:,} 条 alignment）作独立双实现检验：64 个 reduced shard 逐字节相同，counts 文件逐字节相同，全部 {cached['runs']['cached']['hard_records']:,} 条输出 hard BAM 的 SAM 字段及顺序也完全相同。优化前/后来源哈希及说明在 `main/config/em-adaptations.json`。部分早期文库使用原循环或未缓存版，后续使用已验证等价版；逐文库实际 EM/BAM 实现版本从 meta 与 BAM PG 读取，保存在 `library-qc.tsv`，不将资源优化误写为统计参数变更。

运行中以本任务进程状态确认 GNU sort 等待 `balance_dirty_pages`，属于共享磁盘回写限速。随后移除冗余的 `.sorted` 中间文件：仍由同一 GNU sort 按 `LC_ALL=C` 和相同三列 key 排序，以 stdout pipe 直接送入原有逐组 max-AS/min-NM reducer，检查子进程退出码。四个较大真实分片（原始候选行共 {sum(x['raw_bytes'] for x in streamed['larger_real_shards']):,} bytes）的 reduced 输出逐字节一致；从保存的真实前缀 raw shards 重建全部64份 reduced shard、EM counts，并重新扫描原始前缀 BAM 输出hard记录，结果仍全部逐字节/逐SAM字段一致（{streamed['hard_records']:,} records）。没有生成 `.sorted` 文件；证据见 `streamed-sort-verification.json`。前缀验证复用了已验证的 raw shards，故其耗时不与先前包含 ingest 的运行作直接速度比较。四份较大原始分片和 SHA256 已保留在本工作区验证目录，正式文库清理后仍可重新验证。通过验证后启用版本 `+streamed-sort`，不重启或改写已经运行中的旧版 EM。

## 5. DESeq2 和两类 glycoRNA 定义

1. 每个生物组独立处理，保留在 Input 与 IP 中分别至少有 2 个非零重复的 transcript；Control 不作该非零过滤。
2. 用长 rRNA UMI 总数除以所有条件文库的平均长 rRNA 总数，得到 size factors；随后将这些长 rRNA 从 DE 检验集合剔除。
3. 分别对 IP/Input 与 Control/Input 运行 `design = ~ replicate + condition`、`DESeq(fitType="local")`、Wald 检验；BH padj 沿用 DESeq2 默认 independent filtering。
4. 同一重复的 IP 与 Control size factors 给出 `−log2(sf_Control/sf_IP)`；取其重复 log2 比值的算术均值作为 offset。`delta = LFC_pI − LFC_cI + offset`，`SE = sqrt(SE_pI² + SE_cI²)`，`z = delta / SE`。
5. 用 `|z|<0.5` 估计经验零分布 SD；中心值少于 10 个时扩至 `|z|<1`，仍不足时按上游 worker 的 fallback SD=0.3。由该零分布计算单侧 p 并 BH 校正。
6. **严格 TP**：`LFC_pI > 0.5`、`padj_pI < 0.05`、`z > 0`、`padj_delta < 0.05` 同时成立。**TP_directional**：保留 `LFC_pI > 0.5`、`z > 0`、`padj_delta < 0.05`，不要求 `padj_pI < 0.05`。后一类是论文用于低灵敏材料的补充分析，不能当作严格 TP。
7. 按同一注释的 family 聚合：LFC 与 `−log10(padj_pI)` 用 `baseMean_pI` 加权均值；z 用 `sum(z×w)/sqrt(sum(w²))` 的 Stouffer 形式。

**45S 标签校准**：作者当前脚本包含 `45S ribosomal RNA`，但当前注释写作 `45S pre-ribosomal RNA`；小鼠 18S/28S 也有 pre-ribosomal 命名。本次将对应前体与成熟长 rRNA 同义标签共同纳入，按论文的长 rRNA 定义归一化。只按脚本字面运行的诊断结果单独保留于 `result/author-reanalysis/`；正式比较用 `author-paper-reanalysis/`。293T Source Data 的 baseMean 可从 GEO counts 线性反推 size factors；补入 45S 后与原文一致，这项反推只用作诊断，没有被用作本次 raw 分析的输入。

**预印本 offset 校准**：当前上游 2026 年脚本将配对 log2 size-factor 比值取 median；本次直接核对所有 24 个 Source Data 工作表，原文实际 offset 均等于这些比值的 mean，残差 <1e-6。因此正式复现使用由独立 counts 计算出的 mean；反推的原文数值不回填分析。见 `result/offset-diagnostic.tsv`；median 诊断结果单独保存在 `result/author-median-diagnostic/`。

**低输入的 Input 配对**：GEO 没有独立的 dVH/dVA Input 文库，本次将相同生物学重复的标准 HeLa/AML3 Input 复用于低输入组；`normalization.csv` 记录实际 library 和 `reused_input=TRUE`。论文没有另给低输入 Input 重用配置，本次用公开矩阵重算的这两组 IP/Input LFC 与 Source Data 一致，支持该配对；最终逐项一致程度仍以第 6–7 节比较为准。

## 6. 计数矩阵与 Source Data 验收

以下比对的左列来自 GEO 原始 processed matrix，右列来自本次 FASTQ 独立计算。对每个物种取 transcript union，缺失项为 0；同时提供 raw-count Pearson、log1p Pearson、Spearman、exact fraction 和 total variation distance。详细表：`result/count-comparison.tsv`。

这里的总量比使用两侧**整数矩阵逐 transcript 计数之和**，与未取整的实际 UMI-group 数有少量 rounding 差异；`library-qc.tsv`另外给出本次真实分组总数和fractional mass守恒。尤其对低计数Control，不能把几个取整单位的相对差当作丢失相同比例原始reads。

{table(pd.DataFrame(count_rows))}

为便于逐库复核，将整数总量偏差超过1%的文库列出如下；这是查看差异的筛选条件，不冒充论文给出的通过/失败阈值，也不据此修改计数。

{table(total_outliers)}

**VA3h 技术拆分独立核查**：AML3 Control 第 3 生物重复的两个原始 run（SRR35543066/67）另外分别从 FASTQ 完整执行两轮过滤和相同比对，再独立提取 `(12-nt UMI, full query sequence)` 集合。两 run 的集合并集为 {diagnostic['independent_union_groups']:,}，与主流程的 {diagnostic['whole_library_groups']:,} 个分组完全相同；按 run 分别去重后相加为 {diagnostic['summed_per_run_groups']:,}，其中跨 run 重复贡献 {diagnostic['between_run_duplicate_contributions']:,}。公开整数矩阵为 {diagnostic['public_rounded_umi_total']:,}，仍比分 run 去重之和高 {-diagnostic['sum_per_run_minus_public']:,}，因此单纯“作者可能按 run 分别去重”无法解释该库差异；也远超逐 transcript 取整的误差上界 {diagnostic['maximum_rounding_error_bound']:g}。独立计数与主流程相符，但与公开总量不符的来源尚未确定，保留差额，不对本次计数作比例回填。详细原始读数、保留读数、mapped records 和组数见 `main/02-align-quantify/result/VA3h-technical-run-diagnostic.json`。

各 Source Data 工作表的 IP/Input LFC 和严格 transcript hits 比对如下。Source Data 2 的 DiFi 工作表保存的是 directional 范围的 transcript 子集，因此 `shared_tested` 与完整输出检验行数不同不代表文库遗漏。

{table(source_lfc)}

`result/source-data-comparison.tsv` 还逐项记录 baseMean、SE、padj、Control/Input LFC、delta 和 z 的相关性与误差；其中 `author-paper-reanalysis` 是用公开 processed counts 重算的下游对照，`raw-reanalysis` 才是本次从头结果。

## 7. Family 层比较及原文表格边界

### 严格 glycoRNA family

{table(strict)}

### DiFi 细胞外 TP_directional

{table(directional)}

Supplementary Table 3 的 DiFi sEV/exomere/supermere 工作表在中部明确写有 `Below = TP_directional`，因此本次直接读取原始 XLSX 的分界，分别生成严格/方向性两类记录。归档整理的 `GSE308686_author_glycorna_family_hits.tsv` 将两段按行收集，没有 hit_class 列；其 127/91/118 行不是三组严格 TP family 数。正式比较依据 `result/paper-family-hits-separated.tsv`，保留 workbook、sheet、Excel 行号和 hit_class。重复出现的同一 family 分属两个 hit class 时不相互合并。

Source Data 中的严格 TP 按当前同源注释重新聚合后，与 Supplementary Table 结果不完全相同的工作表如下；这些差异在尚未使用本次 FASTQ 结果时已经存在，需与独立重算偏差区别理解。

{table(problematic)}

尤其不能把 Supplementary Table 2 的 293T 表与 Source Data 1 的 293T 严格 transcript 结果当作完全同一的已验证集合。具体差集见 `paper-internal-family-consistency.tsv` 与 `family-membership-comparison.tsv`。

另外，Supplementary Table 3 的 DiFi exomere directional 段包含 `microRNA 548d`，但 Source Data 2 对应条目的 `padj_delta=0.06555148`；supermere directional 段的 `microRNA 141` 与 `microRNA 29c` 分别为 `0.050058` 和 `0.053607`，三项的 `Significant_IPvsControl` 都为 False。按正文 FDR<0.05 规则，公开 counts 下游对照得到 85/112 个 directional family，而补充表列 86/114 个；本次保留规则产生的结果与该差异，不把原表中的边界条目强行加入 hits。

## 8. 位点变异流程与比较

对全部 244 个 hard BAM 执行作者参数：

```bash
samtools mpileup -d 10000 -Q 10 --reverse-del \\
  -f ncrna_species.fa library.hard.coord.bam | cpup | pigz -n -p 1 > library.cpup.tsv.gz
```

坐标为参考 transcript 的 **1-based** 位置，不是基因组坐标。cpup 默认输出第一组 10 个数为 depth、A/C/G/T/N、Skip、Gap、Insert、Delete；本次与作者 R 读取逻辑一致，取这组数。`SGID = Skip+Gap+Insert+Delete`，`total_variant = 非参考 A/C/G/T + SGID`；REF 为 T 对应 RNA 中 U。全部 cpup 输出重新解压扫描，核对 schema、非负整数、坐标以及 gzip CRC。

位点差异检验范围按原文为 13 个人细胞系标准组的 102 个 Input/IP 文库、51 个配对重复（hematopoietic 24 对、non-hematopoietic 27 对），不将低输入、EV、犬和鼠混入这两个 supergroup。剔除作者脚本明确列出的 14 条长 rRNA transcript。

- total-variant：每个配对的 Input 和 IP depth 均 ≥20；每个位点至少 4 个可用配对。
- SGID-share：以 total_variant 作分母，Input 与 IP 均 >0；每个位点至少 2 个可用配对。这一检验不再额外强加 total-variant 检验的 depth≥20 条件。
- `elogit(K,N)=log((K+0.5)/(N−K+0.5))`，delta 为 IP−Input。K 超出分母时按作者脚本裁到 N。`w_binom=N×p×(1−p)`，p=(K+0.5)/(N+1)，权重取两条件 w_binom 的平均，遵循作者实际代码。
- 无配对数据的位置 delta=0、weight=0；`lmFit` 截距模型后 `Amean=rowMeans(delta)`，`eBayes(trend=TRUE, legacy=TRUE)`。新 limma 3.62 起改变了不等残差自由度的 EB 超参数默认估计；`legacy=TRUE` 是官方提供的旧算法兼容开关，对应论文 limma 3.58.1。
- 各 supergroup、各检验独立 BH FDR<0.05；total-variant 要求 logOR>ln(2)，SGID-share 要求 logOR>ln(1.25)。

{table(variants[var_columns])}

`mode=author` 使用 GEO 的逐位点 long counts 重算，是参数和统计实现对照；`mode=raw` 使用本次 hard BAM 生成的 cpup，是从头复现验收。对每个 site key 的 presence/absence 差集保存在 `variant-membership-comparison.tsv`。逐位点全部统计量、hits 和参考碱基文件均保留。

UMI 组的 hard-pick 使用所遇到的第一个 chosen-transcript alignment。本地 ENA/SRA FASTQ 使用 SRR 风格 QNAME；Bowtie2 对多重比对的平分处理依赖 read identity，若作者原始 FASTQ 的名称不同，即可产生 alignment 顺序/候选差异。软件版本、最多 10 个候选和 pileup depth cap=10,000 也是可能影响 transcript 分配和位点覆盖的因素。作者未提供逐条原始 alignment 供本次配对核对，因此这些属于机制上可能的来源，不宣称已逐项确定每个差异的原因；比较表分别量化计数、hard BAM 与位点层结果。

## 9. 生物学层结果文件

### 9.1 UMAP、聚类与表达对照

按论文 Methods 对各组全部被检验 transcript 构建矩阵：`z_delta × log1p((baseMean_pI+baseMean_cI)/2)`，与相同的 log-expression-only 对照。保留至少 4 组有值的 transcript；每个 transcript 中心化、标准化，忽略缺失值计算两两 cosine distance。经典 MDS 最多取 9 维，再运行 R `umap`（min_dist=0.22，seed=42），k-means k=2、nstart=25。13 细胞系用 n_neighbors=10；8 组 epithelial/DiFi EV 比较将其限制到合法上界 7。MDS 有非正特征值时实际使用的维数保存在表中；不会为凑足 9 维添加虚构坐标。另按行和列 cosine distance 生成 scaled-matrix heatmap。

{table(clustering[['mode', 'comparison', 'metric', 'groups', 'transcripts', 'MDS_dimensions', 'paper_manova_p', 'manova_Wilks_p', 'Welch_LD1_p', 'kmeans_adjusted_Rand']])}

原文 Fig. 2 的 weighted-z / expression MANOVA P 分别为 0.00155 / 0.627，Fig. 3 分别为 0.0227 / 0.0731（本地 PDF 第 24–25 页）。表中本次坐标和 P 值为实际重算，不能将图形旋转后的相似性或同一显著性方向写成数值精确恢复。公开的 2026 代码已改用 presence=12、min_dist=0.17、neighbors=7 并有批次校正；本次按预印本 Methods 的 presence=4、min_dist=0.22 处理。论文未完整固定 MDS 维度和 UMAP 软件/随机实现，故此层以方法、类别分离方向及统计证据比较，保留精确数值差异。LDA 是同一组 embedding 上拟合后得到的描述性轴，输出的训练集准确率不代表外部预测性能。

![从头结果的 UMAP 与表达对照](main/03-differential-compare/figure/raw-clustering-summary.png)

### 9.2 11-mer 序列上下文、ΔGC 与 motif

分别合并每个 supergroup 的 total / SGID-share hit 并按位点去重；背景为两类 tested sites 并集去除 hits。从固定人 ncRNA FASTA 提取以 1-based hit 为中心的 11-mer，边缘不足或包含非 A/C/G/T 者剔除。按**transcript 内数值位置 pos**匹配背景，窗口=0；无同位置 non-hit 背景的 hit 单独记录后剔除。观察 ΔGC 为 hit GC frequency 减去按各位置 hit 数加权的 non-hit GC frequency。

按位置对背景重采样 500 次得到 95% 区间（背景不足时有放回）；在全部同位置 tested sites 内随机分配相同数量 pseudo-hits，置换 500 次。每个位点的双侧 p 采用相对置换均值的绝对偏离，`(1+极端次数)/(500+1)`，再跨 11 个相对位置作 BH。附加 motif 按一次位置匹配背景的 PWM 计算 `log2((p_hit+1e-6)/(p_bg+1e-6))`，T 在图中显示为 U。

{table(context_summary[['super_group', 'tested_union_before_context_filter', 'hits_before_context_filter', 'valid_context_hits', 'hits_used', 'hits_without_position_background', 'position_strata', 'significant_positions']])}

以下将本次 FASTQ 结果与公开逐位点 counts 下游对照比较；论文没有给出 ΔGC 的逐数值 Source Data，因此不将这张表误称为与原图数值精确比对。两种输入均用同一实现；NumPy PCG64 seed=42 与原 R seed=42 不是相同随机流，观察 ΔGC 是确定性量，CI 和置换 q 可有 Monte Carlo 差异。

{table(context)}

论文图注和结果文字称 biotype-and-position matched，但 Methods 和当前作者 `motif_gc_permutation.R` 实际仅按数值 pos 分层，没有 biotype 条件。本次采用其明确的可执行分层规则，并将这一资料边界写出。分析不将不同 transcript 的相同 pos 当作同一基因组位点。

![造血组的序列上下文](main/03-differential-compare/figure/raw.hematopoietic.sequence-context.png)
![非造血组的序列上下文](main/03-differential-compare/figure/raw.non-hematopoietic.sequence-context.png)

### 9.3 核心 family 与细胞外 biotype

13 个标准人细胞系的高频严格 family：

{table(core)}

DiFi/MDCK 的 cellular 与三个细胞外 fraction 并集进一步划分为 cellular-unique、shared、secreted-unique，其 biotype 组成如下（按唯一 family 计数）。

{table(ev)}

这些计数对应本文已定义的严格 hit 集合。对测序捕获的 sialoglycoRNA 和修饰相关错配作描述，不从该实验推断 EV 内外拓扑，也不把每个错配位点解释为已由测序直接确定的化学结构。

![复现验收汇总](main/03-differential-compare/figure/reproduction-summary.png)

## 10. 重跑与输出查阅

```bash
cd '/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/6.1sol - 25 biorixv rPAL-seq'
bash main/run-all.sh
```

`main/run-all.sh` 为完整入口，可依次重新检验输入、处理文库、pileup、统计、比较并生成此报告。已有 `complete.json` 且已通过守恒验收的文库跳过；完整入口仍会重新检验输入并执行其余统计和诊断步骤。若要完全从零重跑，可另建一个工作区、复制本工作区代码/配置后运行（保持原始数据只读），或在确认可再生输出后清理本目录生成物。不要将未通过的部分文件手工标记为 complete。

```text
README.md                                      本报告
docs/PROCESS.md                                追加式过程记录
main/run-all.sh                                完整可重跑入口
main/config/                                  样本、技术 run、参数、软件与参考哈希
main/01-preprocess/script/verify-inputs.py       新的完整性检验
main/01-preprocess/result/<library>/            两轮 Cutadapt JSON 和日志
main/02-align-quantify/script/run-libraries.py   从头处理驱动
main/02-align-quantify/script/umi-em-dedup.py     作者 EM 的资源/等价计算适配
main/02-align-quantify/result/<library>/         counts.tsv、hard.coord.bam/.bai、日志和验收 JSON
main/02-align-quantify/result/count-matrix-*.csv.gz     独立整数 counts
main/02-align-quantify/result/fractional-count-matrix-*.csv.gz  独立 fractional counts
main/02-align-quantify/result/library-qc.tsv      244 文库总 QC
main/03-differential-compare/data/pileup/        244 份 cpup 计数
main/03-differential-compare/result/raw-reanalysis/      独立 DESeq2 / family 结果
main/03-differential-compare/result/author-paper-reanalysis/ 作者矩阵下游对照
main/03-differential-compare/result/raw-variants/        独立 total/SGID 全部位点与 hits
main/03-differential-compare/result/author-variants/     作者位点矩阵下游对照
main/03-differential-compare/result/*-clustering/        UMAP 坐标、距离、scaled matrix 和统计
main/03-differential-compare/result/*-sequence-context/  11-mer、GC 检验、motif 和筛选统计
main/03-differential-compare/result/*comparison.tsv     各层量化比较及逐项差集
main/03-differential-compare/result/acceptance-summary.json   机器可读验收
main/03-differential-compare/figure/             PNG/PDF 图
```

中间的 pass1 FASTQ 在 pass2 成功后删除，trimmed FASTQ 和 qname BAM / EM shards 在 counts 与 hard BAM 双守恒通过后删除以控制磁盘；原始 FASTQ、最终 counts、hard BAM、索引、cpup、统计结果和日志均保留。研究数据和大生成物不进入 Git；代码、配置和 README 单独提交，不包含其他并行工作目录。全过程未读取任何其它执行类似复现任务的工作文件夹内容。

## 11. 资料与可追溯性

- 论文：DOI `10.1101/2025.10.04.680438`；本地正文与 `supplementary/media-1.xlsx` 至 `media-6.xlsx`。
- GEO：`GSE308686`，SRA/ENA：`SRP624273`，BioProject：`PRJNA1332455`。
- 作者实现：`FlynnLab/rPAL-seq`，commit `05c7163d947b0d46336adc27ccdcb60dfcdb8b72`；保留 GPL-3.0-or-later 授权文件于本地 EM script 目录。
- cpup：`y9c/cpup`，commit `2b4e552d4a3d51c75d17c86ec4c1454ef93b1ebf`。
- 参考、输入哈希、实际命令、软件环境、迭代状态和各层差集分别有机器可读记录，所有完成结论来自实际输出与验收，不由占位示例或作者结果回填。
'''
    (ROOT / 'README.md').write_text(text, encoding='utf-8')
    print(f'Wrote {ROOT / "README.md"}: {len(text)} characters')


if __name__ == '__main__':
    main()
