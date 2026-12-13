#!/usr/bin/env python3
# Purpose: Render an evidence-based Chinese report from completed reproduction outputs
# Created: 2026-10-27
# Creator: Quasimodo
# Last modified: 2026-10-28
from pathlib import Path
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/'main/03-differential-compare/result'
NL=chr(10)

def table(frame):
    def cell(x):
        if pd.isna(x):
            return 'NA'
        return format(x,'.6g') if isinstance(x,float) else str(x)
    lines=['| '+' | '.join(map(str,frame.columns))+' |','| '+' | '.join(['---']*len(frame.columns))+' |']
    lines+=['| '+' | '.join(cell(x) for x in row)+' |' for row in frame.itertuples(index=False,name=None)]
    return NL.join(lines)

def load(name):
    return pd.read_csv(OUT/name,sep=chr(9))

def experiment_design():
    return """### 2.1 实验设计与对照作用

MERR HRP-seq 先将 6-thioguanosine（s6G）代谢掺入新生 RNA，再由定位于 ER 腔的 HRP 将 biotin-phenol（BP）氧化为短寿命自由基，生物素化邻近 RNA，最后用链霉亲和素捕获并测序。HRP-ER 的 N 端 Igκ 信号肽和 C 端 KDEL 将其定位于 ER 腔；正文另用 Sec61β 融合、朝向胞质的 APEX2-ERM 控制 ER 膜外侧背景。

**缩写与空间定位说明：**

| 名称 | 全称或含义 | 本文中的作用与定位 |
|---|---|---|
| ER | endoplasmic reticulum，内质网 | 内质网膜包围的腔内空间与膜外的细胞质侧需要区分 |
| ERM | endoplasmic reticulum membrane，内质网膜 | 表示膜这一位置；在 APEX2-ERM 中表示酶被定位到内质网膜 |
| HRP | horseradish peroxidase，辣根过氧化物酶 | 催化 BP 氧化、实现邻近 RNA 生物素标记的酶；HRP 这个名称本身不指定其细胞内位置 |
| HRP-ER | 定位于内质网腔的 HRP 构建体 | Igκ 信号肽引导进入分泌通路，KDEL 帮助保留于 ER 腔，标记腔内附近 RNA |
| APEX2-ERM | 定位于内质网膜的工程化过氧化物酶 APEX2 构建体 | 与 Sec61β 融合，酶朝向细胞质侧，标记膜外侧附近 RNA，作为正文 total RNA 的空间对照 |

直观位置关系为：`ER 腔内（HRP-ER）｜内质网膜 ERM｜细胞质侧（APEX2-ERM 的酶所在侧）`。正文比较 HRP-ER 与 APEX2-ERM，目的是判断 RNA 更偏向腔内还是膜的细胞质侧。公开数据中的 input 是亲和富集前的 RNA，不能替代这个膜外侧空间对照，因此缺少 APEX2-ERM 文库时无法完整重现正文的 ER/ERM 对比。

**关于 ERP：** ERP 不是本文测序样本或对比使用的名称，不能与 ERM 或 HRP 互换。若此处想表达标记酶，应写 HRP；若想表达腔内定位构建体，应写 HRP-ER。其它文献中的 ERp 可用于内质网蛋白名称，需结合具体蛋白判断，本文不据此设置 ERP 分组。

| 分析 | 实验组 | 对照组 | 生物重复（实验/对照） | 差异方向与可回答的问题 |
|---|---|---|---|---|
| human_small | HEK293T、HRP-ER、s6G+BP、富集后 small RNA | 同为 HRP-ER，省略 s6G/BP，富集后 small RNA | 3/3 | labeled/control；鉴定高于探针背景的 ER 近邻 RNA |
| rat_small | 原代大鼠皮层神经元、HRP-ER、s6G+BP、富集后 small RNA | 不感染、不表达 HRP-ER，仍用 s6G+BP 标记并富集 | 2/2 | HRP/noHRP；鉴定依赖 HRP-ER 的富集 RNA |
| human_total_input（公开数据诊断） | HRP-ER 标记后 total RNA、链霉亲和素富集后 | 同一类标记样本富集前 input | 2/2 | enriched/input；反映捕获相对整体 RNA 的富集 |
| 正文 human total | HRP-ER 富集后 total RNA | APEX2-ERM 富集后 total RNA | 本公开集不含 ERM 文库 | ER/ERM；正文 295 富集、25 耗竭的空间对照，无法用 input 替代 |

人源使用稳定表达 HRP-ER 的 HEK293T：100 μM s6G 4.5 h，随后在 100 μM s6G+0.5 mM BP 中再孵育 30 min；1 mM H₂O₂ 触发 1 min，用预冷 PBS（50 mM sodium ascorbate、5 mM Trolox）淬灭。small RNA 实验使用 15 cm 培养皿。鼠神经元在 DIV3 由 hSyn 启动子的慢病毒导入 HRP-ER，在 DIV9 依次用 100 μM s6G 4.5 h、500 μM BP 30 min、1 mM H₂O₂ 1 min 标记。鼠测序的 noHRP 对照与正文免疫荧光中省略探针的对照不同，样本身份按 GEO 标题和 treatment 字段确定。

TRIzol 提取 RNA，DNase I 37°C 15 min 去 DNA，经 RNA Clean & Concentrator 纯化；原实验仅保留 Fragment Analyzer RQN>9.0 的样本。small 组在湿实验分离 <200 nt RNA，并非本次按比对到的注释全长再筛 <200 nt。每次亲和纯化使用约 300 μg 人 total、100 μg 人 small 或 30 μg 鼠 small RNA；10 μL Streptavidin C1 beads 经 BSA/酵母 tRNA 封闭，25°C 结合 45 min，4 M NaCl buffer 室温洗 3 次、50°C 洗 2 次，用 95% formamide/10 mM EDTA/1.5 mM D-biotin 先 65°C、再 90°C 各洗脱 5 min，TRIzol/异丙醇回收。SuperScript IV 逆转录，NEBNext Ultra II RNA 建库，HiSeq X Ten PE150。RQN 和湿实验操作是作者的实验要求，本次从 FASTQ 开始，未重新测量 RQN 或重复湿实验。

依据：原文 Figures 1–3、Table 1；SI S6（培养与标记）、S7–S8（RNA 提取与亲和纯化）、S9（建库和计算）；GEO GSE227266 family SOFT 的样本标题、genotype、treatment。原始资料保存在输入目录的 metadata/article-text.txt、metadata/supporting-information-text.txt、metadata/GSE227266_family.soft.gz。关于每个鼠生物重复的细胞投入量，SI 写 4×10⁷、GEO 通用 protocol 写 4×10⁸，资料存在差异，不据此改变测序分析。

### 2.2 测序文库对应表

下表每行是一个独立文库，reads 数以 **pairs/fragments** 为单位；两端 read 数为其两倍。所有文库均 PE150、HiSeq X Ten。FASTQ 在原始目录 GSE227266/fastq/ 下，文件名严格为 `<SRR>_1.fastq.gz` 和 `<SRR>_2.fastq.gz`；同一行两文件成对输入，不跨文库配对。count_column 与作者 Excel 列名一致，后续统计不合并重复。"""


def alignment_and_quantification():
    return """### 3.1 比对、过滤与 fragment 分配

人源与鼠源分别比对到各自基因组。HISAT2 支持剪接比对，索引仅由 FASTA 从头构建；GTF 在 HTSeq 计数时使用，没有作为额外已知剪接位点输入 HISAT2。未指定 `--rna-strandness`、`--no-mixed`、`--no-discordant` 或改动默认多重比对策略。实际科学命令如下（INDEX、GTF 按物种选择，路径和存储管道由执行脚本处理）：

~~~bash
hisat2 -p 20 -x INDEX -1 trimmed_R1.fastq.gz -2 trimmed_R2.fastq.gz |
  samtools sort -n -@ 2 -m 16G -O BAM -o sample.name.bam -
python main/02-align-count/script/htseq-safe-quality.py \\
  -s no -r name -f bam -m union -t exon -i gene_id -a 10 \\
  --nonunique none sample.name.bam GTF > sample.counts.tsv
~~~

| 层级 | 本次保留/排除规则 | 对数量的影响 |
|---|---|---|
| FASTQ | 仅 Cutadapt 去接头；无额外 quality、minimum-length、polyG 过滤 | 131,179,914 对输入全部进入比对；read 长度可因剪切变短 |
| BAM | name-sort，保留工具输出；无 MAPQ 预过滤、proper-pair 限制、去重复、rRNA 或线粒体序列删除 | 未比对和多重比对记录也保存在 BAM；quickcheck/flagstat 用于完整性与诊断 |
| HTSeq 主记录 | 默认忽略 secondary（0x100）、supplementary（0x800），按 QNAME 配对 | 额外 alignment 记录不重复算成新的 fragment |
| HTSeq 未比对 | 两端均未比对/缺失，记 `__not_aligned`；有可用比对端时继续按安装版本逻辑检查 | 单端可用的 paired fragment 不因未成 proper pair 自动丢弃 |
| HTSeq 多重比对 | 任一端 NH>1，记 `__alignment_not_unique`；`--nonunique none` 不给基因分配 | 不随机选位置、不按多个位置平分 |
| HTSeq 比对质量 | 通过上述检查后，任一存在端的 alignment MAPQ<10，记 `__too_low_aQual` | 此处是比对质量，不是 FASTQ 碱基 PHRED |
| HTSeq 注释重叠 | `-t exon -i gene_id -m union -s no`；取两端匹配区块所重叠的 exon gene_id 并集，忽略链方向 | 并集为空记 `__no_feature`；多于一个 gene_id 记 `__ambiguous`；恰好一个基因才加 1 |
| 候选筛选 | small：log2FC>2 且 raw p<0.05；随后按作者 GeneType 划分 ncRNA | 不额外按注释长度、read 数或 padj 筛选候选 |

同一 gene_id 的多个 exon、两个 mates 或多个匹配区块不会累加成多个基因计数；一个可分配 fragment 对一个基因贡献整数 1。内含子和基因间比对如果不重叠任何注释 exon，则进入 no_feature。特殊分类按 HTSeq 检查顺序互斥，不是对相同片段重复扣减。每个文库都验证：`全部基因 counts 之和 + 五类特殊 counts 之和 = 输入 pairs`。因此基因计数减少不意味着 BAM 记录被删掉。边界 fixture 和实际 14 文库守恒检查见 [count-boundary-validation.json](main/02-align-count/result/count-boundary-validation.json)、[processing-qc.tsv](main/03-differential-compare/result/processing-qc.tsv)。

### 3.2 定量单位、标准化和差异检验

HTSeq 输出的是基因 exon 层面的 fragment 整数矩阵，不是分子绝对数量，也不进行转录本组装、异构体估计或成熟 tRNA 专用比对。人矩阵 60,649 gene_id×10 文库，鼠矩阵 32,623×4，保留 GeneID 的版本号。特殊行单独用于 QC，未输入 DESeq2。注释全长超过 200 nt 的 gene_id 可因小 RNA 片段而入选，不能据此认定测到了全长长 RNA。

三个对比分别独立拟合 DESeq2 `~condition`，control/input/noHRP 为分母，labeled/enriched/HRP 为分子；未增加配对个体或批次项。DESeq2 用基因几何均值比值的中位数估计每文库 size factor，将整数 counts 除以 size factor 得到 normalized counts，再拟合负二项模型、估计离散度，用 Wald 检验获得 log2FC、标准误和原始 p 值。默认 Cook's distance 和独立过滤保留：零计数或异常值可能导致 p 为 NA，独立过滤可令 padj 为 NA；未以 0 填补。small 原文采用 raw p，因此 padj 为 NA 不单独否决原始 p 和 log2FC 均过阈值的基因。normalized counts、size factors、完整 DESeq2 表和 sessionInfo 均保存于结果目录。

FPKM 用于表达相关性展示，DESeq2 始终接收整数 counts。FPKM、normalized counts、富集候选数是不同单位。下文“RNA 数量”均指唯一 gene_id 条目数；“assigned fragments”才是片段丰度。"""


def rna_distribution():
    classes=load('rna-class-comparison.tsv')
    families=load('ncrna-family-comparison.tsv')
    raw=load('rna-types-raw-comparison.tsv')
    detected=load('rna-detected-distribution.tsv')
    rename={'RNA_type':'RNA 类型','original_n':'原文/SI 数','fresh_n':'复现数','delta':'复现−原文',
            'shared':'共享','original_only':'仅原文','fresh_only':'仅复现',
            'original_pct':'原文占比(%)','fresh_pct':'复现占比(%)'}
    cols=['RNA_type','original_n','fresh_n','delta','shared','original_only','fresh_only','original_pct','fresh_pct']
    parts=['## 6A. RNA 类型、数量分布与逐项比较',
        '“检出”定义为对应 cohort 任一文库 HTSeq count>0，包括实验组和对照组；“富集”还须通过对应差异阈值。检出基因跨重复取并集，assigned fragments 跨文库相加，同一基因不会因在多个文库出现而重复计数。以下先列检出分布，再列最终候选，二者不能相互替代。',
        table(detected[(detected.level.eq('RNA_class')) & detected['mode'].eq('fresh')][['cohort','RNA_type','detected_genes','assigned_fragments']]),
        '作者与 fresh 的全部检出类型、基因数和片段量见 [rna-detected-distribution.tsv](main/03-differential-compare/result/rna-detected-distribution.tsv)，含 RNA_class、RNA_family、原始 GeneType 三个互相独立的汇总层级；不要把不同层级行相加。',
        '分类沿用 SI：protein_coding 归 mRNA，包含 pseudogene 的 GeneType 归假基因，其余归“作者规则下 ncRNA”。其中 TEC 等是作者操作性分类，并非新增的生物学功能确认。不得根据 GeneName 含 P 就改成假基因，例如作者将部分 RNU*-P、RN7SL*P 标为 U RNA、SRP RNA。人原文 small 的 268 条全部富集 RNA 中只有 76 条符合该 ncRNA 规则；不能把全部富集数与正文 ncRNA 数直接比较。',
        '### 6A.1 全部显著富集 RNA 的大类分布']
    for species,label in [('human','人 HEK293T small'),('rat','大鼠神经元 small')]:
        parts += [f'**{label}**',table(classes[classes.species.eq(species)][cols].rename(columns=rename))]
    parts += ['占比分母为各自全部富集 RNA 数。共享/仅原文/仅复现按 GeneID 集合计算；总数相同也可能含不同候选。',
              '### 6A.2 ncRNA 各类型分布',
              '为比较分布，仅合并明确同义标签：lnc RNA/lncRNA/lincRNA→lncRNA；U RNA/sn RNA/snRNA→U/snRNA；sno RNA/snoRNA→snoRNA；sca RNA/scaRNA→scaRNA；mi RNA/miRNA→miRNA；Mt tRNA/Mt_tRNA→Mt_tRNA；vault RNA→vault_RNA。5S rRNA 与未指定亚型的 rRNA 分开，misc_RNA 不根据名称推断成 Y RNA 或 SRP RNA。合并仅改变展示分组，不改变候选集合；完整映射见 [rna-type-validation.json](main/03-differential-compare/result/rna-type-validation.json)。']
    for species,label in [('human','人 HEK293T：原文 76，复现 84'),('rat','大鼠神经元：原文 46，复现 44')]:
        parts += [f'**{label}**',table(families[families.species.eq(species)][cols].rename(columns=rename))]
    parts += ['以上占比分母是各自 ncRNA 候选数。鼠原文明确报告的 17 U RNA、17 sno/sca RNA、2 Y RNA，本次对应为 15、17、2；其它原文 10 条由 SI 补齐为 7 条 5S rRNA、2 条 miRNA、1 条 Mt_tRNA，本次对应为 5、3、2。人 Y RNA 4/4、vault RNA 3/3、SRP RNA 3/3 均保留。SI 对作者入选条目使用了部分人工细化标签，未入选基因仍可保留通用注释；因此新增 rRNA 不被自动推断为 5S rRNA。',
              '### 6A.3 保留 SI 原始标签的全部富集 RNA 逐类型比较']
    for species,label in [('human','人'),('rat','鼠')]:
        parts += [f'**{label}，GeneType 原标签**',table(raw[raw.species.eq(species)][cols[:-2]].rename(columns=rename))]
    parts += ['完整逐 GeneID 验收： [人全部富集候选并集](main/03-differential-compare/result/human.all-rna-candidate-comparison.tsv)、[鼠全部富集候选并集](main/03-differential-compare/result/rat.all-rna-candidate-comparison.tsv)；每行包含 GeneID、GeneName、原始类型、展示类型、两套 log2FC/p、原文及复现入选标记、shared/original_only/fresh_only。ncRNA 独立表另保留未入选的阈值原因。',
              '### 6A.4 所有不一致 ncRNA：逐 RNA 对照']
    for species,label in [('human','人'),('rat','鼠')]:
        changes=load(species+'.ncrna-candidate-comparison.tsv')
        changes=changes[~changes.acceptance.eq('shared')]
        parts += [f'**{label}**', table(changes[['GeneID','GeneName','GeneType','small_log2FC','small_pvalue','log2FoldChange','pvalue','acceptance']])]
    overlap=load('human.published-22-overlap-comparison.tsv')
    parts += ['### 6A.5 正文 total 结果和 22 条交集逐项核对',
              '正文 HRP-ER/APEX2-ERM total 的 295 条富集 RNA 包含 35 mRNA（11.86%）、96 假基因（32.54%）、164 ncRNA（55.59%），与正文取整的 12%/32%/56% 一致；另有 25 条耗竭。SI 逐 GeneType 分布见下表；本次没有 fresh ER/ERM，复现数应记为不可评估，不能写成 0 或以 enriched/input 的 5/12 替代。',
              table(load('published-total-type-distribution.tsv').query("level == 'GeneType'")),
              '正文 Table 1 的 22 条是作者 total ncRNA∩作者 small ncRNA。本次保留其中 '+str(int(overlap.fresh_ncrna_selected.sum()))+' 条 small 入选；作者 total∩全部 fresh small 仍为 20 条，但 total 端仅作既有注释。下表逐项显示原文两个对比的效应量和本次 small 的效应量/p，不能解释为 total 端从头复现。',
              table(overlap[['GeneID','GeneName','GeneType','total_log2FC','small_log2FC','log2FoldChange','pvalue','fresh_ncrna_selected']]),
              '逐类型机器可读表：[原始标签比较](main/03-differential-compare/result/rna-types-raw-comparison.tsv)、[ncRNA 类型比较](main/03-differential-compare/result/ncrna-family-comparison.tsv)、[大类比较](main/03-differential-compare/result/rna-class-comparison.tsv)、[正文 total 类型](main/03-differential-compare/result/published-total-type-distribution.tsv)。所有分类合计、集合拆分、检出 fragment 总量和既有 ncRNA 并集一致性均由摘要脚本检查。']
    return (NL+NL).join(parts)

def main():
    a=json.loads((OUT/'acceptance-summary.json').read_text())
    counts=load('count-agreement.tsv')
    de=load('differential-agreement.tsv')
    sets=load('candidate-set-agreement.tsv')
    qc=load('processing-qc.tsv')
    diagnostic=load('total-input-diagnostic-summary.tsv')
    largest=load('largest-count-differences.tsv')
    worst_sample=counts.loc[counts.raw_pearson.idxmin(),'sample']
    adapters=pd.read_csv(ROOT/'main/01-preprocess/result/fastqc-adapter-summary.tsv',sep=chr(9))
    adapter_ranges=adapters[adapters.adapter.isin(['Illumina Universal Adapter','PolyG'])].groupby(['stage','adapter']).max_pct.agg(['min','max']).reset_index()
    baseline=json.loads((OUT/'author-refit-baseline.json').read_text())
    samples=pd.read_csv(ROOT/'main/config/samples.tsv',sep=chr(9))
    missing=[]
    for species in ['human','rat']:
        frame=load(species+'.ncrna-candidate-comparison.tsv')
        frame=frame[frame.acceptance.eq('original_only')].copy()
        frame.insert(0,'species',species)
        missing.append(frame)
    missing=pd.concat(missing,ignore_index=True)
    intro=f"""# MERR HRP-seq：从原始 FASTQ 复现与验收

本工作区独立处理 Ren et al., *Enzyme-Mediated Proximity Labeling Identifies Small RNAs in the Endoplasmic Reticulum Lumen*, Biochemistry 2023, 62:1844–1848，DOI [10.1021/acs.biochem.3c00142](https://doi.org/10.1021/acs.biochem.3c00142) 的 GSE227266 全部公开文库。先从 28 个 FASTQ 重新去接头、比对和计数，再拟合 DESeq2；作者 XLSX 作为独立比较及统计基线，未用作从头计数的输入。

## 1. 主要验收结果

**14/14 文库完成从头处理，共 {a['raw_pairs']:,} 对 reads；28/28 输入通过 ENA 大小和 MD5 校验。** 每文库保留全部 read pairs，执行 HISAT2、BAM quickcheck、HTSeq 及 fragment 数守恒检查。每个原始文件的 SHA256 见输入审计表。

逐文库 log2(count+1) 与作者计数的 Pearson r 为 **{a['count_log2p1_pearson_min']:.6f}–{a['count_log2p1_pearson_max']:.6f}**；HISAT2 overall alignment rate 为 **{a['alignment_pct_min']:.2f}%–{a['alignment_pct_max']:.2f}%**。

原始整数计数的 Pearson r 为 **{counts.raw_pearson.min():.6f}–{counts.raw_pearson.max():.6f}**，文库 assigned fragments 比值为 **{counts.library_ratio.min():.6f}–{counts.library_ratio.max():.6f}**。人源部分 small RNA 文库存在明显的高丰度基因分配差异，不能将 log 相关较高视为整数计数精确复现；逐基因差异及主要贡献基因列于下文。
"""
    sections=[intro,table(pd.DataFrame(a['candidate_summary'])),
        f"执行完整性：**{'通过' if a['execution_complete'] else '未通过'}**；全部整数计数逐项一致：**{'达到' if a['exact_count_reproduction_all_samples'] else '未达到'}**；两个 ncRNA 候选集合精确一致：**{'达到' if a['exact_ncrna_set_reproduction'] else '未达到'}**。相关系数、交集、召回率和精确率为实测结果，不把高相关解释为逐项相同，也未事后设定容差来宣告通过。",
        '候选以补充表 GeneID 标记为原始集合，以 fresh DESeq2 为复现集合。small 阈值为 log2FC>2、原始 p<0.05；ncRNA 在作者 GeneType 可注释基因范围内排除 protein_coding 和 pseudogene 类别。双方基因全集另行比较，未知 GeneType 的额外基因不直接认定为 ncRNA。',
        table(sets[(sets['mode']=='fresh') & sets['set'].isin(['all-RNA-author-flag','ncRNA-author-flag'])]),
        '**设计范围：** 两个 small RNA 对比具有全部原始文库。正文 total 的 HRP-ER 对 APEX2-ERM 需要额外 ERM 对照；GSE227266 total 对照实际为 input。本工作区单独提供 total 富集后对 input 诊断分析，不能将其当作正文 295 条富集、25 条耗竭的复现。ER 近邻富集表征 RNA 定位；糖基化状态需糖链特异证据。',
        '## 2. 输入和样本',
        '原始只读路径：/mnt/raid/wutian/project/GlycoRNA_pipeline/rawdata/newdata-ER-RNA/23-AcsBiochem-MERR-HRP-seq。本次只读取该输入、必要共享参考和软件以及本工作区，没有读取其他执行类似任务的并行文件夹内容。',
        experiment_design(),
        table(samples[['GSM','run','cohort','group','replicate','count_column','ena_spots']]),
        '完整样本元数据、FASTQ 两端 URL、MD5、文件字节数和 bases 见 [samples.tsv](main/config/samples.tsv)。输入包括主文 PDF、SI 方法 PDF、GEO SOFT、28 个 FASTQ、GEO 两个 counts XLSX、SI 两个统计 XLSX。保留 SRR/GSM、计数列名和带版本 GeneID；验证样本顺序、唯一标识及一对一合并，不合并生物重复。',
        """## 3. 文献依据和实际参数

| 步骤 | 文献/GEO 方法 | 本次执行 |
|---|---|---|
| 建库 | NEBNext Ultra II RNA；PE150；HiSeq X Ten | 成对处理全部 reads |
| 接头 | Cutadapt 1.18，序列和完整 CLI 未公开 | Cutadapt 5.2；R1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCA；R2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT；-e 0.1 -O 3；不另加质量或长度过滤 |
| 人参考 | GRCh38.p13、GENCODE v38 | release_38 官方 primary assembly FASTA 和完整 v38 GTF |
| 大鼠参考 | Rnor_6.0、Ensembl 104 chr GTF | release-104 toplevel FASTA 和 Rnor_6.0.104.chr.gtf |
| 比对 | hisat2 -p 20 -x INDEX -1 CLEAN1 -2 CLEAN2 | HISAT2 2.2.1；新建 genome-only 索引；默认打分、多重比对及 seed；无 strandness 或额外 splice sites |
| 排序 | samtools sort -n | samtools 1.24；逐文库 name-sorted BAM |
| 计数 | htseq-count -s no -f bam | HTSeq 2.1.2；显式 -r name -m union -t exon -i gene_id -a 10 --nonunique none |
| 差异 | DESeq2 1.34.0 | DESeq2 1.50.2；~condition；Wald；默认 size factors/dispersion/Cook 处理；不做额外 shrinkage 或低计数预筛选 |
| small 阈值 | log2FC>2、pvalue<0.05 | 严格使用 raw p；另保留 padj，不用它替代论文筛选 |
| total 正文阈值 | log2FC>4、padj<0.05，ER 对 ERM | 缺 ERM 对照；total 对 input 另列，不能检验该正文集合 |

GEO SOFT 给出 HISAT2、name-sort、HTSeq 核心命令；SI S9 给出版本、参考和 FPKM 流程。参数见 [parameters.json](main/config/parameters.json)，官方 URL 见 [references.tsv](main/config/references.tsv)。参考本地校验文件在 reference/，记录下载大小、SHA256 和全 gzip CRC。

接头选择是对未公开参数的显式补全，使用建库体系对应的标准 NEBNext/Illumina read-through 接头。每端前 10,000 条原始 reads 的 AGATCGGAAGAGC 命中数见 [input-audit.tsv](main/01-preprocess/result/input-audit.tsv)；全量剪切比例和匹配长度由 Cutadapt JSON 记录。没有依据作者差异结果调节接头、筛选阈值或对比方向。

当前 pysam 0.24.1 的短读段质量字符串接口可偶发返回无效 ASCII；BAM 数值 PHRED 和 SAM 输出一致。htseq-safe-quality.py 仅将数值 PHRED 确定性转换为 ASCII，透传全部其他字段，调用安装的 HTSeq 计数逻辑；不丢弃任何记录、不改变 MAPQ 阈值或计数规则。单碱基、双碱基及150bp质量转换100次重复检查与六类paired计数边界均通过，标准/适配计数逐字节相同。比对命令使用工作区相对路径，修复 HISAT2 Perl 包装脚本对含空格绝对路径的拆分。

软件均来自 glycorna。HISAT2 用 mamba 从已有 Conda 缓存安装；HTSeq 在 mamba 网络失败后使用环境内 pip 安装。具体版本、Conda/pip 快照见 main/config/；R sessionInfo 在结果目录。共享存储拥塞时采用 FIFO 和 aligned direct I/O 写出完整字节流，只改变存储方式；空、非整块、整块和跨块的字节等价校验见 direct-io-validation.json。

## 4. 重复执行

在本工作区运行以下命令；修改科学参数应使用新运行目录，避免沿用旧完成标记。每个完成标记只在对应步骤成功后产生。

~~~bash
source /mnt/raid/wutian/miniconda3/etc/profile.d/conda.sh
conda activate glycorna
cd "/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp/6.1sol - 23-AcsBiochem-MERR-HRP-seq"
python main/02-align-count/script/prepare-reference.py
# 可恢复的分段下载入口，适用于中断或限速：
python main/02-align-count/script/download-buffered.py --threads 16
python main/01-preprocess/script/run-pipeline.py audit --workers 4
python main/01-preprocess/script/run-pipeline.py trim --workers 4
python main/01-preprocess/script/run-pipeline.py reference --workers 2
python main/01-preprocess/script/run-pipeline.py align --workers 4
python main/01-preprocess/script/run-pipeline.py count --workers 4
python main/01-preprocess/script/run-pipeline.py qc
python main/01-preprocess/script/summarize-preprocessing.py
python main/02-align-count/script/check-count-boundaries.py
python main/03-differential-compare/script/prepare-tables.py author
Rscript main/03-differential-compare/script/fit-deseq2.R "$PWD" author
python main/03-differential-compare/script/prepare-tables.py fresh
Rscript main/03-differential-compare/script/fit-deseq2.R "$PWD" fresh
python main/03-differential-compare/script/compare-results.py
python main/03-differential-compare/script/summarize-rna-types.py
python main/03-differential-compare/script/write-report.py
~~~

常规入口 --workers 4；本次为缩短共享磁盘等待，独立文库批次并发峰值最多 11 个（各文库锁防重复），HISAT2 总线程上限约 220，低于256逻辑核。Cutadapt 每文库 8 线程；HISAT2 每文库 20 线程；sort 常规初始4线程/3G；5个达到spill阈值的人源文库恢复运行采用2个工作线程/每线程16G（总预算约48G/文库），避免共享磁盘临时块拥塞；HTSeq 单文库单进程；DESeq2 串行。全部输出保留本工作区，来源文件保持只读。

## 5. 计数与归一化比较
""",
        table(qc[['run','sample','raw_pairs','hisat2_alignment_pct','assigned_fragments','assigned_fraction']]),
        'assigned_fraction 以原始 read pairs 为分母；HISAT2 overall alignment rate 是工具报告的 read 端比对比例，两者不是同一指标。HTSeq 各特殊分类及接头剪切比例见 processing-qc.tsv。FastQC 的 WARN/FAIL 是模块诊断，不代表文件损坏或任务失败；小 RNA 文库的短插入、重复序列和非均匀碱基组成需结合实验设计解释。全部 56 份报告和逐模块状态表均保留。',
        table(adapter_ranges),
        '上表 min/max 是各 FASTQ 中 FastQC 接头曲线峰值的跨文件范围，单位为百分比。去接头后 Illumina Universal Adapter 大幅下降；Adapter Content 模块仍有 5 FAIL、6 WARN，剩余主要是 PolyG，非漏掉全部 Illumina 接头。所有原始/处理后文件的逐碱基质量、每条序列质量、N 含量和基础统计均 PASS。为保持文献所述流程，本次没有追加未公开的 polyG 或质量过滤；完整模块状态与接头曲线摘要在预处理结果目录。',
        table(counts[['sample','original_assigned','fresh_assigned','library_ratio','exact_count_fraction','exact_active_fraction','raw_pearson','log2p1_pearson','active_log2p1_pearson']]),
        '按完整 GeneID 对齐共享基因，同时独立报告双方基因全集差异。exact_count_fraction 包括双方零值；exact_active_fraction 排除双方均为零的基因。完整表另含 Spearman、FPKM 相关及每基因差值，避免用大量零值掩盖非零基因差异。',
        '原始计数 Pearson 最低文库 '+str(worst_sample)+' 的前5个绝对计数差异如下。该排序以计数绝对差确定；全部14文库各前20项见 largest-count-differences.tsv。这些数据定位差异集中在哪些基因，不能单凭差异表确定具体由哪个未公开参数或软件行为造成。',
        table(largest[largest['sample'].eq(worst_sample)].head(5)),
        table(pd.DataFrame(a['universes'])),
        'FPKM=counts×10^9/(SI 中 Ensembl 104 transcript length×本次文库 assigned fragments)。使用共同长度表隔离计数影响，缺失或非正长度保留 NA；保存 log2(FPKM+1) 相关矩阵。此处显式实现常规 FPKM 公式，未安装 scater，也未替换为 TPM。原文没有独立 FPKM 矩阵，比较对象为作者 counts 和 fresh counts 推导的 FPKM；这不等同于独立验证作者 scater 运行细节。',
        '## 6. 差异分析和候选验收',
        '先用 GEO 作者计数重新拟合两个 small 对比，隔离统计拟合与上游差异：',
        table(pd.DataFrame(baseline)),
        '作者计数重跑复现全部富集 RNA 及 ncRNA 集合，log2FC 差异接近数值精度。该基线不代替从 FASTQ 处理。',
        table(de),
        'fresh 和原表逐基因比较保留 log2FC、raw p、padj、效应方向、效应量误差和 -log10(p) 相关。集合以作者 flags 为主要基准，另报告重新应用原表阈值的结果。所有新增、缺失候选及其统计量均可在 ncRNA 比较表追溯。',
        '以下为作者集合中本次未通过原始筛选阈值的 ncRNA，直接列出两套效应量和 p 值，便于区分效应量跨界、显著性跨界及 NA；新增候选保留在完整候选并集表。',
        table(missing[['species','GeneID','GeneName','small_log2FC','small_pvalue','log2FoldChange','pvalue','fresh_threshold_status']]),
        '人源另输出“作者 total-positive 与 fresh-small”的交集，作为外部 total 注释；因 total 端缺 ERM 对照，不能宣称正文 22 条交集的两个条件均已从头复现。Y、vault、U、snoRNA 可由 GeneName 定位。本文检验 ER 近邻富集，不能直接充当已确认 glycoRNA 标签。',
        '差异来源应结合本次实际指标评估：未公开的 Cutadapt 完整 CLI、原始索引 FASTA 范围和构建方式、版本默认值以及 multimapping/read-through 边界处理均会影响整数计数。本次未为追求一致率调参；候选不一致时用逐基因 log2FC/p 检查阈值边界，不只比较总数。',
        '### total RNA 对 input 的诊断分析',
        table(diagnostic),
        '上表使用 log2FC>4 或 <-4 且 padj<0.05，仅用于描述公开的 enriched/input 文库；对照身份与正文不同，因此不以 295/25 作为该对比的验收目标。author/fresh 两套 DESeq2 完整结果、标准化计数和 size factors 均可追溯。',
        rna_distribution(),
        """## 7. 交付索引

| 位置 | 内容 |
|---|---|
| main/config/ | 样本、参数、参考 URL、软件环境快照 |
| main/01-preprocess/data/ | 全部重新去接头 FASTQ |
| main/01-preprocess/result/ | 输入校验、Cutadapt JSON、FastQC 和 MultiQC |
| main/02-align-count/data/ | 全部 name-sorted BAM |
| main/02-align-count/result/ | HTSeq counts、flagstat、完成标记 |
| reference/ | 官方参考、校验、新建 HISAT2 索引 |
| main/03-differential-compare/result/ | fresh/author counts、DESeq2、FPKM、比较与验收 |
| main/03-differential-compare/figure/ | 计数、效应量与 volcano 图 |
| logs/ | 下载、执行、工具参数、警告与恢复日志 |
| docs/PROCESS.md | 追加执行记录 |

优先阅读：[验收汇总](main/03-differential-compare/result/acceptance-summary.json)、[逐文库 QC](main/03-differential-compare/result/processing-qc.tsv)、[集合比较](main/03-differential-compare/result/candidate-set-agreement.tsv)、[人 ncRNA](main/03-differential-compare/result/human.ncrna-candidate-comparison.tsv)、[大鼠 ncRNA](main/03-differential-compare/result/rat.ncrna-candidate-comparison.tsv)。

![计数一致性](main/03-differential-compare/figure/count-agreement.png)

![差异分析比较](main/03-differential-compare/figure/differential-agreement.png)

验收分别检验执行完整性、数值一致性、设计可识别性。执行完整性由校验、14 个完成文库及 fragment 守恒判断；数值一致性报告实际指标，相关高不能替代逐整数一致；设计识别性明确缺 ERM 对照。generated data、索引、BAM、图和日志保留本地并排除出 Git，脚本、参数和文档可版本管理。
"""]
    report=(NL+NL).join(sections)
    report=report.replace('## 4. 重复执行',alignment_and_quantification()+NL+NL+'## 4. 重复执行',1)
    (ROOT/'README.md').write_text(report,encoding='utf-8')

if __name__=='__main__':
    main()
