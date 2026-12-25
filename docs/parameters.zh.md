# 参数与样本角色

先确定样本设计，再选择流程参数。`glycornascout catalog --json` 会列出每个流程
稳定的 `public_id` 和显示名称。命令行 `--workflow` 和 YAML 的 `workflow` 均可填写
任一完整值。

<a id="sample-fields"></a>

## 样本字段

`samples` 中每一行代表一个独立测序文库。同一文库的技术 Run 写在该行的 FASTQ 路径
列表中，不增加独立重复。

- `sample_id`：该文库唯一且可用于路径的标签。
- `condition`：流程要求的实验条件，例如 `Input`、`WGA`、`input` 或 `enriched`。
  AMOUR、SPCgRNA 和 TnORNA 在部分情况下可以自动推断。
- `group`：比较单位或独立实验组。原生流程在组内比较或归一化时，同组文库会一起
  处理。旧字段 `cohort` 仍可作为别名读取。
- `replicate`：同一组、同一条件下的生物文库标签；省略时由运行时分配。
- `fastq1` / `fastq2`：单端读段或 R1/R2 路径。双端文库的 R1 和 R2 列表须按技术
  Run 顺序一一对应。
- `template_role`：流程能够推断角色时可省略；否则填写该流程要求的角色或 `assay`。
  下表列出的是文献中的示例角色，不是新研究必须使用的样本数。

全部字段见[输入结构](input-schema.zh.md)，各流程的实验设计见
[流程选择指南](workflows/index.zh.md)及对应流程页。General Pipeline 的 RNA 级
配置见 [General Pipeline](workflows/general-pipeline.zh.md)。

<a id="minimal-example"></a>

## 最小示例

以下已核实的双文库 WGA 配置说明字段之间的关系。使用时请替换路径，并按所选流程
设置参数和样本设计。

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
samples:
  - sample_id: pMN_Input
    condition: Input
    group: pMN
    replicate: "1"
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: results/pmn-wga
threads: 8
execute: true
```

<a id="workflow-tables"></a>

## 流程参数表

下表列出各文献流程的示例角色、参数可选值和默认值。角色名来自原始文献，只作示例，
不代表所有研究都使用相同样本数。General Pipeline 的参数和样本模式见其流程页。

## GlycoRNA RT-stop mapping

- Route：`site`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `SRR10075164` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075165` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075166` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075167` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075168` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075169` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075170` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075171` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `log2fc_strict_threshold` | number | `1` | [0.0, 20.0] | results | 选择 log2 fold 严格高于该阈值的 repeat、tRNA 和 genome 来源位点。 |
| `mapq` | choice | `30` | `30`、`42` | mapping | 用于统计 RT-stop 的最低比对质量。 |
| `pseudocount` | number | `0.001` | [1e-06, 100.0] | statistics | 在 log2 fold 计算前给分子和分母加入该 RPM pseudocount。 |
| `quality_percent` | integer | `80` | [1.0, 100.0] | quality | 必须通过 Phred 阈值的碱基百分比。 |
| `quality_phred` | integer | `25` | [0.0, 40.0] | quality | 序列折叠前的 FASTX 碱基质量阈值。 |

## Surface-FISHseq

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `PP_1_9799` | `Test` | Surface-FISHseq | paired-end |
| `PN_C2_9799` | `Control` | Surface-FISHseq | paired-end |
| `PN_C1_9799` | `Control` | Surface-FISHseq | paired-end |
| `PN_1_9799` | `Control` | Surface-FISHseq | paired-end |
| `MT_3_730` | `Control` | Surface-FISHseq | paired-end |
| `MT_2_575` | `Control` | Surface-FISHseq | paired-end |
| `MT_1_561` | `Control` | Surface-FISHseq | paired-end |
| `MP_3_730` | `Test` | Surface-FISHseq | paired-end |
| `MP_2_575` | `Test` | Surface-FISHseq | paired-end |
| `MP_1_561` | `Test` | Surface-FISHseq | paired-end |
| `FN_1_561` | `Control` | Surface-FISHseq | paired-end |
| `FP_1_575` | `Test` | Surface-FISHseq | paired-end |
| `FN_2_561` | `Control` | Surface-FISHseq | paired-end |
| `FP_2_575` | `Test` | Surface-FISHseq | paired-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `pbmc_alpha` | number | `0.15` | [1e-06, 1.0] | statistics | DESeq2 独立过滤和候选筛选使用的 FDR 阈值。 |
| `pbmc_log2fc` | number | `1` | [0.0, 20.0] | results | Test 相对 Control 的最小 log₂ 倍数变化。 |
| `trim_window_quality` | integer | `15` | [0.0, 40.0] | quality | Trimmomatic 四碱基窗口的平均 Phred 截断值。 |

## MERR HRP-seq

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `SRR23851082` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851083` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851085` | `label_input` | MERR-HRP-seq | paired-end |
| `SRR23851073` | `label_input` | MERR-HRP-seq | paired-end |
| `SRR23851074` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851075` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851077` | `control_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851078` | `control_enriched` | MERR-HRP-seq | paired-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | paired reads 的最大 adapter 错误比例。 |
| `adapter_overlap` | integer | `3` | [1.0, 30.0] | quality | paired reads 的最小 cutadapt overlap。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |
| `small_log2fc` | number | `2` | [1e-06, 20.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |
| `total_log2fc` | number | `4` | [1e-06, 20.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |

## SPCgRNA (N-glycoRNA)

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `SRR30750802` | `cancerous` | SPCgRNA-N-glycoRNA | single-end |
| `SRR30750801` | `paracancerous` | SPCgRNA-N-glycoRNA | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | cutadapt adapter 最大错误比例。 |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | cutadapt adapter 最小 overlap。 |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | 展示至少一个样本中高于该阈值的正计数 RNA 身份。 |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Trimmomatic 和 cutadapt 保留的最短 read 长度。 |

## WGA glycoRNA profiling

- Route：`rna`
- 示例物种：`mouse`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `pMN_Input` | `Input` | WGA-glycoRNA-profiling | single-end |
| `pMN_WGA` | `WGA` | WGA-glycoRNA-profiling | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `counts_per_library` | integer | `30` | [0.0, 1000000.0] | statistics | 保留总 count 严格大于该值与实际独立文库数乘积的序列。两个文库默认使用 >60；技术 Run 和配对端不增加文库数。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 使用单侧右尾 Fisher 检验选择 glycoRNA 富集候选；BH 覆盖每个匹配 capture/Input 比较中的全部保留序列。 |
| `rpm_fold` | number | `4` | [1.0, 1000.0] | results | 要求 capture/Input RPM fold 至少达到该值，包括通过 Fisher/BH 的 zero-Input 序列。 |
| `seed_length` | integer | `18` | [4.0, 32.0] | mapping | ncRNA 和 genome alignment 的 seed 长度。 |
| `seed_mismatches` | integer | `0` | [0.0, 1.0] | mapping | 每个 Bowtie2 seed 允许的 mismatch 数。 |

## GalNAz-ONT glycoRNA profiling

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `SRR29728903` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728911` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728914` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728918` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728917` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728906` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728915` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728919` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728907` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728920` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728912` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728916` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 原生 edgeR transcript 检验的 Web candidate 截断值。 |
| `log2fc` | number | `4` | [0.0, 20.0] | results | 从原生 nonzero-filter edgeR transcript 结果中选择 Web candidate。 |
| `min_count` | number | `1` | [0.0, 1000.0] | statistics | 原生敏感性分支中的最小 count。 |
| `secondary` | integer | `100` | [1.0, 1000.0] | mapping | map-ont 中允许的最大 secondary transcript alignment 数。 |

## rPAL-seq

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `1i` | `Input` | rPAL-seq | single-end |
| `1p` | `IP` | rPAL-seq | single-end |
| `1h` | `Control` | rPAL-seq | single-end |
| `2i` | `Input` | rPAL-seq | single-end |
| `2p` | `IP` | rPAL-seq | single-end |
| `2h` | `Control` | rPAL-seq | single-end |
| `3i` | `Input` | rPAL-seq | single-end |
| `3p` | `IP` | rPAL-seq | single-end |
| `3h` | `Control` | rPAL-seq | single-end |
| `4i` | `Input` | rPAL-seq | single-end |
| `4p` | `IP` | rPAL-seq | single-end |
| `4h` | `Control` | rPAL-seq | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `12` | [1.0, 30.0] | quality | 最终 adapter clipping pass 的 overlap。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 要求 IP/Input 和校正后 IP/Control contrast 达到调整显著性。 |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | 双 contrast candidate call 要求 IP/Input log2 fold 高于该阈值。 |
| `umi_iterations` | integer | `30` | [1.0, 200.0] | statistics | abundance-weighted UMI assignment 的最大迭代数。 |
| `umi_tolerance` | number | `0.001` | [1e-06, 0.1] | statistics | abundance-weighted UMI assignment 的收敛容差。 |

## TnORNA (Tn-type O-glycoRNA)

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `SRR30750800` | `cancerous` | TnORNA-Tn-type-O-glycoRNA | single-end |
| `SRR30750799` | `paracancerous` | TnORNA-Tn-type-O-glycoRNA | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | cutadapt adapter 最大错误比例。 |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | cutadapt adapter 最小 overlap。 |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | 展示至少一个样本中高于该阈值的正计数 RNA 身份。 |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Trimmomatic 和 cutadapt 保留的最短 read 长度。 |

## SCOOPS-seq

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `Input_WT_rep1` | `Input_WT` | SCOOPS-seq | paired-end |
| `Input_WT_rep2` | `Input_WT` | SCOOPS-seq | paired-end |
| `Input_KO_rep1` | `Input_KO` | SCOOPS-seq | paired-end |
| `Input_KO_rep2` | `Input_KO` | SCOOPS-seq | paired-end |
| `SCOOPS_WT_rep1` | `SCOOPS_WT` | SCOOPS-seq | paired-end |
| `SCOOPS_WT_rep2` | `SCOOPS_WT` | SCOOPS-seq | paired-end |
| `SCOOPS_KO_rep1` | `SCOOPS_KO` | SCOOPS-seq | paired-end |
| `SCOOPS_KO_rep2` | `SCOOPS_KO` | SCOOPS-seq | paired-end |

普通提交可省略 `template_role`，将至少一个 `Input` 和一个 `SCOOPS` 样本
设为同一 `group`。上表是冻结的历史示例角色。任务内全部文库共同参与
median-of-ratios 归一化；各组仅对本组的 Input 和 SCOOPS 文库应用
`log2fc` 与 `replicate_count`。

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `log2fc` | number | `2` | [0.0, 20.0] | results | 组内 SCOOPS 相对 Input 的最低 log₂ 富集倍数。 |
| `replicate_count` | number | `32` | [0.0, 10000.0] | results | 组内每个 SCOOPS 文库的归一化计数都必须超过该值。 |

## AMOUR

- Route：`rna`
- 示例物种：`mouse`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `SRR27407669` | `surface` | AMOUR | single-end |
| `SRR27407668` | `surface` | AMOUR | single-end |
| `SRR27407672` | `surface` | AMOUR | single-end |
| `SRR27407671` | `surface` | AMOUR | single-end |
| `SRR27407675` | `surface` | AMOUR | single-end |
| `SRR27407674` | `surface` | AMOUR | single-end |
| `SRR27407678` | `surface` | AMOUR | single-end |
| `SRR27407677` | `surface` | AMOUR | single-end |
| `SRR27407681` | `surface` | AMOUR | single-end |
| `SRR27407680` | `surface` | AMOUR | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `fragment_mean` | integer | `30` | [1.0, 1000.0] | mapping | single-end Kallisto 定量使用的平均 fragment 长度。 |
| `fragment_sd` | integer | `10` | [1.0, 1000.0] | mapping | single-end Kallisto 的 fragment 长度标准差。 |
| `tpm` | number | `50` | [0.0, 1000000.0] | results | 选择 cohort 内至少一个重复高于该 TPM 的 transcript。 |

## Large-EV glycoRNA profiling

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `input-1` | `input` | Large-EV-glycoRNA-profiling | single-end |
| `input-2` | `input` | Large-EV-glycoRNA-profiling | single-end |
| `enriched-1` | `enriched` | Large-EV-glycoRNA-profiling | single-end |
| `enriched-2` | `enriched` | Large-EV-glycoRNA-profiling | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `8` | [1.0, 30.0] | quality | linker 或 Illumina adapter 匹配的最小 overlap。 |
| `log2fc` | number | `2.5` | [0.0, 20.0] | results | 原生 edgeR Up calls 的正向 log2 fold 阈值。 |
| `minimum_length` | integer | `15` | [10.0, 100.0] | quality | 文库特异 adapter clipping 后的最短 read 长度。 |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | 原生 Up 和 Down 调控标签的原始 P-value 截断值。 |

## VEGF-A165 RNA capture

- Route：`rna`
- 示例物种：`human`

### 文献示例角色

| 模板角色 | 条件 | 公开实验 ID | 布局 |
| --- | --- | --- | --- |
| `input-1` | `input` | VEGF-A165-RNA-capture | single-end |
| `input-2` | `input` | VEGF-A165-RNA-capture | single-end |
| `input-3` | `input` | VEGF-A165-RNA-capture | single-end |
| `control-1` | `control` | VEGF-A165-RNA-capture | single-end |
| `control-2` | `control` | VEGF-A165-RNA-capture | single-end |
| `control-3` | `control` | VEGF-A165-RNA-capture | single-end |
| `vegf-1` | `vegf` | VEGF-A165-RNA-capture | single-end |
| `vegf-2` | `vegf` | VEGF-A165-RNA-capture | single-end |
| `vegf-3` | `vegf` | VEGF-A165-RNA-capture | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `5` | [1.0, 30.0] | quality | 最终 adapter clipping pass 的 overlap。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 要求 IP/Input 和校正后 IP/Control contrast 达到调整显著性。 |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | 双 contrast candidate call 要求 IP/Input log2 fold 高于该阈值。 |
