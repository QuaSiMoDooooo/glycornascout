# 分析流程选择

先看实验问题。新的 RNA 级富集或丰度研究可使用 General Pipeline；实验对应某篇文献的
捕获方法和原有统计证据时，从 12 套文献流程中选择。

- **General Pipeline** 可在 `enrichment_comparison` 模式下比较 `input` 与
  `enriched` 文库，也可在 `abundance_detection` 模式下测量 Input 文库的 RNA
  丰度。默认预处理不裁剪，也不捕获 UMI。见
  [General Pipeline](general-pipeline.zh.md)。
- **文献流程**保留各自的预处理、归一化、统计方法和统计证据。可在下表选择。

<a id="workflow-table"></a>

| 流程 | 路线 | 生物学对象 | 主要证据 |
| --- | --- | --- | --- |
| [General Pipeline](general-pipeline.md) | RNA | RNA 级富集或丰度 | Input/Enriched Fisher/BH 比较，或 Input-only 丰度 |
| [GlycoRNA RT-stop mapping](glycorna-rt-stop-mapping.md) | site | RNA 上的 RT-stop 位点 | 单碱基 RT-stop 坐标与支持度 |
| [Surface-FISHseq](surface-fishseq.md) | RNA | 细胞表面 RNA | 膜、FACS 或补骨脂素相关 RNA 富集 |
| [MERR HRP-seq](merr-hrp-seq.md) | RNA | ER 腔 RNA | HRP proximity 富集 |
| [SPCgRNA (N-glycoRNA)](spcgrna-n-glycorna.md) | RNA | N-糖基化小 RNA | 类别特异捕获丰度 |
| [WGA glycoRNA profiling](wga-glycorna-profiling.md) | RNA | glycoRNA 精确序列 | 纯化与匹配 Input 的 Fisher/BH 富集 |
| [GalNAz-ONT glycoRNA profiling](galnaz-ont-glycorna-profiling.md) | RNA | 外泌体 glycoRNA | 长读长 transcript 和 gene 差异丰度 |
| [rPAL-seq](rpal-seq.md) | RNA | 唾液酸糖基化 RNA | UMI-aware RNA/家族富集 |
| [TnORNA (Tn-type O-glycoRNA)](tnorna-tn-type-o-glycorna.md) | RNA | O-糖基化小 RNA | 类别特异捕获丰度 |
| [SCOOPS-seq](scoops-seq.md) | RNA | 硫酸乙酰肝素相关表面 RNA | 全任务文库共享归一化和组内阈值筛选 |
| [AMOUR](amour.md) | RNA | 细胞表面 RNA | 按细胞类型的原生 TPM 选择 |
| [Large-EV glycoRNA profiling](large-ev-glycorna-profiling.md) | RNA | 细胞外囊泡 glycoRNA | 保留链方向的 feature 和 gene 富集 |
| [VEGF-A165 RNA capture](vegf-a165-rna-capture.md) | RNA | VEGFA165 结合 RNA | 中心化 IP-control 富集 |

<a id="workflow-names"></a>

## 流程名称

`glycornascout catalog --json` 会列出每个流程稳定的 `public_id` 和便于阅读的
`display_name`。命令行 `--workflow` 和 YAML 的 `workflow` 均可填写任一完整值；
运行记录使用公开 ID。例如 `MERR-HRP-seq` 是公开 ID，`MERR HRP-seq` 是显示名称。

<a id="sample-design"></a>

## 样本设计与参数

每个流程页说明实验模型和主要证据。共享的[样本字段](../parameters.zh.md#sample-fields)、
[最小 YAML 配置](../parameters.zh.md#minimal-example)，以及各流程的默认值和可接受
范围，见[参数与样本角色](../parameters.zh.md)。表中的 SRR 角色是原始文献的历史
示例；新实验请按研究设计确定文库数。

<a id="selection-rules"></a>

## 选择规则

1. 同时按捕获方法和测序平台选择流程。
2. 保留该流程要求的实验条件和匹配对照。
3. 实验包含 RT-stop 位点证据时，选择 GlycoRNA RT-stop mapping。
4. 使用 RNA 级流程获得 gene、transcript 或精确序列证据。
5. 方法在组内归一化或比较时，保持各组分开。

<a id="core-species"></a>

## 核心物种

12 套文献流程为以下七个核心物种提供规划：

`human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast`、`arabidopsis`。

因此，12 套文献流程共有 84 个核心流程/物种组合；General Pipeline 增加同一组七个
核心物种，13 个公开流程合计 91 个组合。准确 assembly 与来源角色矩阵见
[支持物种与数据源](../support-matrix.zh.md)。

其他物种使用 `custom` 或 `auto-build`。General Pipeline、Surface-FISHseq、
MERR HRP-seq、AMOUR、SCOOPS-seq 和 GalNAz-ONT glycoRNA profiling 可从官方
Ensembl 元数据规划非核心参考。跨数据库流程在同一非核心物种下需要完整显式来源
YAML。
