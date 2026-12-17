# 分析流程选择

12 套流程对应不同的实验问题。应根据捕获化学、比较设计和原生证据单位选择流程。

| 流程 | 路线 | 生物学对象 | 主要证据 |
| --- | --- | --- | --- |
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

## 选择规则

1. 按捕获方法选择流程，不只按测序平台。
2. 保留原生条件和匹配对照。
3. 仅当实验支持 RT-stop 位点证据时使用 GlycoRNA RT-stop mapping。
4. 使用 RNA 级流程获得 gene、transcript 或精确序列证据。
5. 原生方法在 cohort 内归一化或比较时，保持 cohort 分开。

## 核心物种

wheel 内规划合同覆盖：

`human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast`、`arabidopsis`。

因此，12 套流程共有 84 个核心流程/物种规划组合。准确 assembly 与来源角色矩阵见
[支持物种与数据源](../support-matrix.md)。

其他物种使用 `custom` 或 `auto-build`。Surface-FISHseq、MERR HRP-seq、
AMOUR、SCOOPS-seq 和 GalNAz-ONT glycoRNA profiling 可从官方 Ensembl
元数据规划非核心参考。跨数据库流程在同一非核心物种下需要完整显式来源 YAML。
