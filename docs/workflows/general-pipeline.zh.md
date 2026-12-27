# General Pipeline

需要 RNA 级富集比较或 Input-only 丰度分析，并能提供符合 rPAL 来源角色要求的参考
时，可使用 General Pipeline。若实验对应某篇文献的特定捕获设计，请从
[流程选择指南](index.zh.md)选择 12 套文献流程之一。

请选择分析模式，并提供 FASTQ 与兼容参考。General Pipeline 支持七个核心物种；其他
物种的 Ensembl 参考选项见
[非核心物种流程](../reference-auto-build.zh.md#ensembl)。

## 分析模式

- `enrichment_comparison`（默认）：每个实验组必须同时提供 `input` 和
  `enriched` 文库。比较采用合并精确右尾 Fisher 检验、独立 BH 校正、RPM
  fold change 和分数形式分子估计。
- `abundance_detection`：仅接受 `input` 文库，保留 count、RPM、TPM 和
  通过文库条件，不输出富集检验的 P/FDR。

单端与双端布局从输入文件自动推断；显式 `read_layout` 必须与输入一致。
双端分析使用 concordant pairs，每个 fragment 计一次。

## 预处理与执行版本

默认 `preprocessing_preset` 为 `none`，即不裁剪、不捕获 UMI。需要 rPAL
兼容流程时必须显式选择 `rpal-compatible`，对应两轮 Cutadapt 和 R1 5′
12-nt UMI。其他设置使用 `custom` 并提供显式预处理块。

新任务使用 `cutadapt-em-v2`。`cutadapt-em-v1` 与 `legacy-primary-v1`
读取历史保存结果；新提交使用 `cutadapt-em-v2`。默认 `em_max_iterations` 为
30，`em_tolerance` 必须严格位于 0 与 1 之间。

## 输入示例

```yaml
workflow: General Pipeline
species: mouse
reference:
  mode: custom
  root: /data/references/mouse-general
samples:
  - sample_id: input-1
    condition: input
    group: culture
    replicate: "1"
    fastq1: /data/fastq/input-1_R1.fastq.gz
  - sample_id: enriched-1
    condition: enriched
    group: culture
    replicate: "1"
    fastq1: /data/fastq/enriched-1_R1.fastq.gz
output_dir: /data/results/general-enrichment
threads: 8
execute: true
```

默认模式是 `enrichment_comparison`。进行丰度检出时设置
`quantification_mode: abundance_detection`，并只提供 `input` 文库。

## 运行

```bash
glycornascout identify --config general.yml --dry-run
glycornascout identify --config general.yml
```

首条命令带有 `--dry-run`，即使 YAML 中设置了 `execute: true`，也只写入
`config.json` 和 `effective.json`。次条命令不带 `--dry-run`，会正式执行分析。
只有在分析设置未变化时，才可在同一目录正式执行；任一输入、参考、流程或参数变化
都必须使用新目录。

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
result = client.identify("general.yml")
print(result.workflow, result.candidates, result.evidence)
```

## 参考来源

custom root 包含 `web-reference.json` 和该清单声明的来源文件；custom
bundle 是该目录的 ZIP。参考可使用 custom root、custom bundle 或包内参考
auto-build 路径。

General 的参考角色为 `transcripts`、`transcript_family`、`rna_metadata`、
`rna_coordinates` 和 `rna_catalog`。物种与角色矩阵见
[支持物种与数据源](../support-matrix.md)。

## 输出

完成的任务会写入 `analysis/public/` 和 `analysis/result/` 产物，包括
`candidates.tsv`、`evidence.tsv`、`qc.tsv`、`candidate-annotations.json`、
`rna-distribution.json`、`report.html`、`config.yaml`、`effective.json`、
`task-binding.json` 和 `glycornascout-run.json`。`task-binding.json` 记录输入
FASTQ 文件和本次 custom 参考的校验值；输入或参考内容变化时，命令会在改写任务
输出之前拒绝覆盖。
