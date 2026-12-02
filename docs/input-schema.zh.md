# 输入结构

## 分析 YAML

```yaml
schema_version: 1
workflow: cell24
species: mouse
reference:
  mode: prepared
samples:
  - sample_id: pMN_Input
    condition: Input
    cohort: pMN
    replicate: "1"
    template_role: pMN_Input
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    cohort: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
motif: null
output_dir: results/cell24-pmn
threads: 32
validate_fastq: true
execute: true
```

## 顶层字段

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `schema_version` | integer | 是 | 输入结构版本，当前为 `1` |
| `workflow` | string | 是 | 12 个流程 ID 之一 |
| `mode` | string | 否 | 根据流程路线推导并校验 |
| `species` | string | 是 | 核心物种、科学名或自定义物种 |
| `reference` | object | 是 | Prepared、custom 或 auto-build 参考 |
| `samples` | list | 是 | 原生样本角色实例 |
| `parameters` | object | 否 | 原生流程参数 |
| `motif` | object/null | 否 | 位点级流程的一站式 motif 分析 |
| `output_dir` | path | 是 | 新任务目录 |
| `threads` | integer | 否 | Snakemake 核心数，默认 32 |
| `runtime` | object | 否 | 显式原生运行时路径 |
| `validate_fastq` | boolean | 否 | 完整 FASTQ 校验，默认 true |
| `execute` | boolean | 否 | 设为 false 时只生成配置 |

## 样本字段

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `sample_id` | string | 是 | 唯一且路径安全的分析样本 ID |
| `condition` | string | 是 | 原生实验条件 |
| `cohort` | string | 否 | 实验来源组 |
| `replicate` | string | 否 | 独立重复标签 |
| `template_role` | string | 是 | 选定模板中的原生 assay 角色 |
| `fastq1` | path/list | 是 | 一个或多个 R1 技术文件 |
| `fastq2` | path/list | 否 | 与原生角色匹配的 R2 技术文件 |
| `assay` | string | 否 | 可选断言语义，按原生角色校验 |
| `metadata` | object | 否 | 附加设计元数据 |

## Motif 字段

`motif` 只用于 Cell21 等位点级流程。

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `methods` | list | 否 | `ame`、`fimo`、`streme` 的子集，默认三者全部运行 |
| `cohort` | string | 否 | 结果含多个 cohort 时必需 |
| `flank` | integer | 否 | 位点两侧碱基数，10-100，默认 25 |
| `max_per_label` | integer | 否 | 正例和对照窗口的最大采样数 |
| `reference_cache` | path | 否 | 复用任务基因组的 FAI 缓存 |
| `resource_directory` | path | 否 | 覆盖原生 motif 资源目录 |

## 文件命名

保留原始 FASTQ 文件名以及规范样本和 run accession。package 在标准化配置中保存任务内别名和关联。
