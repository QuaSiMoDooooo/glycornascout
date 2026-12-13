# Python API

## 创建客户端

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
```

默认客户端会解析 wheel 随包运行时，不需要 Web 应用源码或 pipeline 路径。
开发 package 时仍可传入 `RuntimePaths` 或外部开发根目录，但第三方安装流程不需要
这些参数。

## 随包示例

`example()` 从 wheel 中展开带固定 checksum 的 WGA 公开结果：

```python
root = client.example("quickstart-result")
repository = client.results(root)
assert len(repository.candidates()) == 39
```

目标目录必须是新目录或空目录。该操作不发现原生运行时、不访问网络，也不启动子进程。

## 鉴定

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout()
config = load_analysis_config("analysis.yml")
result = client.identify(config)

print(result.candidates)
print(result.evidence)
print(result.annotations)
print(result.report)
```

在 YAML 中设置 `execute: false`，或通过
`model_copy(update={"execute": False})` 创建副本，可只生成计划。
只有除执行状态外的完整合同都相同时，已有计划目录才能升级为执行。

## 参考规划

`reference_plan()` 只写入 `config.json` 和 `effective.json`。它不发现运行时、
不访问网络，也不写来源模板。

```python
plan = client.reference_plan(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
)
print(plan.as_dict())
```

`allow_network=False` 会写入两个计划文件：

```python
offline_plan = client.reference_plan(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
    allow_network=False,
)
```

## 参考构建

```python
receipt = client.reference_build(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
    action="build",
)
```

离线重建时，请提供显式来源规格，或复用之前写入的
`<out>/auto-build.yml`：

```python
receipt = client.reference_build(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
    action="build",
    spec_file="/path/to/reference-output/auto-build.yml",
    allow_network=False,
)
```

离线模式会校验本地来源身份和 checksum。缓存缺失时抛出 `ReferenceError`，
不会回退到网络。

## 导出与工具

`export()`、`blast()`、`secondary_structure()` 和 `motif()` 均接受
`execute=False` 与 `plan_dir=...`。规划模式只写入两个计划 JSON，并返回
JSON 安全摘要。

### 导出

```python
output = client.export(
    result="/path/to/result",
    kind="candidates",
    output="/path/to/candidates.tsv",
)
```

支持的类型：

- TSV：`candidates`、`evidence`、`samples`、`alignment`；
- JSON：`annotations`、`distribution`、`reproduction`；
- 原生归档：`native`。

### BLAST

```python
receipt = client.blast(
    query="query.fa",
    target="target.fa",
    output_dir="/path/to/blast",
)
```

### 二级结构

```python
receipt = client.secondary_structure(
    query="query.fa",
    target="representative-rna.fa",
    output_dir="/path/to/structure",
)
```

Python API 显式接收选定的 target FASTA。需要从已完成结果生成 target 时，先导出或
准备精确候选序列或完整代表 RNA。CLI 提供
`--result`、`--rna-id` 和 `--sequence-scope` 的结果联动入口，详见
[下游工具](tools.md)。

### 位点级 motif

```python
site_plan = client.motif(
    workflow="GlycoRNA RT-stop mapping",
    species="human",
    sequences="sequences.fa",
    sites="sites.tsv",
    output_dir="motif-site",
    execute=False,
)
```

### RNA 级 motif

```python
rna_plan = client.motif(
    motif_mode="rna",
    species="human",
    positive_fasta="positive.fa",
    control_fasta="control.fa",
    motif_annotations="annotations.tsv",
    output_dir="motif-rna",
    execute=False,
)
```

位点级与 RNA 级输入形式互斥。RNA 执行器会在每组内按完全相同序列去重，并要求
每组至少保留 5 条不同序列。

## 结果

```python
repository = client.results("/path/to/result")
alignment = repository.export_table("alignment", "/path/to/alignment.tsv")
annotations = repository.export_artifact(
    "annotations",
    "/path/to/annotations.json",
)
```

结果仓库使用与客户端相同的运行时选择。

## doctor

```python
checks = client.doctor()
failed = [row for row in checks if row["status"] != "ok"]
```

每行包含稳定名称、状态、详情和修复指引。

## 公开模型与实现

::: glycornascout.api.GlycoRNAScout

::: glycornascout.config.AnalysisConfig

::: glycornascout.config.ReferenceConfig

::: glycornascout.config.ReferenceBuildConfig

::: glycornascout.config.ExportConfig

::: glycornascout.config.ToolConfig

::: glycornascout.config.MotifConfig

::: glycornascout.config.SampleConfig

::: glycornascout.task_plan.OperationPlan

::: glycornascout.engine.AnalysisResult

::: glycornascout.results.ResultRepository

::: glycornascout.autobuild.AutoBuildManager

::: glycornascout.autobuild.AutoBuildPlan

::: glycornascout.ensembl_autobuild.EnsemblOnlyBuilder

::: glycornascout.ensembl_autobuild.EnsemblGenome

::: glycornascout.prepared_roles.PreparedRoleBuilder

::: glycornascout.tools.BlastTool

::: glycornascout.tools.SecondaryStructureTool

::: glycornascout.tools.MotifTool
