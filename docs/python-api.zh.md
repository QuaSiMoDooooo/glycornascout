# Python API

Python API 适合在脚本、notebook 和自动化流程中调用。shell 命令见
[命令行](cli.zh.md)，对已完成结果运行 BLAST、二级结构或 motif 分析见
[下游工具](tools.zh.md)。

## 创建客户端

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
```

默认客户端会解析 wheel 随包运行时，不需要 Web 应用源码或 pipeline 路径。
开发 package 时仍可传入 `RuntimePaths` 或外部开发根目录，但第三方安装流程不需要
这些参数。

## 随包示例

`example()` 把 wheel 内的 WGA 公开结果写入新目录：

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

固定方法源遵循同一 `allow_network` 策略。对于人类 `GlycoRNA RT-stop mapping`，
离线重建需要随包携带的病毒过滤资源以及持久方法源缓存中已校验的 Dfam 4.0 条目；
缺失时会在编译前抛出 `ReferenceError`。

首次下载成功后，请保留 `auto-build.yml`、`auto-build.lock.yml`、
`source-download.json` 与完整 `source/` 目录。`AutoBuildManager` 在复用或离线重建前
会校验 workflow、规范化物种、assembly、完整 source ID 集合、provenance 记录和锁定
的 SHA-256。

## Motif 库准备

AME 和 FIMO 需要可选的 CISBP-RNA 2.00 motif 库。package 不随包分发，也不会自动
下载 CISBP-RNA 数据。请从官方
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面
获取 Build 2.00 的 RBP info 与 PFMs，并从合并 ZIP 或其解压目录准备本地物种缓存：

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
receipt = client.prepare_motif_library(
    "human",
    "/path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip",
)
```

可在本次调用中用 `cache_root="/path/to/motif-cache"` 覆盖默认缓存根目录。支持的物种为
`human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast` 和 `arabidopsis`。
返回字典包含 metadata motif 数、可用非空 motif 数、跳过的空 PWM 条目、来源身份、
内容 SHA-256 和准备路径。

准备好的缓存按物种和 release 隔离并使用内容寻址。非法输入或写入失败不会破坏已有
有效库。`motif()` 按以下顺序解析库：显式 `resource_directory`、已准备物种缓存、
可选的开发运行时目录。AME/FIMO 在所需库缺失或无效时，会在创建 Motif 输出目录前
抛出带 `motif-library prepare` 修复提示的 `ToolError`。`methods=("streme",)`
可运行无需库的纯 STREME 分析：

```python
streme_plan = client.motif(
    motif_mode="rna",
    species="human",
    positive_fasta="positive.fa",
    control_fasta="control.fa",
    methods=("streme",),
    output_dir="motif-streme",
    execute=False,
)
```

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

### 移动与迁移完整结果

schema-3 receipt 保存任务内相对路径，因此完整任务目录可以整体移动，无需改写公开产物：

```python
dry_run = client.migrate_results("/path/to/moved-task", dry_run=True)
receipt = client.migrate_results("/path/to/moved-task")
repository = client.results("/path/to/moved-task")
```

`migrate_results()` 在写入前校验完整 receipt 和全部封存文件。字节变化、文件缺失、
candidate ID 重复、evidence 或 annotation 引用未知 ID，以及路径越出任务目录都会被
拒绝。第一次正式迁移会把原 receipt 保存为
`.glycornascout-run.pre-relative-paths.json`。

## doctor

```python
checks = client.doctor()
failed = [row for row in checks if row["status"] != "ok"]
```

每行包含稳定名称、状态、详情和修复指引。

## Bootstrap

`bootstrap_plan()` 在不修改文件系统的前提下解析三套环境工具计划：

```python
plan = client.bootstrap_plan("~/.local/share/glycornascout")
print(plan.as_dict())
```

`bootstrap(..., execute=True)` 执行与 CLI 相同的 receipt-backed 生命周期：

```python
result = client.bootstrap(
    "~/.local/share/glycornascout",
    execute=True,
)
receipt = client.validate_bootstrap("~/.local/share/glycornascout")
```

只有三套环境均已有 `conda-meta` 记录且 bootstrap receipt 校验通过时，才可设置
`offline=True`。离线模式不会回退到宿主工具，也不会联网安装。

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

::: glycornascout.bootstrap.BootstrapPlan

::: glycornascout.ensembl_autobuild.EnsemblOnlyBuilder

::: glycornascout.ensembl_autobuild.EnsemblGenome

::: glycornascout.prepared_roles.PreparedRoleBuilder

::: glycornascout.tools.BlastTool

::: glycornascout.tools.SecondaryStructureTool

::: glycornascout.tools.MotifTool
