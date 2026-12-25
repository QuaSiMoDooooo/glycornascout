# Python API

Python API 适合在脚本、notebook 和自动化流程中调用。命令行通过
[CLI](cli.zh.md)执行同一套操作；对已完成结果运行 BLAST、RNA 二级结构或 motif
分析时，见[下游工具](tools.zh.md)。

## 创建客户端

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
```

默认客户端会解析 wheel 随包运行时，不需要 GlycoRNA Web 源码或 pipeline 路径。
`RuntimePaths` 等开发扩展入口列在文末的生成 API 参考中。

## 常用操作

### 读取随包结果

`example()` 把 wheel 内的 WGA 公开结果写入新目录或空目录。它不访问网络、不发现
原生工具，也不启动子进程：

```python
root = client.example("quickstart-result")
repository = client.results(root)
candidates = repository.candidates()
print(len(candidates), candidates[0]["candidate_id"])
```

### 规划或运行分析

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout()
config = load_analysis_config("analysis.yml")
result = client.identify(config)
print(result.candidates)
```

`AnalysisResult` 保存的是文件位置。`result.candidates`、`result.evidence`、
`result.annotations` 和 `result.report` 是 `Path` 或 `None`；
`print(result.candidates)` 输出文件路径。要读取表记录，请打开结果：

```python
repository = client.results(result.job_directory)
rows = repository.candidates()
print(rows[0]["candidate_id"])
```

只规划而不执行时，可在 `analysis.yml` 中设置 `execute: false`，或用
`model_copy` 创建副本：

```python
planned = config.model_copy(update={"execute": False})
plan = client.identify(planned)
```

只有除执行状态外的全部字段都相同，已有计划目录才能在同一位置正式运行。

### 准备参考

`reference_plan()` 只写入 `config.json` 和 `effective.json`，不访问网络，也不
发现运行时。`reference_build()` 执行下载或构建动作。它默认使用
`action="download"`，需要参考 ZIP 时请显式传入 `action="build"`：

```python
plan = client.reference_plan(
    "WGA glycoRNA profiling",
    "mouse",
    "/path/to/reference-output",
)
receipt = client.reference_build(
    "WGA glycoRNA profiling",
    "mouse",
    "/path/to/reference-output",
    action="build",
)
```

构建会写入 `/path/to/reference-output/public-reference.zip`。在 `analysis.yml`
中以 `reference.mode: custom` 和 `bundle:` 使用该文件。这个 ZIP 是 source-only
参考包，包含参考输入和注释，但不包含各工具的预建索引；分析准备阶段会建立所需
索引。

离线重建时，请提供来源规格，或复用已保存的 `auto-build.yml`：

```python
receipt = client.reference_build(
    "WGA glycoRNA profiling",
    "mouse",
    "/path/to/reference-output",
    action="build",
    spec_file="/path/to/reference-output/auto-build.yml",
    allow_network=False,
)
```

离线模式会校验本地来源身份和 checksum。来源缺失时会在编译前抛出
`ReferenceError`，不会回退到网络。请保留 `auto-build.yml`、
`auto-build.lock.yml`、`source-download.json` 和完整的 `source/` 目录，用于复用
或恢复参考构建。

### 导出结果

```python
output = client.export(
    result="/path/to/result",
    kind="candidates",
    output="/path/to/candidates.tsv",
)
```

也可以从结果仓库直接导出一张表或一个产物：

```python
repository = client.results("/path/to/result")
repository.export_table("evidence", "/path/to/evidence.tsv")
repository.export_artifact("annotations", "/path/to/annotations.json")
```

TSV 类型为 `candidates`、`evidence`、`samples` 和 `alignment`；JSON 类型为
`annotations`、`distribution` 和 `reproduction`；`native` 写入原生结果归档。
结果仓库还提供 `candidates()`、`annotations()`、`distribution()` 和
`reproduction()`。

### 运行下游工具

```python
blast = client.blast(
    query="query.fa",
    target="target.fa",
    output_dir="/path/to/blast",
)
structure = client.secondary_structure(
    query="query.fa",
    target="representative-rna.fa",
    output_dir="/path/to/structure",
)
motif = client.motif(
    workflow="GlycoRNA RT-stop mapping",
    species="human",
    sequences="sequences.fa",
    sites="sites.tsv",
    output_dir="/path/to/motif-site",
)
```

Python API 显式接收 query、target、位点或 RNA 文件。CLI 可通过
`--result`、`--rna-id` 或 `--rna-name` 以及 `--sequence-scope` 从已完成结果选择
query。位点级 motif 分析可通过 `--site-result` 读取已完成任务。
`client.blast()`、`client.secondary_structure()` 和 `client.motif()` 均接受
`execute=False` 与 `plan_dir=...`，用于只生成计划。

RNA 级 motif 分析请设置 `motif_mode="rna"`，并提供 `positive_fasta`、
`control_fasta` 和可选的 `motif_annotations`。位点级与 RNA 级输入形式互斥。
RNA 执行器会在每组内按完全相同序列去重，并要求每组至少保留 5 条不同序列。

## CLI 与 Python API 对照

命令行选项名称和行为见 [CLI](cli.zh.md)。下表中的方法在 Python 中调用同一套
操作。

| 任务 | CLI | Python API |
| --- | --- | --- |
| 展开随包示例 | [`glycornascout example`](cli.zh.md#example) | `client.example(...)` |
| 查看流程 | [`glycornascout catalog`](cli.zh.md#catalog) | `client.workflows()` 或 `client.workflow(...)` |
| 规划或运行分析 | [`glycornascout identify`](cli.zh.md#identify) | `client.identify(...)`；试运行使用 `execute: false` |
| 规划参考 | [`glycornascout reference`](cli.zh.md#reference) | `client.reference_plan(...)` |
| 下载或构建参考 | [`reference --download` 或 `--build`](cli.zh.md#reference) | `client.reference_build(..., action="download")` 或 `action="build"` |
| 导出结果 | [`glycornascout export`](cli.zh.md#export) | `client.export(...)`、`repository.export_table(...)` 或 `repository.export_artifact(...)` |
| 迁移移动后的结果 | [`glycornascout results migrate`](cli.zh.md#results) | `client.migrate_results(...)` |
| 检查工具与运行时 | [`glycornascout doctor`](cli.zh.md#doctor) | `client.doctor()` |
| 准备原生工具 | [`glycornascout bootstrap`](cli.zh.md#bootstrap) | `client.bootstrap_plan(...)`、`client.bootstrap(..., execute=True)` 或 `client.validate_bootstrap(...)` |
| 运行 BLAST、结构或 motif | [`glycornascout tool`](cli.zh.md#tool) | `client.blast(...)`、`client.secondary_structure(...)` 或 `client.motif(...)` |
| 准备 motif 库 | `glycornascout motif-library prepare` | `client.prepare_motif_library(...)` |

## Motif 库准备

AME 和 FIMO 需要可选的 CISBP-RNA 2.00 motif 库。package 不随包分发，也不会自动
下载 CISBP-RNA 数据。请从官方
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面
获取 Build 2.00 的 RBP info 与 PFMs，再从合并 ZIP 或其解压目录准备物种缓存：

```python
receipt = client.prepare_motif_library(
    "human",
    "/path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip",
)
```

可在单次调用中传入 `cache_root="/path/to/motif-cache"` 覆盖默认缓存根目录。支持的
物种为 `human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast` 和
`arabidopsis`。准备过程按内容寻址并原子写入，非法输入或写入失败不会破坏已有有效库。

`client.motif()` 优先使用显式 `resource_directory`，其次使用已准备物种缓存。
显式目录无效时会直接失败，不会回退。AME 和 FIMO 在所需库缺失时，会在创建 Motif
输出目录前抛出带 `motif-library prepare` 修复提示的 `ToolError`。仅运行 STREME
时不需要库：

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

## 环境检查与 bootstrap

```python
checks = client.doctor()
failed = [row for row in checks if row["status"] != "ok"]

plan = client.bootstrap_plan("~/.local/share/glycornascout")
result = client.bootstrap("~/.local/share/glycornascout", execute=True)
receipt = client.validate_bootstrap("~/.local/share/glycornascout")
```

`doctor()` 的每一行包含 `name`、`status`、`detail` 和 `remediation`。
`bootstrap_plan()` 只解析工具环境，不写入文件。`bootstrap(..., execute=True)`
执行与 CLI 相同的 receipt-backed 安装生命周期。

只有全部必需环境均已有 `conda-meta` 记录且 bootstrap receipt 校验通过时，才可设置
`offline=True`。离线模式不会用宿主程序替代，也不会联网安装。

## 移动与迁移完整结果

schema-3 receipt 保存任务内相对路径，因此完整任务目录可以整体移动，无需改写公开
产物。旧版 schema-2 receipt 可先校验再迁移：

```python
dry_run = client.migrate_results("/path/to/moved-task", dry_run=True)
receipt = client.migrate_results("/path/to/moved-task")
repository = client.results("/path/to/moved-task")
```

迁移在写入前校验完整 receipt 和全部封存文件。字节变化、文件缺失、candidate ID
重复、evidence 或 annotation 引用未知 ID，以及路径越出任务目录时都会停止。
第一次正式迁移会把原 receipt 保存为
`.glycornascout-run.pre-relative-paths.json`。

## 进阶 API 与生成参考

多数脚本只需要 `GlycoRNAScout` 和 `ResultRepository`。下列类覆盖配置模型、计划
对象、auto-build 构建器、bootstrap 和直接工具适配器。模块边界见
[架构](architecture.zh.md)，开发检查见[贡献指南](contributing.zh.md)。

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
