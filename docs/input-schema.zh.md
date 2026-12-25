# 输入结构

用分析 YAML 文件选择流程和参考，为 FASTQ 样本分组，并指定结果目录。

<a id="yaml"></a>

## 分析 YAML {: #analysis-yaml }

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
    template_role: pMN_Input
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
motif: null
output_dir: results/wga-glycorna-pmn
threads: 32
validate_fastq: true
execute: true
```

<a id="_2"></a>

## 顶层字段 {: #top-level-fields }

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `schema_version` | integer | 否 | 输入结构版本，默认为 `1` |
| `workflow` | string | 是 | `glycornascout catalog` 显示的正式流程名称 |
| `mode` | string | 否 | 根据流程路线推导并校验 |
| `species` | string | 是 | 核心物种、科学名或自定义物种 |
| `analysis_name` | string | 否 | 分析名称，最多 120 个字符 |
| `reference` | object | 是 | Custom、auto-build 或 Web 已准备的 prepared 参考 |
| `samples` | list | 是 | 独立测序文库 |
| `parameters` | object | 否 | 原生流程参数 |
| `target_rna_types` | list | 否 | 已登记流程及物种的 RNA 类型子集；省略时分析所有类型 |
| `motif` | object/null | 否 | 位点级流程的一站式 motif 分析 |
| `output_dir` | path | 是 | 任务目录；规划阶段只允许 `config.json` 和 `effective.json` |
| `threads` | integer | 否 | Snakemake 核心数，默认 32 |
| `runtime` | object | 否 | 显式原生运行时路径 |
| `validate_fastq` | boolean | 否 | 完整 FASTQ 校验，默认 true |
| `execute` | boolean | 否 | false 只生成规划；true 才进入外部执行 |

`species` 填写物种名，不填写组装名称。若指定 `reference.assembly`，其值必须与所选参考声明的组装版本一致。
请填写 `glycornascout catalog` 显示的完整公开标识或展示名称。规范化配置及运行回执使用稳定的公开标识。

`execute: false` 时，任务写出规划后停止。它不发现或激活原生运行时、不读取 FASTQ、
不解包或构建参考、不修改外部参考目录、不改变进程环境，也不启动子进程。
`identify --dry-run` 会强制采用此行为。外层 `execute: true` 与
`reference.auto_build.execute: false` 因无法确定是否应准备参考而立即拒绝。

使用 WebServer Analyze 中该流程和物种的 RNA 类型名称。例如，酵母 SPCgRNA 可填写 `target_rna_types: [snoRNA]`。列表不能为空，也不能重复。省略此字段或列出所有支持的类型时，按完整原生流程处理。选择子集时，自定义参考和自动构建参考必须使用统一参考合同；规划阶段不会解包参考，实际执行阶段才准备任务本地参考。WGA glycoRNA profiling 根据完整定量背景进行检验及多重校正后，再按所选类型输出候选。

<a id="_3"></a>

## 参考字段 {: #reference-fields }

干净 wheel 安装应使用生成的 source-only bundle：

```yaml
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
```

`prepared` 是 Web 集成兼容模式，不由 wheel 自包含：

```yaml
reference:
  mode: prepared
```

只有原 Web 应用已经准备好匹配参考时才可使用。若外部参考不存在，随包运行时
会以可操作的配置错误拒绝该模式。

自定义参考必须且只能使用以下一种形式：

```yaml
reference:
  mode: custom
  root: /path/to/ready-reference
```

```yaml
reference:
  mode: custom
  bundle: /path/to/reference.zip
```

`root` 是仍严格保留选定流程 source-only 角色文件和 `web-reference.json` 的本地目录。
不能把包含 `built/` 索引、`validated-reference.json`、下载中间文件或其他额外内容的
构建结果目录或工作目录直接用作 `root`。Auto Build 结果应通过其生成的
`public-reference.zip` 以 `bundle` 使用，或只把合同要求的角色文件重新整理为
source-only root。`bundle` 是参考或源码 ZIP；`zip` 是 `bundle` 的输入别名。
纯源码 ZIP 可以省略 manifest；若提供 manifest，则必须是 JSON 对象。两种形式都会在
模型校验阶段拒绝符号链接、不安全的归档成员、重复或加密成员以及空载荷。
执行阶段会把 `root` 归档到任务本地，或读取 `bundle`；规划阶段不会解包任何来源。
任务 `output_dir` 必须位于自定义参考 `root` 之外，避免任务文件被写入参考归档。

<a id="_4"></a>

## 样本字段 {: #sample-fields }

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `sample_id` | string | 是 | 唯一且路径安全的分析样本 ID |
| `condition` | string | 视流程而定 | 流程定义的实验条件。AMOUR、SPCgRNA 和 TnORNA 可以自动填入。 |
| `group` | string | 否 | 独立实验组。旧字段 `cohort` 仍可读取。 |
| `replicate` | string | 否 | 组内同一条件下的生物文库标签，省略时由运行时分配。 |
| `template_role` | string | 视流程而定 | 流程合同中的显式样本角色选择器 |
| `fastq1` | path/list | 是 | 同一文库的单端或 R1 文件，按技术 Run 顺序列出。 |
| `fastq2` | path/list | 否 | 双端流程的 R2 文件，技术 Run 顺序与 R1 对应。 |
| `assay` | string | 否 | 公开实验 ID；必须同时提供 `template_role` |
| `library_structure` | string | 否 | `linker` 或 `illumina`；必须同时提供 `template_role` |
| `metadata` | object | 否 | 必须省略或为空；非空值会被拒绝 |

每行代表一个独立文库，同一文库的技术 Run 写在同一行。运行时依据流程和物种绑定样本角色，并按组校验条件，允许各条件的文库数不相等。
若指定 `assay`，请使用角色参考中的公开实验 ID。适配器会将其绑定到所选流程模板。
只有流程合同能够根据样本和条件推断角色时才可省略 `template_role`。`metadata`
不会传入原生设计；可复用的实验信息应写入 `sample_id`、`group`、`condition` 和
`replicate`。

<a id="motif"></a>

## Motif 字段 {: #motif-fields }

`motif` 只用于 GlycoRNA RT-stop mapping 等位点级流程。

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `methods` | list | 否 | `ame`、`fimo`、`streme` 的子集，默认三者全部运行 |
| `cohort` | string | 否 | 结果含多个 cohort 时必需 |
| `flank` | integer | 否 | 两侧各提取 13–100 nt，默认 25。打分使用居中的 51 nt 窗口 |
| `max_per_label` | integer | 否 | 过滤前每种标签抽取 5–10,000 个位点，默认 10,000 |
| `reference_cache` | path | 否 | 复用任务基因组的 FAI 缓存 |
| `resource_directory` | path | 否 | 显式 motif 库目录；对 AME/FIMO 优先于已准备的 CISBP-RNA 缓存 |

`resource_directory` 为可选项。AME 和 FIMO 需要来自该显式目录或本地已准备的
CISBP-RNA 2.00 缓存的有效 motif 库（见[下游工具](tools.md)）。仅 STREME 分析
不需要库。CISBP-RNA 数据不随包分发，分析期间也不会自动下载。

<a id="_5"></a>

## 文件命名 {: #file-naming }

普通文件名通过 YAML 中的 `fastq1` 和 `fastq2` 手工关联。使用 `sample=<ID>__group=<ID>__condition=<条件>__run=<ID>__read=<SE|R1|R2>.fastq.gz` 时，包按 WebServer 合同核对文件名中的样本信息，并按 Run ID 配对。AMOUR 省略 `condition`；`run` 和 `replicate` 可省略，同时填写时须将 `replicate` 放在 `run` 前。同一文库使用同一种命名方式。启用完整 FASTQ 校验时，每个 Run 的双端记录独立核对；普通文件按列表顺序配对。

保留原始 FASTQ 文件名以及规范样本和 run accession。package 在标准化配置中保存任务内别名和关联。
