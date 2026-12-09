# 输入结构

## 分析 YAML

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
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
output_dir: results/wga-glycorna-pmn
threads: 32
validate_fastq: true
execute: true
```

## 顶层字段

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `schema_version` | integer | 是 | 输入结构版本，当前为 `1` |
| `workflow` | string | 是 | `glycornascout catalog` 显示的正式流程名称 |
| `mode` | string | 否 | 根据流程路线推导并校验 |
| `species` | string | 是 | 核心物种、科学名或自定义物种 |
| `analysis_name` | string | 否 | 分析名称，最多 120 个字符 |
| `reference` | object | 是 | Prepared、custom 或 auto-build 参考 |
| `samples` | list | 是 | 独立测序文库 |
| `parameters` | object | 否 | 原生流程参数 |
| `target_rna_types` | list | 否 | 已登记流程及物种的 RNA 类型子集；省略时分析所有类型 |
| `motif` | object/null | 否 | 位点级流程的一站式 motif 分析 |
| `output_dir` | path | 是 | 新任务目录 |
| `threads` | integer | 否 | Snakemake 核心数，默认 32 |
| `runtime` | object | 否 | 显式原生运行时路径 |
| `validate_fastq` | boolean | 否 | 完整 FASTQ 校验，默认 true |
| `execute` | boolean | 否 | 设为 false 时只生成配置 |

`species` 填写物种名，不填写组装名称。若指定 `reference.assembly`，其值必须与所选参考声明的组装版本一致。
请填写 `glycornascout catalog` 显示的完整名称。JSON 和分析记录中的内部 ID 不能作为配置值。

使用 WebServer Analyze 中该流程和物种的 RNA 类型名称。例如，酵母 SPCgRNA 可填写 `target_rna_types: [snoRNA]`。列表不能为空，也不能重复。省略此字段或列出所有支持的类型时，按完整原生流程处理。选择子集时，自定义参考和自动构建参考必须使用统一参考合同；仅生成配置时也可能先解包并校验该任务的参考文件。WGA glycoRNA profiling 根据完整定量背景进行检验及多重校正后，再按所选类型输出候选。

## 样本字段

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `sample_id` | string | 是 | 唯一且路径安全的分析样本 ID |
| `condition` | string | 视流程而定 | 流程定义的实验条件。AMOUR、SPCgRNA 和 TnORNA 可以自动填入。 |
| `group` | string | 否 | 独立实验组。旧字段 `cohort` 仍可读取。 |
| `replicate` | string | 否 | 组内同一条件下的生物文库标签，省略时由运行时分配。 |
| `template_role` | string | 否 | 兼容旧配置的模板角色标识。 |
| `fastq1` | path/list | 是 | 同一文库的单端或 R1 文件，按技术 Run 顺序列出。 |
| `fastq2` | path/list | 否 | 双端流程的 R2 文件，技术 Run 顺序与 R1 对应。 |
| `assay` | string | 否 | 文库关联的测序实验类型。 |
| `library_structure` | string | 否 | EV 文库需要显式区分时使用 `linker` 或 `illumina`。 |
| `metadata` | object | 否 | 附加设计元数据 |

每行代表一个独立文库，同一文库的技术 Run 写在同一行。运行时依据流程和物种绑定样本角色，并按组校验条件，允许各条件的文库数不相等。

## Motif 字段

`motif` 只用于 GlycoRNA RT-stop mapping 等位点级流程。

| 字段 | 类型 | 必需 | 含义 |
| --- | --- | --- | --- |
| `methods` | list | 否 | `ame`、`fimo`、`streme` 的子集，默认三者全部运行 |
| `cohort` | string | 否 | 结果含多个 cohort 时必需 |
| `flank` | integer | 否 | 位点两侧碱基数，10-100，默认 25 |
| `max_per_label` | integer | 否 | 正例和对照窗口的最大采样数 |
| `reference_cache` | path | 否 | 复用任务基因组的 FAI 缓存 |
| `resource_directory` | path | 否 | 覆盖原生 motif 资源目录 |

## 文件命名

普通文件名通过 YAML 中的 `fastq1` 和 `fastq2` 手工关联。使用 `sample=<ID>__group=<ID>__condition=<条件>__run=<ID>__read=<SE|R1|R2>.fastq.gz` 时，包按 WebServer 合同核对文件名中的样本信息，并按 Run ID 配对。AMOUR 省略 `condition`；`run` 和 `replicate` 可省略，同时填写时须将 `replicate` 放在 `run` 前。同一文库使用同一种命名方式。启用完整 FASTQ 校验时，每个 Run 的双端记录独立核对；普通文件按列表顺序配对。

保留原始 FASTQ 文件名以及规范样本和 run accession。package 在标准化配置中保存任务内别名和关联。
