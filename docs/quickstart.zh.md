# 快速开始

本页以已安装 GlycoRNAScout wheel 为起点。若尚未从 GitHub Releases 安装 `v0.1.1`
wheel，请先按[安装](installation.zh.md)操作。第 1 节的随包示例安装后即可运行，
不需要 `bootstrap`、参考下载、FASTQ 文件或原生工具。

<a id="_2"></a>
<a id="1"></a>

正式运行 FASTQ 分析前，请按[安装](installation.zh.md)完成 `bootstrap` 与
`doctor`。

<a id="_3"></a>
<a id="2-wheel"></a>

## 1. 使用随包示例验证 wheel {: #verify-installed-wheel }

wheel 内含[公开示例](examples/wga-pmn-real-subset.zh.md)中的真实 25 万条 WGA 结果。
这一步调用已安装的命令行和结果读取器，不需要 FASTQ、参考下载、原生工具或网络：

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

第一条命令在新目录中写入 `analysis/result/candidates.tsv`、`evidence.tsv` 和
`candidate-annotations.json`；导出的 candidates 文件包含 39 条记录。Python API
读取同一套随包文件：

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
client.example("quickstart-result-api")
assert len(client.results("quickstart-result-api").candidates()) == 39
```

这些命令通过后，说明包、命令行、结果读取器和导出器均可工作。需要分析自己的 FASTQ
文件时，继续以下步骤。

<a id="_4"></a>
<a id="3"></a>

## 2. 选择流程 {: #choose-workflow }

```bash
glycornascout catalog --route rna
glycornascout catalog --route site
glycornascout catalog --json
```

新的 RNA 级富集比较或 Input-only 丰度检出可使用
[General Pipeline](workflows/general-pipeline.zh.md)。实验对应某套文献的捕获方法和
原生统计设计时，选用该文献流程。完整对照见[流程选择指南](workflows/index.zh.md)。

`catalog --json` 同时列出稳定的 `public_id` 和便于阅读的 `display_name`。命令行
`--workflow` 和 YAML 的 `workflow` 可填写任一完整值；运行记录使用公开 ID。

<a id="_5"></a>
<a id="4"></a>

## 3. 准备参考 {: #prepare-reference }

小鼠 WGA 示例可按流程和科学物种名，让 GlycoRNAScout 获取并处理所需的官方来源文件：

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

命令会写入 `references/mouse-wga/public-reference.zip`。在 `analysis.yml` 中以
`reference.mode: custom` 和 `bundle:` 使用该文件。这个 ZIP 是 source-only 参考包，
包含参考输入和注释，但不包含各工具的预建索引；分析会在准备阶段建立所需索引。
后续分析可复用该 bundle，无需再次下载来源。

也可以提供兼容的本地 `custom` 根目录或 bundle。只有 GlycoRNA Web 应用已经准备好
匹配参考时，才可使用 `prepared`。详见[参考数据自动构建](reference-auto-build.zh.md)
和[输入结构](input-schema.zh.md#reference-fields)。

<a id="_11"></a>
<a id="10"></a>
<a id="offline-reference"></a>

参考计划和已验证来源缓存已经存在时，可断网重建或校验：

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build \
  --offline
```

资源需求随流程、物种、参考、文库和线程数变化。现有一次小鼠 WGA 实测使用 pMN 的
两个文库（`SRR27034834` Input 与 `SRR27034830` WGA），该流程的 source-only 参考包含
432,359 个注释单元。该任务设置 `threads: 8`，样本 Bowtie2 实际使用 4 线程，耗时
3 小时 21 分，CPU 为 598%，最大 RSS 为 16,088,024 KiB。这组数据只用于估算规模，
不是通用资源要求。

<a id="_6"></a>
<a id="5"></a>

## 4. 编写 `analysis.yml` {: #write-analysis-config }

将以下内容保存为 `analysis.yml`，并把 FASTQ 占位路径替换为实际文件：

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
    fastq1: /path/to/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    fastq1: /path/to/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: /path/to/results/pmn
threads: 8
execute: true
```

每行是一个独立测序文库。两个 pMN 文库组成一组匹配的 Input/WGA 比较。同一文库的
技术 Run 写在同一行，以文件列表表示。总 count 门槛按独立文库数计算，技术 Run 不
增加 `N`。

全部字段见[输入结构](input-schema.zh.md)，流程设计和默认参数见
[参数与样本角色](parameters.zh.md)。

<a id="_7"></a>

## 5. 规划、运行并检查结果 {: #run-analysis }

<a id="6-dry-run"></a>

先校验配置，不执行分析：

```bash
glycornascout identify --config analysis.yml --dry-run
```

试运行只在输出目录写入 `config.json` 和 `effective.json`，不读取 FASTQ 内容、不
解包参考，也不启动原生工具。

<a id="_8"></a>
<a id="7"></a>

在同一目录正式运行：

```bash
glycornascout identify --config analysis.yml
```

只有其他字段完全不变时，同一目录才可从规划状态进入执行。输入、参考、流程、参数或
样本设计发生变化时，命令会报告不同字段并保留已有目录。不同分析应使用新的输出目录。

<a id="_9"></a>
<a id="8"></a>

完成的任务提供：

```text
analysis/result/
  candidates.tsv
  evidence.tsv
  qc.tsv
  candidate-annotations.json
  rna-distribution.json
  native-results.tar.gz
report.html
```

打开 `report.html` 查看摘要。表格或 JSON 导出：

```bash
glycornascout export \
  --result /path/to/results/pmn \
  --kind candidates \
  --out /path/to/candidates.tsv
```

<a id="_10"></a>
<a id="9"></a>

## 6. 继续使用下游工具 {: #downstream-tools }

BLAST、RNA 二级结构比较以及位点级或 RNA 级 motif 分析的输入、参数和输出见
[下游工具](tools.zh.md)与[结果联动工具教程](tutorials/tools.zh.md)。工具可直接从
已完成任务及其绑定参考中取得目标序列。

## 完整 FASTQ 教程 {: #full-tutorials }

- [WGA glycoRNA profiling](tutorials/wga-glycorna-profiling.zh.md)
- [GlycoRNA RT-stop mapping](tutorials/glycorna-rt-stop-mapping.zh.md)
- [结果联动工具](tutorials/tools.zh.md)
