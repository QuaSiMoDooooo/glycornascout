# 快速开始

本教程用 WGA glycoRNA profiling 分析同一来源的两份 pMN 文库。运行 FASTQ 示例前，
请准备本地文件 SRR27034834（Input）和 SRR27034830（WGA）。也可以先查看随包示例。

## 1. 安装依赖与原生工具

GitHub Releases 是正式安装渠道。下载 `v0.1.1` Release 资产，校验后安装 wheel：

```bash
gh release download v0.1.1 \
  --repo QuaSiMoDooooo/glycornascout \
  --pattern glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl \
  --pattern glycornascout-0.1.1.tar.gz \
  --pattern glycornascout-0.1.1-SHA256SUMS \
  --pattern glycornascout-0.1.1-release-receipt.json
sha256sum -c glycornascout-0.1.1-SHA256SUMS
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
glycornascout bootstrap --execute
glycornascout doctor --json
```

平台要求、可选 Motif 资源与运行环境准备见[安装](installation.md)。

任一必需组件缺失时，`doctor` 返回状态 1。开始完整 FASTQ 分析前，请解决全部
必需项中的 `missing` 或 `invalid` 项。可选 `motif_resources` 行会报告
CISBP-RNA 库可用性，但不使核心环境检查失败。

## 2. 使用随包公开结果验证 wheel

wheel 自带 [公开示例](examples/wga-pmn-real-subset.md)中的真实 25 万条 WGA
结果。以下快速验证不需要 Web checkout、MongoDB、原生流程、参考下载或外部工具：

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

第一条命令在新目录中创建
`analysis/result/candidates.tsv`、`evidence.tsv` 与
`candidate-annotations.json`；导出的 candidates 必须包含 39 条记录。该流程实际
调用已安装 wheel 的 CLI 和结果读取器。Python API 使用同一套随包文件：

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
client.example("quickstart-result-api")
assert len(client.results("quickstart-result-api").candidates()) == 39
```

下文是完整 FASTQ 分析路径，需要原生工具与任务可用参考，因此与快速包验证分开。

## 3. 选择流程

```bash
glycornascout catalog --route rna
glycornascout catalog --route site
```

生物学背景和流程选择见[流程选择指南](workflows/index.md)，样本设计约束见
[参数参考](parameters.md)。

## 4. 通过科学名构建参考

首次分析前构建 source-only 参考：

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

首次构建会下载 Ensembl、RNAcentral 和 NCBI 的原始文件，可能需要数 GB 临时
磁盘空间以及持续网络连接。完成后写入
`references/mouse-wga/public-reference.zip` 与 `source-download.json`。后续分析
复用该 public ZIP。已验证来源缓存完整时，可断网重建或校验：

复用 ZIP 可避免再次下载来源，但每个新任务仍需物化参考，并在定量前构建 RNA
与基因组索引。公开的小鼠 WGA 参考包含一个 5.65 GB、432,359 条记录的 RNA
FASTA；本次在 32 线程下完成一次干净端到端运行约需 2 小时 55 分钟，并生成
约 26 GB 的任务目录。即使 public ZIP 已存在，也应为显著的计算资源、内存和
磁盘占用预留空间。

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build \
  --offline
```

## 5. 创建分析合同

将以下内容保存为 `analysis.yml`，并替换 FASTQ 占位路径：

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
    fastq1: /path/to/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    fastq1: /path/to/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: /path/to/results/pmn
threads: 8
execute: true
```

两个文库保持为一个匹配的 Input/WGA 对。总 count 门槛根据独立文库数动态计算，
技术 run 不增加 `N`。

`prepared` 不是 wheel 自带参考；它只用于原 Web 应用已经准备好的参考载荷。
干净安装应使用上文生成的 `custom` bundle 或已有的本地 `custom root`。

## 6. 物化 dry-run 计划

```bash
glycornascout identify --config analysis.yml --dry-run
```

命令校验 YAML 合同并写入：

```text
/path/to/results/pmn/
  config.json
  effective.json
```

此阶段不读取 FASTQ 内容、不发现原生运行时，也不下载参考。`effective.json`
记录 `execute: false`、公开流程 ID、公开物种值和解析后的分析参数。

## 7. 在同一目录执行

```bash
glycornascout identify --config analysis.yml
```

只有当其余请求完全相同时，目录才可从 `planned` 升级为可执行。输入、参考、流程、
参数或样本设计任一变化都会 fail-closed 并报告差异字段。不同分析应使用新输出目录。

执行阶段依次：

1. 校验全部必需输入和参考资源；
2. 物化任务私有原生模板；
3. 使用随包运行时执行原生流程；
4. 校验预期结果文件；
5. 在任何完成标记之前写入运行回执和报告。

## 8. 检查结果

```text
analysis/result/
  candidates.tsv
  evidence.tsv
  qc.tsv
  candidate-annotations.json
  rna-distribution.json
  native-results.tar.gz
config.json
effective.json
config.yaml
task-binding.json
glycornascout-run.json
report.html
```

打开 `report.html` 查看结果摘要。使用
`glycornascout export --result ... --kind ... --out ...` 获得稳定的表格或
JSON 导出。

## 9. 运行下游工具

精确候选序列的 BLAST：

```bash
glycornascout tool \
  --result /path/to/results/pmn \
  --rna-id URS000062D1CA_10090 \
  --blast \
  --query query.fa \
  --out /path/to/results/blast
```

完整代表 RNA 的二级结构：

```bash
glycornascout tool \
  --result /path/to/results/pmn \
  --rna-id URS000062D1CA_10090 \
  --secondary-structure \
  --sequence-scope reference \
  --query query.fa \
  --out /path/to/results/structure
```

省略 `--sequence-scope reference` 时分析精确候选序列，默认值为 `candidate`。

AME 和 FIMO 需要本地准备的 CISBP-RNA 2.00 库。请从
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面
下载官方 Build 2.00 的 RBP info 与 PWMs，并准备 Human 库：

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

命令接受官方合并 ZIP 或其解压目录。仅运行 STREME 时传入
`--motif-methods streme`，不需要 motif 库。RNA 级 motif 分析：

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --out /path/to/results/rna-motif
```

位点级 motif 与 BLAST 详见[下游工具](tools.md)和
[结果联动工具](tutorials/tools.md)。

## 10. 离线复用参考

参考计划已经写入，且已验证来源缓存存在时：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/references/human-merr \
  --build \
  --offline
```

离线模式不会远程解析物种、下载来源或检查远端 URL。它要求 `--spec` 或已有的
`<out>/auto-build.yml`，并在编译前校验本地来源缓存。
分析入口中的 `reference.mode: auto-build` 与 `allow_network: false` 遵循同一
fail-closed 规则：完整且匹配的缓存可复用，缓存缺失会在发出任何 HTTP 请求前停止。

参考模式详见[参考数据自动构建](reference-auto-build.md)，失败恢复详见
[故障排查](troubleshooting.md)。
