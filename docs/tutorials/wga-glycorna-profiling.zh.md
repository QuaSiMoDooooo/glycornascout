# WGA glycoRNA profiling 完整 FASTQ 教程

本教程使用公开 FASTQ 数据，从待发行 wheel 出发，完成任务本地参考、候选与证据表、注释以及可选的 RNA 级 Motif 分析。全流程只依赖已安装的 wheel、其原生 bootstrap 和公开来源文件。

## 公开示例数据

示例来自 GEO 系列
[GSE224128](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224128)，使用以下配对的 Input 与 WGA 测序 run：

| 角色 | SRA run | 公开链接 |
| --- | --- | --- |
| pMN Input | SRR27034834 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR27034834) |
| pMN WGA | SRR27034830 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR27034830) |

这两个 run 属于同一个匹配来源 cohort，并作为动态 `N=2` 预筛的两个独立文库。不要向这个示例加入无关 cohort。

## 1. 安装并准备原生工具

```bash
python -m pip install --upgrade pip
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout bootstrap --execute
glycornascout doctor --json
```

`doctor` 必须返回状态 0。它会检查 Python 环境、随包 workflow runtime、原生 prefix、三套固定版本工具环境，以及二级结构 worker 实际使用的 `RNA` 导入。失败行会给出可直接执行的修复提示。

## 2. 下载公开 FASTQ

安装 NCBI SRA Toolkit 后获取两个 run：

```bash
mkdir -p inputs
prefetch SRR27034834 SRR27034830
fasterq-dump --split-files --skip-technical --outdir inputs \
  SRR27034834 SRR27034830
gzip -f inputs/SRR27034834.fastq inputs/SRR27034830.fastq
```

如需较小规模的本地冒烟测试，可在运行前分别对 FASTQ 抽样。必须记录抽样种子并保留原始文件。下文维护者验收快照使用固定的 250,000 reads 子集。

## 3. 通过科学名构建参考

核心解析器识别 `mouse` 与 `Mus musculus`，并记录 assembly、来源角色、URL、文件名、校验和及 release 身份：

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species "Mus musculus" \
  --out refs/mouse-wga \
  --build
```

构建完成后写入 `refs/mouse-wga/public-reference.zip` 和
`refs/mouse-wga/source-download.json`。公开 ZIP 只包含原始来源文件；比对索引在任务目录内生成，不写入公开参考。

在断网条件下复用同一组已验证来源：

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out refs/mouse-wga \
  --build \
  --offline
```

若某来源不可用，命令会报告角色和 provider 身份并失败，不会复用其他来源的同名文件。

## 4. 编写分析合同

保存为 `wga-glycorna.yml`：

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: custom
  bundle: refs/mouse-wga/public-reference.zip
samples:
  - sample_id: pMN_Input
    condition: Input
    group: pMN
    replicate: "1"
    template_role: pMN_Input
    fastq1: inputs/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: inputs/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: results/pMN-wga
threads: 8
validate_fastq: true
execute: true
```

`template_role` 把样本绑定到所选 workflow 模板；`condition` 与 `group` 决定匹配的 capture/Input 比较。公开 workflow ID 写入 `effective.json`，内部 engine key 不属于公开合同。

## 5. 规划、执行与检查

先生成并检查计划，不读取 FASTQ 内容，也不创建参考索引：

```bash
glycornascout identify --config wga-glycorna.yml --dry-run
```

随后在同一目录执行相同合同：

```bash
glycornascout identify --config wga-glycorna.yml
```

执行阶段采用 fail-closed 顺序：

1. 读取并校验全部样本文件与参考 ZIP；
2. 在任务目录内物化 source-only 参考；
3. 原生 workflow 建立索引并运行 FASTQ 分析；
4. 校验 candidates、evidence、annotation、statistics 与回执；
5. 仅在公开结果完整后提交 `glycornascout-run.json`。

结果目录如下：

```text
results/pMN-wga/
  config.json
  effective.json
  config.yaml
  task-binding.json
  glycornascout-run.json
  report.html
  analysis/result/
    candidates.tsv
    evidence.tsv
    qc.tsv
    candidate-annotations.json
    rna-distribution.json
    result-source-contract.json
    native-results.tar.gz
```

通过公开回执判断结果是否完整：

```text
{
  "status": "committed",
  "workflow": "WGA-glycoRNA-profiling",
  "species": "mouse",
  "requested_species": null
}
```

字段规范见[输出目录](../output-layout.zh.md)。缺少回执或状态不是 `committed` 时，不能把目录视为完整结果。
仅当原始输入名称与规范化后的公开物种值不同时，`requested_species` 才保留原始拼写。

## 6. RNA 级结果的含义

原生分析先折叠精确序列，再映射 ncRNA 与 genome，以全部 mapped reads 为分母，应用严格预筛 `count > counts_per_library * N`，并用单侧右尾 Fisher 检验和独立 BH family 评估 capture/Input 富集。实际阈值和独立文库数写入结果元数据。

使用固定 250,000 reads 子集的维护者验收快照如下：

| 指标 | 实测值 |
| --- | ---: |
| Candidates | 39 |
| Evidence 行数 | 39 |
| Annotation 记录 | 39 |
| Genome candidates | 0 |
| 独立文库数 | 2 |
| 预筛阈值 | count > 60 |
| Input mapped reads | 62,442 |
| WGA mapped reads | 94,714 |
| 测试的精确序列 | 186 |
| 计数单位 | weighted reads |

前两条公开 candidate 行的结构如下：

```text
candidate_id	evidence_level	locus	rna_id	rna_type	evidence_state	description	sequence	enriched_comparisons	native_contrast_count	native_method	genomic_intervals	location_assemblies	reference_intervals	reference_location_kind	sequence_length	sequence_lengths	length_basis	location_status	location_reason
Candidate-000001	rna		URS00027E1AA4_10090	rRNA	rna_enrichment_candidate	URS00027E1AA4_10090	AAATCGGTCGTCCGACC	pMN:WGA	1	GlycoRNA enrichment / matched capture-Input right-tail Fisher test / BH / RNA-type annotation				rna_reference	17	17	Candidate sequence	not_provided	No verified genomic mapping is supplied for the selected RefSeq RNA accession; RNA-reference fragment coordinates are retained
Candidate-000002	rna		URS000066DC72_10090	snRNA	rna_enrichment_candidate	URS000066DC72_10090	AAATGGATTTTTGGAACTAGGAGT	pMN:WGA	1	GlycoRNA enrichment / matched capture-Input right-tail Fisher test / BH / RNA-type annotation				rna_reference	24	24	Candidate sequence	not_provided	No verified genomic mapping is supplied for the selected RefSeq RNA accession; RNA-reference fragment coordinates are retained
```

`Candidate-*` 是稳定的公开结果标识。计数、mapped denominator、Fisher p-value、
BH FDR、RPM fold 和注释字段保存在对应 evidence 与 statistics 文件中。可直接
下载可运行快照与三个公开结果文件：
[WGA 公开示例结果](../examples/wga-pmn-real-subset.zh.md)。

## 7. 导出与下游分析

导出候选表和注释：

```bash
glycornascout export \
  --result results/pMN-wga \
  --kind candidates \
  --out exports/pMN-wga-candidates.tsv

glycornascout export \
  --result results/pMN-wga \
  --kind annotations \
  --out exports/pMN-wga-annotations.json
```

使用完整 positive/control FASTA 运行 RNA 级 Motif。每组内部会删除精确重复序列，且每组去重后必须保留至少五条不同序列：

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species mouse \
  --positive-fasta inputs/positive.fa \
  --control-fasta inputs/control.fa \
  --motif-annotations inputs/annotations.tsv \
  --motif-methods ame,fimo,streme \
  --out results/pMN-wga-rna-motif
```

输出记录 `mode: "rna"`、完整序列坐标、去重统计、AME 富集、FIMO occurrence、STREME discovery、library 身份和 SHA-256 provenance。显著 Motif 数为 0 是有效的科学结果，不是执行失败。

## 8. 重跑与恢复

只有当合同其他字段完全一致时，才可复用同一目录：

重新执行原始命令。原生执行层会自动给 Snakemake 传入
`--rerun-incomplete`，不存在额外的公开 rerun 子命令。

```bash
glycornascout identify --config wga-glycorna.yml
```

若回执为 `failed` 或 `staging`，先检查 `.glycornascout-run-state.json`。不要删除已完成结果，也不要通过编辑 `task-binding.json` 强制重试。输入、参考、workflow、species 或参数发生变化时，应使用新的输出目录。

## 9. 科学范围与故障排查

本 workflow 报告精确捕获 RNA 序列相对于匹配 Input 的富集。它不会把富集结果改写成化学证明，也不会套用其他 workflow 的坐标模型。参考必须包含完整的目标文库；任务本地注释失败会明确报告，而不会回退到其他参考。

常见检查：

- `doctor` 报告原生工具缺失：运行 `bootstrap --execute`；
- 参考构建报告缺少 role：检查 `auto-build.yml` 和对应来源，补齐后重试；
- 输出目录已有不同计划：改用新目录；
- FASTQ 校验失败：确认路径、压缩格式和 read 结构；
- Motif 组少于五条不同序列：补充有效序列，不降低科学门槛。

完整 CLI 与 Python API 签名见[命令行](../cli.zh.md)、[Python API](../python-api.zh.md)和[参考自动构建](../reference-auto-build.zh.md)。
