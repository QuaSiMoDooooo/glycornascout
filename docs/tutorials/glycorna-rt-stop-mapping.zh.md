# GlycoRNA RT-stop mapping 完整 FASTQ 教程

本教程使用公开 FASTQ 数据，从待发行 wheel 出发，完成任务本地 source reference、RT-stop site calling、基因组投影、直接 RNA 注释、公开结果导出以及可选的位点级 Motif 分析。

## 公开示例数据

示例来自 GEO 系列
[GSE136967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136967)，使用 H9 cohort 的两个 Input 与两个 Enriched 技术来源 run：

| 角色 | SRA run | 公开链接 |
| --- | --- | --- |
| H9 Input run 1 | SRR10075168 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075168) |
| H9 Input run 2 | SRR10075169 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075169) |
| H9 Enriched run 1 | SRR10075170 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075170) |
| H9 Enriched run 2 | SRR10075171 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075171) |

四个 run 保留原生实验设计：一个来源组至少包含两条 Input 与两条 Enriched 独立记录。技术来源 run 作为技术记录保留，不会静默合并成一个样本。

## 1. 安装并准备原生工具

```bash
python -m pip install --upgrade pip
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout bootstrap --execute
glycornascout doctor --json
```

位点 workflow 使用固定版本的 Bowtie2 2.4.4 环境和随包 RT-stop runtime。`doctor` 会同时检查 Python 导入、原生 tool prefix 和三套 bootstrap 环境。继续执行前必须解决全部失败项。

## 2. 下载公开 FASTQ

```bash
mkdir -p inputs
prefetch SRR10075168 SRR10075169 SRR10075170 SRR10075171
fasterq-dump --split-files --skip-technical --outdir inputs \
  SRR10075168 SRR10075169 SRR10075170 SRR10075171
gzip -f \
  inputs/SRR10075168.fastq \
  inputs/SRR10075169.fastq \
  inputs/SRR10075170.fastq \
  inputs/SRR10075171.fastq
```

下文维护者验收快照使用每个公开 run 固定的 250,000 reads 子集。任何本地抽样都必须记录种子并保留原始 FASTQ。

## 3. 通过科学名构建参考

参考包含 repeat、tRNA、genome、annotation、metadata、compatible annotation 与 reference-locus 角色：

```bash
glycornascout reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species "Homo sapiens" \
  --out refs/human-rtstop \
  --build
```

构建完成后写入 `refs/human-rtstop/public-reference.zip` 与
`refs/human-rtstop/source-download.json`。公开 ZIP 只包含 source-only 内容；任务本地索引在分析目录内生成，不混入公开参考身份。
人类 RT-stop mapping 构建会记录固定人类方法合同，并包含
`repeat-segments.tsv` 与 `trna-sequences.tsv` 及其中 Repeat 与 post-CCA tRNA 规则。

断网复用：

```bash
glycornascout reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out refs/human-rtstop \
  --build \
  --offline
```

离线复用会校验 `auto-build.yml` 中的 source ID、role、origin 和 checksum，不会回退到其他 provider 的同名文件。

## 4. 编写分析合同

保存为 `rt-stop-mapping.yml`：

```yaml
schema_version: 1
workflow: GlycoRNA RT-stop mapping
species: human
reference:
  mode: custom
  bundle: refs/human-rtstop/public-reference.zip
samples:
  - sample_id: H9_Input_run1
    condition: Input
    group: H9
    replicate: "1"
    template_role: SRR10075168
    fastq1: inputs/SRR10075168.fastq.gz
  - sample_id: H9_Input_run2
    condition: Input
    group: H9
    replicate: "2"
    template_role: SRR10075169
    fastq1: inputs/SRR10075169.fastq.gz
  - sample_id: H9_Enriched_run1
    condition: Enriched
    group: H9
    replicate: "1"
    template_role: SRR10075170
    fastq1: inputs/SRR10075170.fastq.gz
  - sample_id: H9_Enriched_run2
    condition: Enriched
    group: H9
    replicate: "2"
    template_role: SRR10075171
    fastq1: inputs/SRR10075171.fastq.gz
parameters:
  log2fc_strict_threshold: 1
  mapq: 30
output_dir: results/h9-rtstop
threads: 16
validate_fastq: true
execute: true
```

公开 workflow ID 写入 effective contract。内部 engine key 不属于公开接口，也不能作为输入 machine ID 使用。

## 5. 规划与执行

```bash
glycornascout identify --config rt-stop-mapping.yml --dry-run
glycornascout identify --config rt-stop-mapping.yml
```

执行生命周期如下：

1. 校验全部 FASTQ、参考资源和样本设计；
2. 在任务目录内物化 source-only 参考；
3. 运行分支特异的 RT-stop calling 与 source-site aggregation；
4. 把 source site 投影到基因组坐标并附加直接 RNA 注释；
5. 校验 candidates、evidence、conservation count 和公开回执；
6. 仅在公开结果完整后提交 `glycornascout-run.json`。

输出目录如下：

```text
results/h9-rtstop/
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
    archive-comparison.json
    rt-stop-statistics.tsv.gz
    native-results.tar.gz
```

## 6. 位点级结果的含义

每条 candidate 表示一个公开 RT-stop source-site projection，并显式保留 branch、source reference、source position、strand、genomic locus 和 RNA annotation。基因组坐标采用 0-based half-open 区间。`locus` 列是公开显示坐标；内部 source-site 与 reference join key 只供程序关联。

使用固定 250,000 reads 子集的 H9 公开示例验收快照如下：

| 指标 | 实测值 |
| --- | ---: |
| Candidate 行数 | 40,658 |
| Evidence 行数 | 40,658 |
| Annotation 记录 | 2,578 |
| 全部 RT-stop sites | 1,330 |
| Enriched source sites | 691 |
| Source-site assignments | 691 |
| Projected enriched sites | 854 |
| Unprojectable source sites | 94 |
| 唯一注释位点 | 484 |
| RNA coordinate entities | 9,111 |
| Enriched site 无 assignment | 0 |
| Assignment 无 enriched site | 0 |
| 重复 assignment ID | 0 |

导出后的 candidate 表前七列如下。公开 `export` 命令会分配稳定的
`Candidate-*` 标识：

```text
candidate_id	evidence_level	locus	rna_id	rna_type	annotation_locus	description
Candidate-000001	site	15:25041994-25041995(+)	URS000011E0DE_9606	snoRNA	15:25041973-25042040(+)	SNORD109B
```

公开 receipt 记录 route 与 species：

```text
{
  "status": "committed",
  "workflow": "GlycoRNA-RT-stop-mapping",
  "species": "human",
  "requested_species": null
}
```

仅当输入名称规范化后与公开值不同时，`requested_species` 才保留原始值，
例如 `synthetic_fixture` 规范化为 `custom`。对于 `human` 这类核心值，
规范化后的名称已经记录在 `species` 中，因此冗余字段为 `null`。

`rt-stop-statistics.tsv.gz` 与 native archive 中的 source-site conservation 检查保证每条 enriched source site 恰好对应一次 assignment。多条 genomic projection 不会重复增加原始 source count。

## 7. 导出公开结果

```bash
glycornascout export \
  --result results/h9-rtstop \
  --kind candidates \
  --out exports/h9-rtstop-candidates.tsv

glycornascout export \
  --result results/h9-rtstop \
  --kind evidence \
  --out exports/h9-rtstop-evidence.tsv

glycornascout export \
  --result results/h9-rtstop \
  --kind annotations \
  --out exports/h9-rtstop-annotations.json
```

导出统一使用公开 workflow 标识，不暴露内部 engine key 或旧 workflow 名称。相同脱敏规则适用于 CLI JSON、FASTA header、TSV 字段和用户可见错误。

## 8. 位点级 Motif 分析

site motif tool 读取任务原生 all-RT-stop 表，选择指定 group，并从任务参考中提取有方向性的 51-nt window：

```bash
glycornascout tool \
  --motif \
  --motif-mode site \
  --site-result results/h9-rtstop \
  --group H9 \
  --motif-methods ame \
  --out results/h9-rtstop-site-motif
```

`--flank` 默认每侧 25 bases，`--max-per-label` 默认在过滤前取 10,000 sites。少于 26 个已知碱基的 window 会被移除。结果记录输入与 library 的 SHA-256 身份，并严格区分 site-level 与 RNA-level 坐标。

## 9. 重跑、恢复与科学范围

只有中断结果的保存合同完全一致时，才可重新执行原始命令。原生执行层会自动给 Snakemake 传入 `--rerun-incomplete`，不存在额外的公开 rerun 子命令：

```bash
glycornascout identify --config rt-stop-mapping.yml
```

若 `glycornascout-run.json` 缺失或状态不是 `committed`，结果不完整。重试前检查 `.glycornascout-run-state.json` 与 `task-binding.json`。不要编辑已绑定文件，也不要把同一目录复用于不同样本设计。

本 workflow 报告 RT-stop site 及其映射 RNA 上下文。它保留原生 source-site count，同时允许一个 source site 产生多条 genomic projection 和直接 RNA annotation。投影失败会记录明确原因，不会用猜测 locus 替换。

常见检查：

- 每个 Input 与 Enriched group 至少两条独立记录；
- 参考包含全部必需 source role；
- `doctor` 报告有效的 Bowtie2 2.4.4 环境；
- source-site assignment 表没有缺失或重复 ID；
- 从 `analysis/result` 读取 candidate 和 evidence，而不是读取未完成的 `analysis/public`。

BLAST、二级结构与共享工具语义见[工具](../tools.zh.md)和[结果联动工具](tools.zh.md)。
