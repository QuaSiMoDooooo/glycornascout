# 结果联动工具教程

## 用候选片段检索

BLAST 默认使用 `blastn-short`，E 值上限为 `10`。目标来自结果目录时，默认使用候选序列。
对 WGA glycoRNA profiling 而言，这就是精确富集片段。

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-id URS000062D1CA_10090 \
  --sequence-scope candidate \
  --blast \
  --query query.fa \
  --out results/blast-rna-one
```

## 比较全长结构

`--sequence-scope reference` 从任务绑定的参考中读取代表 RNA 的完整序列。
默认值为 `candidate`，即使用精确候选片段。
`reference-structure.fa` 应提供用于比较的 FASTA 序列。若多个候选均匹配，
可指定分组，或使用导出候选表中的候选 ID。

```bash
glycornascout tool \
  --result results/wga-glycorna-pmn \
  --rna-id URS000062D1CA_10090 \
  --secondary-structure \
  --sequence-scope reference \
  --query reference-structure.fa \
  --out results/structure-rna-one
```

## 运行位点 motif

准备：

- `sequences.fa`，含唯一 ID 和按 5′ 到 3′ 方向排列的序列。
- `sites.tsv`，含 `site_id`、`sequence_id`、`position` 和 `label`。`position`
  是对应 FASTA 序列中从 1 开始计数的中心位置。`positive` 和 `control` 各至少五个位点，
  每个居中的 51 nt 窗口至少有 26 个已知碱基。

然后运行：

AME 和 FIMO 需要本地准备的 CISBP-RNA 2.00 库。请从官方
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面
获取 Build 2.00 的 RBP info 与 PWMs，并从合并 ZIP 或其解压目录准备 Human 缓存：

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

仅运行 STREME 时使用 `--motif-methods streme`，不需要库。显式
`--motif-resource-dir` 优先于已准备缓存。缓存路径、失败行为和 Python API
用法见[下游工具](../tools.md)。

```bash
glycornascout tool \
  --motif \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --sequences sequences.fa \
  --sites sites.tsv \
  --motif-methods ame,fimo,streme \
  --out results/motifs
```

默认运行 AME、FIMO 和 STREME。若从已保存的 RT-stop 结果提取输入，用 `--site-result`
替换这四项显式输入。有多个分组时须用 `--group` 选择。提取时默认取中心两侧各 25 nt，
过滤前每种标签最多抽取 10,000 个位点。

## 比较完整 RNA 序列

RNA 级分析读取一个完整正向 FASTA 和一个完整对照 FASTA。序列按提交时的
5′ 到 3′ 方向比较。每组先按完全相同序列去重，去重后至少保留 5 条不同序列。
可选注释表使用 `label` 和 `sequence_id`，并可使用 `rna_id`、`rna_name`
和 `rna_type`。

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --motif-methods ame,fimo,streme \
  --out results/rna-motifs
```

`--workflow`、`--sites`、`--sequences`、`--flank` 和 `--max-per-label`
等位点级选项不适用于 RNA 级分析。

## 执行前规划

加 `--dry-run` 可校验工具请求，但不准备输入，也不启动运行时：

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --out results/blast-plan \
  --dry-run
```

默认只在 `results/blast-plan/.plan` 下写入 `config.json` 和 `effective.json`。

核验计划后，去掉 `--dry-run` 并复用相同的 `--out` 与 `--plan-dir`，即可执行同一请求：

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --out results/blast-plan
```

仅当 `execute` 发生变化时，计划目录会在原位置平滑升级。查询序列、目标、流程、
物种、工具模式、输出路径及其他全部有效参数必须保持一致。任何实质字段变化都会
以 fail-closed 方式拒绝，并报告不一致的 JSON 字段路径；不同请求应使用新的输出目录。

`planned` 任务可在同一目录升级为可执行任务。`bound` 任务只能在合同完全一致时重跑，
并保持 `bound` 状态；原生执行本身已自动传入 `--rerun-incomplete`。`bound` 或可执行计划
不能降级为 `--dry-run`，一个任务也不能覆盖另一个任务的计划。
