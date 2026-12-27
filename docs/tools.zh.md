# 下游工具

下游工具用于对已完成结果或外部 FASTA 文件运行 BLAST、RNA 二级结构比较和 motif
分析。新的鉴定任务与结果导出见[命令行](cli.zh.md)或 [Python API](python-api.zh.md)。
AME 和 FIMO 需要本地 CISBP-RNA 库，因此 motif 库准备也放在本页。

如需只校验工具请求，不发现原生运行时、也不启动子进程，可加 `--dry-run`。
命令只在 `<out>/.plan` 或 `--plan-dir` 指定目录写入 `config.json` 和
`effective.json`：

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --out blast-result \
  --dry-run
```

## 从结果中选择 RNA

```bash
glycornascout tool \
  --result /data/results/wga-glycorna \
  --rna-id URS000062D1CA_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

`--rna-name` 也接受已保存的注释名称。可用 `--group` 限定分组；一个 RNA 对应多个候选片段时，用候选 ID 指定片段。
WGA glycoRNA profiling 默认用 `--sequence-scope candidate` 选取精确候选片段。比较代表 RNA 的全长二级结构时，用 `--sequence-scope reference`，并提供结果目录和注释参考 ID；全长序列来自该任务选定的参考。

位点结果中，同一 RNA 标识若有多个注释区间，可用 `--interval` 指定 RNA 区间，例如 `chr1:1000-1100(+)`。新旧结果均可按 Results 显示的分组名称选择。
区间为 0-based 半开基因组坐标，须包括链方向。BLAST 和结构比较可从结果目录选择目标，或通过 `--target` 指定目标 FASTA。
使用 BLAST 或结构比较时，`--sequence-scope` 默认是 `candidate`；需要完整代表 RNA
时必须显式传入 `--sequence-scope reference`。

## BLAST

```bash
glycornascout tool \
  --blast \
  --query query.fa \
  --target target.fa \
  --blast-task blastn-short \
  --evalue 10 \
  --out blast-result
```

核心参数：

| 选项 | 默认值 | 含义 |
| --- | --- | --- |
| `--blast-task` | `blastn-short` | 短序列或标准核酸检索 |
| `--evalue` | `10` | 最大期望值，范围 `1e-20` 至 `100` |

结果包含 HSP 坐标、一致性、gap、链方向、query 覆盖度、比对序列，以及所用程序的路径和版本。

## 二级结构

```bash
glycornascout tool \
  --secondary-structure \
  --query query.fa \
  --target target.fa \
  --out structure-result
```

工具预测两条序列的结构，使用 RNAforester 对齐，并写入 RNAdistance 的树距离和字符串距离指标。

<a id="motif"></a>

## Motif 库准备 {: #motif-library-preparation }

请在官方 [CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php)
页面本地准备 CISBP-RNA 2.00 motif 数据：选择 Build `2.00`，获取 RBP info 与
PFMs，并保留合并 ZIP 或其解压目录。随后在本地准备一个物种的库：

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--species` 接受 `human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast`
或 `arabidopsis`。来源必须包含官方 `RBP_Information.txt` 表和 `pwms/` 目录
（或合并 ZIP 中的等价成员）。空 PWM 文件会记录为跳过条目，解析继续；返回 JSON
会报告 metadata motif 数、可用 motif 数、跳过的空 PWM 数，以及来源文件和已准备
库的校验信息。

准备过程完全在本地执行，并按内容校验值保存库。默认缓存遵循
`GLYCORNASCOUT_HOME`、`$XDG_CACHE_HOME/glycornascout` 或
`~/.cache/glycornascout`；`--cache-root` 可覆盖缓存根目录。准备过程在按物种
加锁后先写入临时位置，再替换已有库，因此非法表、损坏或不安全文件以及失败的写入
会保留已有有效库。
完成这项本地准备后，AME 和 FIMO 可离线复用该库。分析读取显式目录或已准备缓存。

AME 和 FIMO 按以下顺序选择库：

1. 显式 `--motif-resource-dir`（或 API `resource_directory`）；
2. 所选物种已准备的 CISBP-RNA 缓存；
3. 可选的本地运行时资源目录。

显式提供的目录只使用该目录；目录无效时会报错。仅 STREME 分析可直接无库运行：

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-methods streme \
  --out rna-motif-streme
```

<a id="motif_1"></a>

## Motif 分析 {: #motif-analysis }

Motif 分析同时支持位点级窗口和 RNA 级完整序列。`--motif-mode site` 是默认模式，
因此已有位点级命令的行为保持不变。

<a id="motif_2"></a>

### 位点级 motif 分析 {: #site-motif-analysis }

```bash
glycornascout tool \
  --motif \
  --motif-mode site \
  --site-result results/rt-stop-mapping \
  --group H9 \
  --motif-methods ame,fimo,streme \
  --out motif-result
```

支持新版分组归档，`--cohort` 仍可作为 `--group` 的别名。
位点级分析需要 bootstrap 提供的 `cd-hit-est`。选择 `ame` 时，即使
`--motif-methods` 未显式列出 `fimo`，GlycoRNAScout 也需要 MEME 的 `fimo`
来生成 AME 位置证据。运行前的 `doctor` 会报告这些依赖，并把已准备的 motif 库
作为可选 `motif_resources` 行报告；核心 doctor 退出状态由必需环境项决定。

AME 和 FIMO 需要按上述优先级取得有效的 CISBP-RNA 库。库缺失或无效时，工具会在
创建 Motif 输出目录前抛出 `ToolError`，并在错误中给出修复建议。仅 STREME 分析即使缓存为空且
未提供 `--motif-resource-dir` 也可以运行。

导出器读取任务原生的 `all-rtstop-sites.tsv`，在选定 cohort 内分开 `site_enriched=True` 与 `False`，再从任务参考中提取带方向信息的 51-nt 窗口。大组按固定随机种子采样并记录到 `site-motif-summary.json`。已知碱基少于 26 个的窗口会在原生解析前删除。
原生位点的 `reference_position` 为 0-based。人类 GlycoRNA RT-stop mapping 的 Repeat 分支成员 RNA ID
会经 `repeat_segments.tsv` 映射到 `Repeat_regions` 容器中的区间，并在提取带方向窗口前按记录的序列 SHA-256 校验；`sites.tsv` 的 `position` 表示窗口内 1-based 中心位置。
从保存结果提取时，`--flank` 默认为中心两侧各 25 nt，`--max-per-label` 默认为过滤前每种标签最多 10,000 个位点。
motif 打分固定使用 51 nt 窗口，默认方法为 `ame,fimo,streme`。

直接提供位点级输入时，须同时给出 `--workflow "GlycoRNA RT-stop mapping"`、
`--species`、`--sequences` 和 `--sites`。所选流程必须支持位点级 GlycoRNA RT-stop mapping 输入。

### RNA 级 motif 分析

RNA 级分析比较正向组和对照组的完整 RNA FASTA。每组先按完全相同序列去重，
去重后至少需要 5 条不同序列。`--workflow`、`--sites`、`--sequences` 和
`--site-result` 在该模式下会被拒绝。

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --motif-methods ame,fimo,streme \
  --out rna-motif-result
```

`--motif-annotations` 为可选项。TSV 必须包含 `label` 与 `sequence_id`，
还可提供 `rna_id`、`rna_name` 和 `rna_type`。原生结果写入 `mode: "rna"`、
完整 RNA 的 5′ 到 3′ 坐标、精确去重统计，以及显著 motif 在正向 RNA 上的位置。

方法：

- AME 富集分析；
- FIMO motif occurrence；
- STREME motif 发现。
