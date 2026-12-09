# 下游工具

下游工具读取已完成的结果目录或外部 FASTA 文件。

## 从结果中选择 RNA

```bash
glycornascout tool \
  --result /data/results/wga-glycorna \
  --rna-id URS0001BC57AD_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

`--rna-name` 也接受已保存的注释名称。可用 `--group` 限定分组；一个 RNA 对应多个候选片段时，用候选 ID 指定片段。
WGA glycoRNA profiling 默认用 `--sequence-scope candidate` 选取精确候选片段。比较代表 RNA 的全长二级结构时，用 `--sequence-scope reference`，并提供结果目录和注释参考 ID；全长序列来自该任务选定的参考。

位点结果中，同一 RNA 标识若有多个注释区间，可用 `--interval` 指定 RNA 区间，例如 `chr1:1000-1100(+)`。新旧结果均可按 Results 显示的分组名称选择。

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
| `--evalue` | `10` | 最大期望值 |

结果包含 HSP 坐标、一致性、gap、链方向、query 覆盖度、比对序列和可执行程序溯源。

## 二级结构

```bash
glycornascout tool \
  --secondary-structure \
  --query query.fa \
  --target target.fa \
  --out structure-result
```

工具预测两条序列的结构，使用 RNAforester 对齐，并写入 RNAdistance 的树距离和字符串距离指标。

## Motif 分析

```bash
glycornascout tool \
  --motif \
  --site-result results/rt-stop-mapping \
  --group H9 \
  --motif-methods ame,fimo,streme \
  --out motif-result
```

支持新版分组归档，`--cohort` 仍可作为 `--group` 的别名。

导出器读取任务原生的 `all-rtstop-sites.tsv`，在选定 cohort 内分开 `site_enriched=True` 与 `False`，再从任务参考中提取带方向信息的 51-nt 窗口。大组按固定随机种子采样并记录到 `site-motif-summary.json`。已知碱基少于 26 个的窗口会在原生解析前删除。

方法：

- AME 富集分析；
- FIMO motif occurrence；
- STREME motif 发现。
