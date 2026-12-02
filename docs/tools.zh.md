# 下游工具

下游工具读取已完成的结果目录或外部 FASTA 文件。

## 从结果中选择 RNA

```bash
glycornascout tool \
  --result /data/results/cell24 \
  --rna-id URS0001BC57AD_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

`--rna-name` 通过公开名称选择同一条记录。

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
  --site-result results/cell21 \
  --cohort H9 \
  --motif-methods ame,fimo,streme \
  --out motif-result
```

导出器读取任务原生的 `all-rtstop-sites.tsv`，在选定 cohort 内分开 `site_enriched=True` 与 `False`，再从任务参考中提取带方向信息的 51-nt 窗口。大组按固定随机种子采样并记录到 `site-motif-summary.json`。已知碱基少于 26 个的窗口会在原生解析前删除。

方法：

- AME 富集分析；
- FIMO motif occurrence；
- STREME motif 发现。
