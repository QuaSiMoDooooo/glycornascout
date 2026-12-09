# GlycoRNA RT-stop mapping 完整 FASTQ 教程

## 输入

- GlycoRNA RT-stop mapping source-only 参考 ZIP 或 prepared 参考；
- 完整 FASTQ 文件；
- each Input 和 Enriched 组至少两条独立记录；
- YAML 设计。

## 示例

```bash
cp examples/site-analysis.yml rt-stop-mapping.yml
glycornascout identify --config rt-stop-mapping.yml
```

## 预期输出

Candidate 行保留：

- 来源位点 ID；
- 来源 branch 和位置；
- 投影后的基因组 locus 与链方向；
- projection 计数和来源；
- RNA 注释区间和身份。

## 下游 motif 分析

在同一条命令中运行 motif 分析：

```bash
glycornascout identify \
  --config rt-stop-mapping.yml \
  --mode site \
  --motif \
  --motif-cohort H9 \
  --motif-methods ame
```

准备好的 positive/control 窗口保存在 `analysis/motif/inputs/`；工具结果保存在 `analysis/motif/run/` 和 `analysis/motif/motif-result.json`。

## 验收

开发验收把 candidate、evidence、来源位点计数、projection 和注释与冻结 Web 基线比较。
