# WGA glycoRNA profiling 完整 FASTQ 教程

## 输入

- 参考 ZIP 或 prepared WGA glycoRNA profiling 参考；
- 完整 FASTQ 文件；
- 每个来源 cohort 一个 Input 和一个纯化文库；
- YAML 设计。

## 示例

```bash
cp examples/rna-analysis.yml wga-glycorna.yml
glycornascout identify --config wga-glycorna.yml
```

## 预期检查

原生配置记录：

- 实际独立文库数 `N`；
- 严格预筛 `count > counts_per_library × N`；
- mapped-read denominator；
- 匹配的 capture/Input 比较；
- 单侧右尾 Fisher 检验；
- 独立 BH family；
- 实际生效的 FDR 和 RPM fold 阈值。

## 验收

WGA glycoRNA profiling 开发验收把 candidate 表、evidence 表、样本计数和原生鉴定产物与冻结 Web 基线比较。
