# 快速开始

## 1. 确认运行时

```bash
glycornascout doctor
```

开始完整 FASTQ 分析前，先解决全部缺失项。

## 2. 选择流程

```bash
glycornascout catalog --route rna
glycornascout catalog --route site
```

结合[流程选择指南](workflows/index.md)判断实验设计对应的流程。

## 3. 准备 FASTQ 与设计文件

FASTQ 保留在本机或共享存储中，通过路径引用。YAML 设计声明流程、物种、参考模式、样本和分析参数。

## 4. 校验配置

设置：

```yaml
execute: false
```

然后运行：

```bash
glycornascout identify --config analysis.yml
```

这样只生成任务配置，不启动 Snakemake。

## 5. 运行分析

设置 `execute: true` 后运行：

```bash
glycornascout identify --config analysis.yml
```

## 6. 查看结果

结果根目录包含：

```text
analysis/result/
  candidates.tsv
  evidence.tsv
  qc.tsv
  candidate-annotations.json
  rna-distribution.json
  native-results.tar.gz
config.yaml
task-binding.json
glycornascout-run.json
report.html
```

字段和下游联动入口见[输出目录](output-layout.md)。
