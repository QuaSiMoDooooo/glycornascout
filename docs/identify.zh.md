# 鉴定

`glycornascout identify` 校验一份 YAML 设计，并将任务交给选定的原生流程。

```bash
glycornascout identify --config analysis.yml
```

## 执行顺序

1. 加载并校验 YAML 结构。
2. 解析原生运行时与统一注册表。
3. 将样本角色转换为选定的原生设计。
4. 选择 prepared、custom 或 auto-build 参考处理方式。
5. 校验 FASTQ 文件和配对 read 名称。
6. 准备原生模板与配置。
7. 按配置的线程预算运行 Snakemake。
8. 将原生输出转换为 candidates、evidence、QC、注释和分布产物。
9. 可选：生成 positive/control 位点窗口并运行 AME、FIMO 或 STREME。
10. 写入 `glycornascout-run.json`。

## 一站式位点 motif 分析

GlycoRNA RT-stop mapping 可以在同一次 `identify` 中运行 motif 分析：

```bash
glycornascout identify \
  --config rt-stop-mapping.yml \
  --mode site \
  --motif \
  --motif-cohort H9 \
  --motif-methods ame,fimo \
  --motif-flank 25
```

motif 输入和输出写入 `analysis/motif/`。`motif-result.json` 记录窗口准备、来源归档、选定方法和工具结果。Python API 通过 `AnalysisConfig` 的 `motif` 部分使用同一套行为。

## 仅生成配置

```yaml
execute: false
```

该模式写入原生任务配置，不启动 Snakemake。

## FASTQ 校验

`validate_fastq: true` 会执行完整 FASTQ 与 gzip 校验，并检查配对 read 的名称和数量。只有在另一个已验收系统已经完成相同检查时才设为 `false`。
