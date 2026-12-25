# 鉴定

`glycornascout identify` 运行分析 YAML 中选定的流程。
请指定流程和物种、列出 FASTQ 文件，并选择参考。配置示例见[输入结构](input-schema.zh.md)。

```bash
glycornascout identify --config analysis.yml
```

## 执行顺序

1. 先规划任务，查看 `config.json` 和 `effective.json`。
2. 指定自定义参考 `root` 或 `bundle`，也可以启用 Auto-build。
   若 Web 集成已准备匹配的参考，可使用 `prepared`。
3. 设置 `execute: true` 运行分析。启用校验时，流程检查 FASTQ 文件和配对读段名称，
   并按设定的线程数运行分析。
4. 在输出目录查看候选、证据、质控、注释、分布，以及运行记录 `glycornascout-run.json`。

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

此模式在校验包配置结构后，只向 `output_dir` 写入 `config.json` 和 `effective.json`。
它不解析原生运行环境、不读取 FASTQ、不解包或构建参考、不修改外部参考目录、不改变进程环境，
也不启动任何进程，即使 `reference.auto_build.execute` 为 `true`。本地 `root` 和
`bundle`/`zip` 仍会执行存在性、manifest 安全性和归档可读性检查，因为这些属于输入校验；
但不会解包或构建。

命令行形式 `glycornascout identify --config analysis.yml --dry-run` 即使遇到 YAML 中的
`execute: true`，也会强制采用相同的纯规划行为。

实际运行时须设为 `execute: true`；使用 auto-build 时还须启用
`reference.auto_build.execute`，并使用新的 `output_dir`。干净安装通常先生成
`custom` 参考，再把生成的 `public-reference.zip` 传入分析合同。外层
`execute: true` 与 `reference.auto_build.execute: false` 会因语义歧义被立即拒绝。

## FASTQ 校验

`validate_fastq: true` 会执行完整 FASTQ 与 gzip 校验，并检查配对 read 的名称和数量。只有在另一个已验收系统已经完成相同检查时才设为 `false`。
