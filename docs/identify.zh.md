# 鉴定

`glycornascout identify` 校验一份 YAML 设计，并将任务交给选定的原生流程。

```bash
glycornascout identify --config analysis.yml
```

## 执行顺序

1. 加载并校验 YAML 结构。
2. 解析路径并计算有效配置，不探测原生运行时。
3. 只写入 `config.json` 和 `effective.json`。
4. 仅当 `execute: true` 时发现并激活原生运行时与统一注册表。
5. 载入选定的 custom `root`/`bundle` 或 Auto Build 产物。`reference.mode:
   prepared` 分支只用于 Web 集成已经准备好的载荷，不是 wheel 的自包含默认流程。
6. 校验 FASTQ 文件和配对 read 名称。
7. 准备原生模板与配置。
8. 按配置的线程预算运行 Snakemake。
9. 将原生输出转换为 candidates、evidence、QC、注释和分布产物。
10. 可选：生成 positive/control 位点窗口并运行 AME、FIMO 或 STREME。
11. 写入 `glycornascout-run.json`。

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
