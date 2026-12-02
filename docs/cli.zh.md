# 命令行

```text
glycornascout --help
glycornascout catalog [--route site|rna] [--json]
glycornascout identify --config analysis.yml
glycornascout identify --config analysis.yml --mode site --motif --motif-cohort H9
glycornascout reference --workflow WORKFLOW --species SPECIES --out DIR [--build]
glycornascout tool --result DIR --rna-id ID --blast --query QUERY --out DIR
glycornascout tool --site-result DIR --cohort NAME --motif --out DIR
glycornascout doctor [--json]
```

## catalog

`catalog` 不需要原生运行时。

## identify

`identify` 解析原生运行时并执行选定的流程。对于位点级流程，`--motif` 在鉴定后运行 AME/FIMO/STREME。使用 `--motif-methods`、`--motif-cohort`、`--motif-flank`、`--motif-max-per-label`、`--motif-reference-cache` 和 `--motif-resource-dir` 控制附加分析。

## reference

`reference` 写入 auto-build 来源计划。`--download` 下载全部已解析 URL，`--build` 下载并编译可供任务使用的原生参考 ZIP。核心物种使用冻结的跨数据库来源合同。`surface`、`merr`、`amour`、`scoops` 和 `ont` 可通过 Ensembl 解析非核心物种。`--spec` 用于显式提供程序链接，尤其适合需要跨数据库来源的流程。

## tool

必须且只能选择一项：

- `--blast`
- `--secondary-structure`
- `--motif`

## doctor

`doctor` 为运行时组件或外部可执行程序输出一行状态。任一检查失败时进程返回状态 1。
