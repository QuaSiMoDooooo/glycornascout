# 输出目录

```text
<output_dir>/
  analysis/
    native/
    result/
      candidates.tsv
      evidence.tsv
      qc.tsv
      candidate-annotations.json
      rna-distribution.json
      native-results.tar.gz
    motif/
      inputs/
      run/
      motif-result.json
  report.html
  native-template/
  reference-runtime/
  config.yaml
  task-binding.json
  glycornascout-run.json
  native-samples.tsv
  workflow.log
```

Prepared-reference 任务还保留 `reference-source-binding.json` 和任务内 `reference-runtime/`。Auto-build 或上传任务增加 `reference-build.json`。原生配置位于 `native-template/main/config/config.json`；`native-results.tar.gz` 包含实际生效的原生配置。

## 候选字段

字段随原生流程变化。共同关联包括：

- 原生候选身份；
- 公开 RNA 或位点身份；
- 原生证据单位；
- 条件和比较；
- 来源注释；
- 已定义的序列或坐标字段。

## 注释字段

`candidate-annotations.json` 分开保存：

- 主参考 ID 和 RNA 名称；
- 替代 ID 和名称；
- 基因组区间；
- RNA 或来源序列区间；
- 长度和长度口径；
- 来源记录及无法解析映射的原因。

坐标遵循原生路线合同。基因组区间采用 0-based half-open 坐标，并显式保存链方向。

## 运行元数据

`glycornascout-run.json` 记录：

- package 流程和路线；
- 原生运行时路径；
- 任务配置路径；
- candidate 路径；
- report 路径；
- Python 运行时。

任务配置、原生配置和 `native-results.tar.gz` 保存完整科学结果与可复现记录。

`keep_intermediates: false` 会在转换和报告生成后删除 `analysis/native/data`，保留 cohort 表、原生配置、样本报告、日志、参考和压缩后的原生结果归档。设为 `keep_intermediates: true` 可保留批量比对和预处理文件。

设置 `AnalysisConfig.motif`，或在位点级流程中使用 `identify --motif` 时，会生成 `analysis/motif/`。
