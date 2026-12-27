# 输出目录

```text
<output_dir>/
  analysis/
    native/
    public/
      candidates.tsv
      evidence.tsv
      candidate-annotations.json
    result/
      candidates.tsv
      evidence.tsv
      qc.tsv
      alignment-summary.json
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
  config.json
  effective.json
  config.yaml
  task-binding.json
  glycornascout-run.json
  native-samples.tsv
  workflow.log
```

Prepared-reference 任务还保留 `reference-source-binding.json` 和任务内 `reference-runtime/`。Auto-build 或上传任务增加 `reference-build.json`。原生配置位于 `native-template/main/config/config.json`；`native-results.tar.gz` 包含实际生效的原生配置。

## 候选字段

多组任务保留各组的原生定量和统计表，公开结果保留 Group。Python 用户可用 `ResultRepository.sections()` 读取样本、比较、比对、质量控制和证据摘要，用 `export_table()` 导出符合 WebServer 展示口径的候选、证据、样本或比对 TSV。导出写入新文件，保留原始产物。

`distribution()` 保留原生计量单位，并区分计量不可用和候选集合为空。`reproduction()` 列出已生效的参数和可用的公开运行记录；逐组原生配置保留在原任务目录。

字段随原生流程变化。共同关联包括：

- 原生候选身份；
- 公开 RNA 或位点身份；
- 该流程原有的统计证据；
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

坐标遵循该流程原有的坐标定义。基因组区间采用 0-based half-open 坐标，并显式保存链方向。

## 运行元数据

`identify` 与 `AnalysisResult` 返回 `analysis/public/` 下的公开产物路径。
其中 `configuration` 指向规范化的包输入 `config.json`。`effective.json` 的
`planned` 表示只完成包配置校验，`bound` 表示已绑定原生输入。已提交的
`glycornascout-run.json` 表示结果完整。`planned` 目录在仅 `execute` 改变、其余配置
完全相同时，可在同一 `output_dir` 升级为执行；任何输入、参考、流程、参数或样本设计
变化都会在执行前停止。`bound` 目录可在配置相同时恢复。其余配置变化时应选择新的
`output_dir`。
任务原有的 `config.yaml`、运行日志、实际运行的工具与命令记录和原始结果保留复现所需信息。
对外分享可使用 `native` 导出的归档，重放原生执行则使用任务保存的原件。

`glycornascout-run.json` 记录：

- GlycoRNAScout 流程和路线；
- 原生运行时路径；
- 任务配置路径；
- candidate 路径；
- candidate、evidence 与 annotation 产物的路径、大小、行数／记录数和 SHA-256；
- 按候选行顺序分配的 `Candidate-NNNNNN` 标识；
- report 路径；
- Python 运行时。

对于带文件清单的 `schema_version: 2` 运行记录，结果读取器会拒绝缺失
`committed` 状态、`staging` 记录、指向 `analysis/public` 之外的路径、大小或
校验值不符、行数不符、非公开 candidate ID，以及引用未知 candidate 的注释。
因此公开候选列表、查找、注释与导出共用运行记录中的同一套有序命名空间。已有
`.glycornascout-run-state.json` 的任务只有在状态为 `committed` 的运行记录逐项校验全部公开文件后
才允许公开读取。即使磁盘上仍有 candidate 表，`failed` 与 `staging` 任务也
一律拒绝；只有引擎可在发布前通过内部入口读取 `staging` 结果。

新运行记录使用 `schema_version: 3` 与 `path_schema: task-relative-v1`，并额外记录
`result-sections.json` 和 `rna-distribution.json`；原生流程产生
`samples.tsv` 或 `alignment.tsv` 时也会一并记录。`sections()`、
`distribution()`、候选视图及所有公开导出都会在读取前重新校验运行记录。
一旦运行记录为 `committed`，即使状态文件仍残留旧的 `staging`，运行记录仍是唯一
公开读取依据。

完整任务目录可以整体迁移，无需改写科学产物。任务相对运行记录会在新根目录继续解析：

```bash
mv /path/to/completed-task /path/to/new-parent/completed-task
glycornascout results migrate --result /path/to/new-parent/completed-task --dry-run
glycornascout results migrate --result /path/to/new-parent/completed-task
glycornascout export \
  --result /path/to/new-parent/completed-task \
  --kind candidates \
  --out /path/to/candidates.tsv
```

`migrate` 在写入前校验记录中的全部结果文件。首次实际迁移会把原运行记录保留为
`.glycornascout-run.pre-relative-paths.json`。越界路径、缺失文件、字节变化、
非法 candidate 关联或损坏注释都会使公开读取保持禁用，直到迁移后的运行记录及其中
列出的全部文件通过校验。

已有公开结果目录但缺少运行记录时直接拒绝。兼容路径必须显式：无状态字段的早期
运行记录仍可读取；完全没有运行记录的原生结果必须提供
`.glycornascout-result-compatibility.json`，并声明
`kind: legacy-result` 与 `candidate_namespace: native`。打包示例由
`kind: packaged-example` 的校验固定标记明确识别。两类兼容路径中的原有
candidate 连接键都按候选行顺序唯一投影为 `Candidate-NNNNNN`，候选列表、
查找、注释、证据与导出共用该映射。

对于随包安装，`runtime.selection.unified_root` 与
`runtime.selection.registry_directory` 指向由 wheel 解包并校验后的实际运行时；
构建时使用的上游路径保留在 `source_unified_root` 与
`source_registry_directory` 中，供核对来源。

任务配置、原生配置和 `native-results.tar.gz` 保存完整科学结果与可复现记录。

`keep_intermediates: false` 会在转换和报告生成后删除 `analysis/native/data`，保留 cohort 表、原生配置、样本报告、日志、参考和压缩后的原生结果归档。设为 `keep_intermediates: true` 可保留批量比对和预处理文件。

设置 `AnalysisConfig.motif`，或在位点级流程中使用 `identify --motif` 时，会生成 `analysis/motif/`。

独立执行 `tool --motif` 时，原生 `request.json` 与 `result.json` 会记录所选
`mode`。位点级模式使用 `sequences.fasta` 和 `sites.tsv`；RNA 级模式使用
`positive.fasta`、`control.fasta` 以及可选的 `annotations.tsv`。
