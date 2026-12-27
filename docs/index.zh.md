# GlycoRNAScout

GlycoRNAScout 通过命令行或 Python API，从 FASTQ 文件分析 glycoRNA、细胞表面 RNA
和 ER-RNA。新的 RNA 级富集或丰度研究可使用 General Pipeline；需要特定文献实验设计
及其原生统计证据时，可选用 12 套已发表流程。

GlycoRNAScout 支持 Linux x86-64、glibc 2.39 或更新版本，以及 Python 3.11 至
3.13。请从 GitHub Releases 安装 `v0.1.1` wheel。下载、可选校验、`bootstrap`
和 `doctor` 步骤见[安装](installation.zh.md)。

<a id="start"></a>

## 从这里开始

安装后，无需 FASTQ、参考下载或原生工具，即可验证 wheel 并读取随包结果：

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

导出文件包含真实 WGA 公开结果中的 39 个候选。[快速开始](quickstart.zh.md)继续介绍
流程选择、参考准备、`analysis.yml`、`identify`、结果导出和下游工具。

<a id="workflows"></a>
<a id="package"></a>

## 分析流程

- [General Pipeline](workflows/general-pipeline.zh.md) 用于 `input` 与 `enriched`
  文库之间的 RNA 级富集比较，也用于仅含 Input 文库的丰度检出。默认预处理不裁剪，
  也不捕获 UMI。
- 12 套文献流程保留各自来源方法的捕获设计、归一化和统计证据。见
  [流程选择指南](workflows/index.zh.md)。

`glycornascout catalog --json` 会列出每个流程稳定的 `public_id` 和便于阅读的
`display_name`。命令行 `--workflow` 和 YAML 的 `workflow` 均可填写任一完整值。

<a id="references-results"></a>

## 参考与结果

使用 `glycornascout reference --build` 让 GlycoRNAScout 获取并处理所需来源文件，
生成供 `analysis.yml` 使用的 `public-reference.zip`；也可提供兼容的本地 `custom`
根目录或 bundle。完成的任务提供候选表、证据表、QC、RNA 注释、RNA 分布、HTML
报告和原生结果。可用 `glycornascout export` 导出稳定的 TSV 或 JSON 文件。

<a id="tools"></a>

## 下游工具

完成分析后，可运行 BLAST、RNA 二级结构比较，以及位点级或 RNA 级 motif 分析。
[下游工具](tools.zh.md)说明输入选择和输出文件，也说明如何在本地准备可选的
CISBP-RNA 2.00 motif 库。仅运行 STREME 时不需要 motif 库。

<a id="help"></a>

## 获取帮助

bootstrap、运行环境、下载、参考校验、输出目录和结果读取问题见
[故障排查](troubleshooting.zh.md)。

公开站点提供 `latest` 渠道，跟随当前 GitHub Release；`dev` 渠道展示 `main` 分支的
最新文档。两个渠道都提供对应的中英文页面。
