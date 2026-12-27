# 故障排查

如果分析无法启动，先检查已安装的工具和资源：

```bash
glycornascout doctor --json
```

退出状态 1 表示必需项检查失败。请按对应行的提示修复。运行 motif 分析时，还可查看
`motif_resources` 行，确认可选 CISBP-RNA 库的状态。

<a id="bootstrap"></a>

## 找不到 conda、mamba 或 micromamba {: #bootstrap-solver }

错误：

```text
No conda-compatible bootstrap solver was found
```

请将 `micromamba`、`mamba` 或 `conda` 加入 `PATH` 并确保可执行，或用
`--solver` 指定已安装的工具：

```bash
glycornascout bootstrap --solver micromamba --execute
```

<a id="bootstrap_1"></a>

## bootstrap 下载失败 {: #bootstrap-download }

失败运行会写入 `in_progress` 或 `failed` bootstrap 安装记录，并保留已有工具安装
目录供恢复。重新执行：

```bash
glycornascout bootstrap --execute
```

命令会原地更新已有工具安装目录。成功后再次运行
`glycornascout doctor --json`。

<a id="bootstrap-prefix"></a>

## 断网复用已安装的工具 {: #offline-bootstrap }

离线复用要求主环境、Salmon 1.10.0 环境和 Bowtie2 2.4.4 环境均有 `conda-meta`
记录，并具有有效 bootstrap 记录：

```bash
glycornascout bootstrap --offline --execute
```

缺少依赖时请恢复网络并执行普通 bootstrap。离线模式只使用已验证的环境。

Salmon 1.10.0、MEME 5.5.8 与 samtools 1.24 对 ICU 和 zlib 的约束无法在同一
Conda 环境中同时满足。请保留独立的 Salmon 环境。bootstrap 和 `doctor` 均按包内
native-tool manifest 解析每个可执行文件。

<a id="_2"></a>

## 原生工具版本不匹配 {: #native-tools }

`doctor` 会报告可执行文件、预期版本和实测输出。请保持
`native-tools/manifest.json` 和已安装可执行文件不变，并安装到一个新的工具目录：

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-clean"
glycornascout bootstrap --execute
glycornascout doctor --json
```

后续分析使用已验证的工具安装目录。

<a id="_3"></a>

## 运行时检查失败 {: #runtime-check }

`doctor` 可能报告随包运行时缺失或无效。请检查缓存位置是否可写、空间是否足够。
未完成的缓存可以删除，下一次命令会从 wheel 重新生成。完成后请保持缓存文件不变。

缓存使用 `GLYCORNASCOUT_HOME`、`$XDG_CACHE_HOME/glycornascout` 和
`~/.cache/glycornascout` 中第一个可写位置。默认位置不合适时，可设置其中一个变量。

<a id="_4"></a>

## 离线参考规划失败 {: #offline-reference }

离线规划使用完整来源 YAML 或已保存计划。请先在有网络时生成计划：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/reference \
  --build \
  --offline
```

命令会查找 `/path/to/reference/auto-build.yml`。文件不存在时，请在有网络时先准备模板：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/reference \
  --write-template auto-build.yml
```

也可用 `--spec /path/to/source.yml` 提供显式来源文件。

<a id="motif"></a>

## Motif 库缺失或无效 {: #motif-library }

出现以下错误：

```text
Motif library is unavailable for Homo_sapiens
Prepared Motif library is invalid
Motif resource directory is invalid
```

表示请求了 AME 或 FIMO，但没有可用的 CISBP-RNA motif 库。请从官方
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面下载
Build 2.00 的 RBP info 与 PFMs，再从合并 ZIP 或其解压目录准备所选物种：

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` 必须指向官方表和 PWMs。准备过程先校验内容并写入临时位置，再替换
正式库，因此非法来源或写入失败会保留已有有效库。如果缓存需要放在默认位置之外，
可用 `--cache-root`；默认
位置遵循 `GLYCORNASCOUT_HOME`、`$XDG_CACHE_HOME/glycornascout` 或
`~/.cache/glycornascout`。

显式 `--motif-resource-dir`（或 API `resource_directory`）优先于已准备缓存。显式
目录只使用该目录，无效时会报错。可运行 `glycornascout doctor --json` 查看可选
`motif_resources` 行。仅运行 STREME 时传入 `--motif-methods streme`，即使缓存为空
且没有显式资源目录也可执行。必需库错误发生在创建 Motif 输出目录之前。

<a id="origin-checksum"></a>

## 来源缓存的来源或校验值不一致 {: #source-cache }

来源缓存按 source ID、role、provider、URL、文件名、格式和 checksum 绑定。不同
origin 或 checksum 需要重新下载并校验。

请选择干净输出目录。确认错误指向生成缓存后，才可删除该特定失败缓存；请保留输入
FASTQ 和已成功完成的结果。

<a id="_5"></a>

## 参考来源下载被中断 {: #download-interrupted }

下载器会在持久化缓存中保留未完成的 `.part` 字节与 `.part.json` 诊断信息
（`GLYCORNASCOUT_DOWNLOAD_CACHE`，或位于 `GLYCORNASCOUT_HOME`、`XDG_CACHE_HOME`
或 `~/.cache` 下的默认缓存）。按同一来源计划重新执行相同的 `glycornascout reference`
或 `identify` 命令即可从最后一个已验证检查点继续。下载器先确认服务器上的文件仍与
此前一致，再请求下一段字节范围。即使此前输出未能写入，完整且校验通过的来源文件
仍会直接复用。
`allow_network: false` 只接受完整且已验证的缓存条目。传输中断后应保留有效的
`.part` 文件。永久 HTTP 错误、校验值不一致与本地 I/O 错误会分别报告并停止构建。

<a id="_6"></a>

## 输出目录包含不同计划 {: #output-conflict }

`Existing plan file differs from the requested contract` 表示该目录已经保存了
另一套配置的计划。命令会报告不同的配置字段。

请使用新的 `output_dir`。命令会按已有计划校验 `config.json` 和 `effective.json`。

<a id="_7"></a>

## 运行被中断 {: #interrupted-run }

先检查 `.glycornascout-run-state.json`、`glycornascout-run.json` 和
`task-binding.json` 状态。若状态为 `failed` 或 `staging` 且 `recoverable: true`，
请用相同的输出或计划目录重新执行原来的 `glycornascout identify` 或
`glycornascout tool` 命令。原生执行会调用 Snakemake `--rerun-incomplete`。请保持
绑定配置、运行时、运行记录和无关用户文件不变。

`glycornascout-run.json` 中的 `status: committed` 表示结果完整。无法安全恢复的
运行应使用新目录。

<a id="_8"></a>

## 移动或损坏的结果无法打开 {: #result-migration }

先在不写盘的情况下校验结果：

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
```

schema-2 运行记录的绝对路径仍指向旧任务根时，完整移动目录后可去掉 `--dry-run` 再
执行。schema-3 运行记录已使用任务内相对路径。

请保持运行记录和全部结果文件不变。公开读取会逐项校验运行记录列出的文件；任一
candidate、evidence、annotation、sections 或 distribution 文件缺失、字节变化、
重复、越出任务目录，或引用未知公开 candidate ID 时都会停止。

<a id="_10"></a>

## 报告问题 {: #report-issue }

请包含：

- `python -m pip show glycornascout` 的版本；
- 平台和 Python 版本；
- 执行的命令或 Python 调用；
- 失败的 `doctor` 行；
- 已移除凭证与私有路径的错误文本。

问题提交地址：<https://github.com/QuaSiMoDooooo/glycornascout/issues>。
