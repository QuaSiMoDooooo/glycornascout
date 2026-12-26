# 故障排查

先取得机器可读环境报告：

```bash
glycornascout doctor --json
```

任一必需项失败时，命令返回状态 1。开始分析前请先修复报告中的必需项。可选
`motif_resources` 行单独报告 CISBP-RNA 库状态，与必需检查分开。

## bootstrap 求解器缺失

错误：

```text
No conda-compatible bootstrap solver was found
```

安装 `micromamba`、`mamba` 或 `conda`，或显式指定：

```bash
glycornascout bootstrap --solver micromamba --execute
```

指定求解器必须可从 `PATH` 执行。

## bootstrap 下载失败

失败运行会写入 `in_progress` 或 `failed` receipt，并保留所选 prefix 供恢复。重新执行：

```bash
glycornascout bootstrap --execute
```

命令会原地更新已有 prefix。成功后再次运行
`glycornascout doctor --json`。

## 离线 bootstrap 无法复用 prefix

离线复用要求主环境、Salmon 1.10.0 环境和 Bowtie2 2.4.4 环境均有
`conda-meta` 记录，并具有有效 bootstrap receipt：

```bash
glycornascout bootstrap --offline --execute
```

缺少 package 时请恢复网络并执行普通 bootstrap。离线模式只使用已验证的环境。

Salmon 1.10.0、MEME 5.5.8 与 samtools 1.24 对 ICU 和 zlib 的约束需要分开的
环境。请保留独立的 Salmon prefix，不合并到主环境。bootstrap 和 `doctor` 均按
package 内 native-tool manifest 声明的环境解析每个可执行文件。

## 原生工具版本不匹配

`doctor` 会报告可执行文件、预期版本和实测输出。请保持
`native-tools/manifest.json` 和已安装可执行文件不变，并准备一个干净 prefix：

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-clean"
glycornascout bootstrap --execute
glycornascout doctor --json
```

后续分析使用已验证 prefix。

## 离线参考规划失败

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

也可用 `--spec /path/to/source.yml` 提供显式来源合同。

## Motif 库缺失或无效

出现以下错误：

```text
Motif library is unavailable for Homo_sapiens
Prepared Motif library is invalid
Motif resource directory is invalid
```

表示请求了 AME 或 FIMO，但没有可用的 CISBP-RNA motif 库。请从官方
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面
下载 Build 2.00 的 RBP info 与 PFMs，并从合并 ZIP 或其解压目录准备所选物种：

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` 必须指向官方表和 PWMs。准备过程按内容寻址并原子写入，失败或非法
来源会保留已有有效库。如果缓存需要放在默认位置之外，可用 `--cache-root`；
默认位置遵循 `GLYCORNASCOUT_HOME`、`$XDG_CACHE_HOME/glycornascout` 或
`~/.cache/glycornascout`。

显式 `--motif-resource-dir`（或 API `resource_directory`）优先于已准备缓存，
并只使用该目录；目录无效时会报错。可运行 `glycornascout doctor --json`
查看可选 `motif_resources` 行。仅运行 STREME 时传入 `--motif-methods streme`，
即使缓存为空且没有显式资源目录也可执行。必需库错误发生在创建 Motif 输出目录之前。

## 来源缓存的 origin 或 checksum 不一致

来源缓存按 source ID、role、provider、URL、文件名、格式和 checksum 绑定。不同
origin 或 checksum 需要重新下载并校验。

请选择干净输出目录。确认错误指向生成缓存后，才可删除该特定失败缓存；请保留输入
FASTQ 和已成功完成的结果。

## 参考来源下载被中断

下载器会在持久化缓存中保留未完成的 `.part` 字节与 `.part.json` 诊断信息
（`GLYCORNASCOUT_DOWNLOAD_CACHE`，或位于 `GLYCORNASCOUT_HOME`、`XDG_CACHE_HOME`
或 `~/.cache` 下的默认缓存）。按同一来源计划重新执行相同的 `glycornascout reference`
或 `identify` 命令即可从最后一个已验证检查点继续，续传使用有限字节范围和
`If-Range`；即使此前输出事务已回滚，完整且校验通过的来源文件仍会直接复用。
`allow_network: false` 只接受完整且已验证的缓存条目。传输中断后请保留有效的
`.part` 文件，并按同一计划继续。永久 HTTP 错误、checksum 不一致与本地 I/O 错误
会分别报告并停止构建。

## 输出目录包含不同计划

`Existing plan file differs from the requested contract` 表示该目录曾为其他输入、
参考、流程或参数生成计划。package 会报告不同 JSON 路径。

请使用新的 `output_dir`。命令会按已有计划校验 `config.json` 和 `effective.json`。

## 运行被中断

先检查 `.glycornascout-run-state.json`、`glycornascout-run.json` 和
`task-binding.json` 状态。若状态为 `failed` 或 `staging` 且
`recoverable: true`，请用相同的 output/plan 目录重新执行原来的
`glycornascout identify` 或 `glycornascout tool` 命令。原生执行会调用
Snakemake `--rerun-incomplete`。请保持绑定配置、运行时、回执文件和无关用户文件
不变。

已提交的 `glycornascout-run.json` 表示结果完整。无法安全恢复的运行应使用新目录。

## 移动或损坏的结果无法打开

先在不写盘的情况下校验 receipt：

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
```

schema-2 receipt 的绝对路径仍指向旧任务根时，完整移动目录后可去掉 `--dry-run`
再执行。schema-3 receipt 已使用任务内相对路径。

请保持 receipt 和全部结果文件不变。公开读取会校验封存集合；任一 candidate、
evidence、annotation、sections 或 distribution 产物缺失、字节变化、重复、越出任务
目录，或引用未知公开 candidate ID 时都会停止。

## 文档语言切换错误

使用页面内语言切换，或访问：

- 英文：`https://quasimodooooo.github.io/glycornascout/latest/`
- 中文：`https://quasimodooooo.github.io/glycornascout/latest/zh/`

`dev` 渠道使用 `/dev/`；tag 发布使用 `/<version>/`，并同步更新 `/latest/`。

## 报告问题

请包含：

- `python -m pip show glycornascout` 的版本；
- 平台和 Python 版本；
- 执行的命令或 Python 调用；
- 失败的 `doctor` 行；
- 已移除凭证与私有路径的错误文本；
- 使用 bundled 还是显式本地运行时。

问题提交地址：`https://github.com/QuaSiMoDooooo/glycornascout/issues`。
