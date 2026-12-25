# 故障排查

先取得机器可读环境报告：

```bash
glycornascout doctor --json
```

任一必需项失败时，命令返回状态 1。请按报告中的必需项修复，不要随意删除运行时
缓存或工具 prefix 中的文件。可选 `motif_resources` 行报告 CISBP-RNA 库状态；
缺失或无效不会使核心检查失败。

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

命令会更新已有 prefix，不会创建第二套环境。成功后再次运行
`glycornascout doctor --json`。

## 离线 bootstrap 无法复用 prefix

离线复用要求主环境、Salmon 1.10.0 环境和 Bowtie2 2.4.4 环境均有
`conda-meta` 记录，并具有有效 bootstrap receipt：

```bash
glycornascout bootstrap --offline --execute
```

缺少 package 时请恢复网络并执行普通 bootstrap。离线模式不会用宿主环境程序替代。

三个 prefix 是刻意的架构边界。Salmon 1.10.0、MEME 5.5.8 与 samtools 1.24
对 ICU 和 zlib 的约束在单一 Conda 环境中无法同时满足。不要删除独立的 Salmon
prefix，也不要把它合并回主环境。bootstrap 和 `doctor` 均按 package 内
native-tool manifest 声明的环境解析每个可执行文件。

## 原生工具版本不匹配

`doctor` 会报告可执行文件、预期版本和实测输出。不要编辑
`native-tools/manifest.json`，也不要原地修改可执行文件。可重新准备一个干净 prefix：

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-clean"
glycornascout bootstrap --execute
glycornascout doctor --json
```

后续分析使用已验证 prefix。

## 显式运行时无效

出现以下错误：

```text
Explicit GlycoRNA native runtime is invalid
```

说明设置了 `GLYCORNASCOUT_RUNTIME`，或 Python API 传入显式路径，但校验失败。
package 会有意停止，不会自动回退。

第三方使用请取消两个开发变量：

```bash
unset GLYCORNASCOUT_RUNTIME
unset GLYCO_PIPELINE_ROOT
glycornascout doctor
```

只有在与匹配的 Web 和 pipeline 源码做开发对照时才使用显式运行时。

## 离线参考规划失败

离线规划不能查询 Ensembl 或其他 provider。请提供完整来源 YAML，或复用已保存计划：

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

表示请求了 AME 或 FIMO，但没有可用的 CISBP-RNA motif 库。CISBP-RNA 数据不随包
分发，也不会自动下载。请从官方
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 页面
下载 Build 2.00 的 RBP info 与 PFMs，并从合并 ZIP 或其解压目录准备所选物种：

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` 必须指向官方表和 PWMs。准备过程按内容寻址并原子写入，因此失败或
非法来源不会替换已有有效库。如果缓存需要放在默认位置之外，可用 `--cache-root`；
默认位置遵循 `GLYCORNASCOUT_HOME`、`$XDG_CACHE_HOME/glycornascout` 或
`~/.cache/glycornascout`。

显式 `--motif-resource-dir`（或 API `resource_directory`）优先于已准备缓存；
显式目录无效时会直接失败，不会回退。可运行 `glycornascout doctor --json`
查看可选 `motif_resources` 行。仅运行 STREME 时传入 `--motif-methods streme`，
即使缓存为空且没有显式资源目录也可执行。必需库错误发生在创建 Motif 输出目录之前。

## 来源缓存的 origin 或 checksum 不一致

来源缓存按 source ID、role、provider、URL、文件名和格式绑定。其他 provider 的同名文件
不会被复用，checksum 变化也会失败。

请选择干净输出目录；确认错误指向生成缓存后，才可删除该特定失败缓存。不得删除输入
FASTQ 或已成功完成的结果。

## 参考来源下载被中断

下载器会在持久化缓存中保留未完成的 `.part` 字节与 `.part.json` 诊断信息
（`GLYCORNASCOUT_DOWNLOAD_CACHE`，或位于 `GLYCORNASCOUT_HOME`、`XDG_CACHE_HOME`
或 `~/.cache` 下的默认缓存）。按同一来源计划重新执行相同的 `glycornascout reference`
或 `identify` 命令即可从最后一个已验证检查点继续，续传使用有限字节范围和
`If-Range`；即使此前输出事务已回滚，完整且校验通过的来源文件仍会直接复用。
`allow_network: false` 只接受完整且已验证的缓存条目。不要仅因传输中断而删除有效的
`.part` 文件。永久 HTTP 错误、checksum 不一致与本地 I/O 错误会分别报告并停止构建。

## 输出目录包含不同计划

`Existing plan file differs from the requested contract` 表示该目录曾为其他输入、
参考、流程或参数生成计划。package 会报告不同 JSON 路径。

请使用新的 `output_dir`。不得通过修改 `config.json` 或 `effective.json` 绕过检查。

## 运行被中断

先检查 `.glycornascout-run-state.json`、`glycornascout-run.json` 和
`task-binding.json` 状态。若状态为 `failed` 或 `staging` 且
`recoverable: true`，请用相同的 output/plan 目录重新执行原来的
`glycornascout identify` 或 `glycornascout tool` 命令。原生执行会调用
Snakemake `--rerun-incomplete`。不得通过修改绑定配置、运行时或回执文件强制重试；
并保护无关用户文件。

已提交的 `glycornascout-run.json` 不存在时，不得把结果视为完整。无法安全恢复的运行应使用新目录。

## 移动或损坏的结果无法打开

先在不写盘的情况下校验 receipt：

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
```

schema-2 receipt 的绝对路径仍指向旧任务根时，完整移动目录后可去掉 `--dry-run`
再执行。schema-3 receipt 已使用任务内相对路径。

不要手工修改 receipt，也不要只复制部分结果文件。任一封存 candidate、evidence、
annotation、sections 或 distribution 产物缺失、字节变化、重复、越出任务目录，或
引用未知公开 candidate ID 时，公开读取都会 fail-closed。

## Pages 部署失败

先检查同一 run 的 `github-pages` artifact 与 GitHub Pages deployment job。排除外部
故障后重跑同一 job；工作流会在上传替换内容前删除同名旧 artifact。开发事务只严格
校验本次重建的 `dev` 渠道并保留继承的稳定渠道；稳定事务只严格校验 `0.1.1` 与
`latest`，从公开 Pages 目录和索引移除 `0.1.0` 等已退役数字版本渠道，并保留继承的
`dev` 与 Git 历史。若 GitHub Release 已公开，其 job 会回读并复用
摘要一致的发布资产，随后文档 job 可重试唯一一次非强推 Pages 推送。不得强推
`gh-pages`，不得替换已有 Release 资产，也不得为仅重试 Pages 而新发 Release。

## 文档语言切换错误

使用页面内语言切换，或访问：

- 英文：`https://quasimodooooo.github.io/glycornascout/latest/`
- 中文：`https://quasimodooooo.github.io/glycornascout/latest/zh/`

开发版本位于 `/dev/`；tag 发布位于 `/<version>/`，并同步更新 `/latest/`。

## 报告问题

请包含：

- `python -m pip show glycornascout` 的版本；
- 平台和 Python 版本；
- 执行的命令或 Python 调用；
- 失败的 `doctor` 行；
- 已移除凭证与私有路径的错误文本；
- 使用 bundled 还是显式开发运行时。

问题提交地址：`https://github.com/QuaSiMoDooooo/glycornascout/issues`。
