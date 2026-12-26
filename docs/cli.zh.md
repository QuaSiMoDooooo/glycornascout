# 命令行

```bash
glycornascout --help
glycornascout bootstrap --execute
glycornascout bootstrap --offline --execute
glycornascout doctor --json
glycornascout catalog --route site --json
glycornascout example --out quickstart-result
glycornascout export --result quickstart-result --kind candidates --out quickstart-candidates.tsv
glycornascout results migrate --result quickstart-result --dry-run
glycornascout identify --config analysis.yml
glycornascout identify --config analysis.yml --dry-run
glycornascout identify --config rt-stop-mapping.yml --mode site --motif --motif-cohort H9
glycornascout reference --workflow MERR-HRP-seq --species human --out references/human
glycornascout reference --workflow MERR-HRP-seq --species human --out references/human --dry-run
glycornascout reference --workflow MERR-HRP-seq --species human --out references/human --build --offline
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
glycornascout tool --result results/wga-glycorna --rna-id URS000062D1CA_10090 --blast --query query.fa --out blast-result
glycornascout tool --site-result results/rt-stop-mapping --group H9 --motif --out motif-result
glycornascout tool --motif --motif-mode rna --species human --positive-fasta positive.fa --control-fasta control.fa --motif-annotations annotations.tsv --out rna-motif-result
```

使用 `glycornascout <command> --help` 查看权威参数列表、当前默认值和约束。

## bootstrap

`bootstrap` 在专用 prefix 中准备外部原生程序和 R 库。默认 prefix 为
`~/.local/share/glycornascout`；可通过 `--prefix` 或
`GLYCORNASCOUT_TOOL_PREFIX` 覆盖。

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
glycornascout bootstrap --execute
```

`--json` 输出可复核计划；`--write-script` 只写入 shell 脚本，不执行；
`--execute` 使用选定求解器创建主环境、Salmon 1.10.0 环境与 GlycoRNA
RT-stop Bowtie2 环境，并把 `bootstrap-receipt.json` 写入工具 prefix 同级的
隐藏生命周期目录，位于 Conda 环境根目录之外。

三个环境均已完成时：

```bash
glycornascout bootstrap --offline --execute
```

离线复用使用已有且已校验的环境，不调用求解器，也不访问网络。请先用普通 bootstrap
补全所有必需环境，再重试离线模式。

## doctor

```bash
glycornascout doctor
glycornascout doctor --json
```

`doctor` 检查：

- 配置的 Python 解释器；
- 必需 Python imports；
- bundled 或显式请求的原生运行时；
- 工具 prefix 与 bootstrap receipt；
- 参考选择清单；
- 每个注册 package/bootstrap 工具的可执行权限和预期版本。

每个 JSON 行包含 `name`、`status`、`detail` 和 `remediation`。任一必需行不是
`ok` 时，进程返回状态 1。可选 `motif_resources` 行报告 CISBP-RNA 库是否已准备，
并设置 `required: false`；核心退出状态由必需环境项决定。

## catalog

`catalog` 不需要原生运行时。JSON 同时提供稳定的 `public_id`、便于阅读的
`display_name`、路线、研究对象和论文元数据。`--workflow` 或 YAML 的
`workflow` 可填写其中任一完整值；运行记录只使用公开 ID。

## example

`example` 展开 wheel 内带固定 checksum 的 WGA 公开结果，直接使用 wheel 内文件，
不需要原生工具或网络；`--out` 必须是新目录或空目录。

```bash
glycornascout example --out quickstart-result
```

展开目录是标准 result job，可直接用于 `export`、Python API 结果读取和公开示例文档。

## identify

`identify` 在发现运行时之前先物化任务合同。`--dry-run` 只写入 `config.json`
和 `effective.json`。执行阶段先校验输入并创建任务私有原生模板，再启动流程。

位点级流程可通过 `--motif` 附加 AME/FIMO/STREME 分析。使用
`--motif-methods` 控制方法；使用 `--motif-cohort`、`--motif-flank`、
`--motif-max-per-label`、`--motif-reference-cache` 和
`--motif-resource-dir` 控制提取与过滤。

AME 和 FIMO 需要可选的 CISBP-RNA 库。`--motif-resource-dir` 优先于本地准备的
库；未显式提供目录时使用已准备的缓存。准备命令只在本地执行：

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

`--source-dir` 接受官方 Build 2.00 合并 ZIP 或其解压目录。支持的物种别名是
`human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast` 和 `arabidopsis`。
`--cache-root` 覆盖缓存根目录；否则准备好的库位于 `GLYCORNASCOUT_HOME`、
`$XDG_CACHE_HOME/glycornascout` 或 `~/.cache/glycornascout` 下。AME/FIMO 所需
库缺失或无效时，会在创建 Motif 输出目录前失败。仅 STREME 分析
（`--motif-methods streme`）可无库运行。

只有当除执行状态外的全部字段相同时，同一输出目录才可从 dry-run 计划升级为执行。
输入或参数变化会作为合同差异报告；现有文件保持不变。

## reference

`reference` 默认是纯规划命令，只在 `<out>/plan` 或 `--plan-dir` 指定目录写入
`config.json` 和 `effective.json`。

阶段：

- `--write-template`：解析并写入完整来源计划，不下载载荷；
- `--download`：获取、校验并缓存全部流程来源，包括固定方法源；
- `--build`：获取或复用所需流程来源与固定方法源后编译任务可用参考 ZIP；
- `--dry-run`：停留在规划阶段；与动作参数组合时会报错；
- `--offline`：禁止全部物种解析和来源网络访问；缺少固定方法源时在编译前失败。

`--download` 与 `--build` 互斥。离线执行时请提供 `--spec`，或复用已有
`<out>/auto-build.yml` 及其已验证来源缓存。

## export

```bash
glycornascout export --result results/wga-glycorna --kind alignment --out alignment.tsv
```

`candidates`、`evidence`、`samples` 和 `alignment` 导出 TSV；
`annotations`、`distribution` 和 `reproduction` 导出 JSON；`native` 导出
原生结果归档。已存在输出文件保持不变。

使用 `--dry-run` 时，`export` 只写入计划 JSON；结果读取和运行时发现从正式执行开始。

## results

`results migrate` 会校验已有完整结果，并把 receipt 路径规范为
`path_schema: task-relative-v1`：

```bash
glycornascout results migrate --result /path/to/completed-task --dry-run
glycornascout results migrate --result /path/to/completed-task
```

dry-run 只报告拟写入的 receipt，不修改磁盘。正式迁移先校验全部封存产物，再把原
receipt 保存为 `.glycornascout-run.pre-relative-paths.json`。文件缺失、字节变化、
candidate ID 未知、candidate 重复或路径越出任务目录时，命令会在公开结果可读取前
停止。科学表格和任务目录保持不变。

## tool

必须且只能选择一项：

- `--blast`
- `--secondary-structure`
- `--motif`

`--dry-run` 只校验选定输入形式并写入计划文件。输入准备、结果 FASTA 选择、运行时
发现和子进程启动从正式执行开始。

使用 `--motif` 时，默认 `--motif-mode site`。RNA 级分析要求
`--motif-mode rna`、`--species`、`--positive-fasta` 和 `--control-fasta`。
`--motif-annotations` 可选。位点级与 RNA 级输入形式互斥。`--motif-methods`
默认为 `ame,fimo,streme`；只传 `streme` 可运行无需库的 STREME 发现。
AME/FIMO 需要已准备的库或 `--motif-resource-dir`。

使用 `--secondary-structure` 时，默认 `--sequence-scope candidate`，分析精确候选
序列。传入 `--sequence-scope reference` 可分析绑定参考中的完整代表 RNA。
