# GlycoRNAScout

GlycoRNAScout 是可独立安装的 Python 发行包，提供 12 套文献流程与
General Pipeline（共 13 个公开流程），覆盖 glycoRNA、细胞表面 RNA 和 ER-RNA 分析。它可直接从 wheel 运行，不依赖 Web
应用源码、MongoDB 或相邻 pipeline 工作树。

package 集成了：

- 有完整说明的命令行接口；
- 带类型标注的 Python API；
- 随包交付的原生流程模板和参考编译器；
- 可复现的参考数据 auto-build；
- BLAST、RNA 二级结构和 motif 分析；
- 使用稳定公开流程合同的结果导出。

## 安装与检查

GitHub Releases 是正式 wheel 分发渠道。当前正式版本为 `v0.1.1`。从 GitHub Releases 下载 wheel、sdist、校验清单与源码绑定发布回执，校验后安装 wheel：

```bash
gh release download v0.1.1 \
  --repo QuaSiMoDooooo/glycornascout \
  --pattern glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl \
  --pattern glycornascout-0.1.1.tar.gz \
  --pattern glycornascout-0.1.1-SHA256SUMS \
  --pattern glycornascout-0.1.1-release-receipt.json
sha256sum -c glycornascout-0.1.1-SHA256SUMS
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
glycornascout bootstrap --execute
glycornascout doctor --json
```

平台要求、可选 Motif 资源与运行环境准备见[安装](installation.md)。

首次 bootstrap 会在隔离 prefix 中准备原生程序和 R 库。后续可在 prefix
完整时执行 `glycornascout bootstrap --offline --execute` 离线复用。

## 查看 package 能力

```bash
glycornascout catalog --route site
glycornascout catalog --route rna --json
glycornascout --help
```

请从[安装](installation.md)和[快速开始](quickstart.md)开始。使用
[流程选择指南](workflows/index.md)根据捕获化学和原生证据单位选择流程。

## 主要能力

| 能力 | 入口 |
| --- | --- |
| 完整 FASTQ 鉴定 | `glycornascout identify` / `GlycoRNAScout.identify()` |
| 参考规划与 auto-build | `glycornascout reference` / `reference_build()` |
| 结果导出 | `glycornascout export` / `export()` |
| BLAST | `glycornascout tool --blast` / `blast()` |
| RNA 二级结构 | `glycornascout tool --secondary-structure` / `secondary_structure()` |
| 位点级与 RNA 级 motif | `glycornascout tool --motif` / `motif()` |
| 可选 CISBP-RNA motif 库准备 | `glycornascout motif-library prepare` / `prepare_motif_library()` |
| 运行环境诊断 | `glycornascout doctor` / `doctor()` |

原生流程注册表固定在 wheel 中。规划与执行严格分离：dry-run 只写入
`config.json` 和 `effective.json`；执行命令会在创建或发布声明输出前完成输入和
运行时依赖校验。

## 数据与可复现性

参考计划绑定流程、物种、组装、数据库 release、来源标识、文件角色和校验值。
原始下载、编译参考和公开 ZIP 分别具有独立身份。只有来源身份和实测 checksum
仍然匹配时，才会复用来源缓存。

Auto-build 规划覆盖 human、mouse、rat、zebrafish、fruit-fly、yeast 和
Arabidopsis 上的全部 12 套流程。非核心物种可通过 5 套 Ensembl-only
流程的官方 Ensembl 规划支持，或通过完整显式来源 YAML 支持跨数据库流程。

## 故障排查

[故障排查](troubleshooting.md)包含：

- bootstrap 求解器缺失；
- 下载失败或中断；
- 原生工具版本不匹配；
- 显式运行时无效；
- 离线规划与缓存错误；
- 失败或中断运行留下的输出目录。

## 文档版本通道

公开文档保留三个明确通道：

- [latest](https://quasimodooooo.github.io/glycornascout/latest/) 跟随最新已公开的
  GitHub Release；
- [dev](https://quasimodooooo.github.io/glycornascout/dev/) 展示 `main` 分支的最新文档；
- `/<version>/` 是与其对应已公开 Release 绑定且不可变的页面集合。

站点根路径会重定向到 `latest`。中文页面使用同样的 `/zh/` 子路径，因此正式版本
和 dev 路由都提供对应的中英文页面。
