# 发布流程

## 分发渠道

GitHub Releases 是唯一正式的 package 分发渠道。每个 Release 提供版本化 wheel、source distribution、`SHA256SUMS`、release notes 以及绑定源码提交的 JSON 回执。GitHub Pages 只托管中英文帮助文档。

PyPI、TestPyPI 与 Bioconda 都不是 package 分发或发布目标。仓库不包含 Bioconda recipe，任何 workflow、tag、branch、手动触发或可复用 workflow 都不会调用 PyPI 上传 action，也不会构建 Bioconda package。追加式过程日志保留历史原貌。

## 版本策略

package 使用 PEP 440 与 Semantic Versioning：

- major：不兼容的 Python API 或 YAML 合同变化；
- minor：新增流程、工具或向后兼容选项；
- patch：不改变公开合同的修复。

当前正式版本为 `v0.1.1`，不使用 pre-release 或 patch 后缀。发布 tag 必须精确为 `v0.1.1`，并与 `pyproject.toml`、`CITATION.cff` 一致。

## 发布前验证

```bash
python scripts/check-release-metadata.py
python scripts/check-release-distribution.py --mode staging
ruff check .
ruff format --check .
mypy --strict src
pytest
mkdocs build --strict
python scripts/verify-docs-i18n.py
python scripts/verify-versioned-docs.py
python -m build
twine check dist/*
python scripts/verify-release-artifacts.py --dist dist --tag v0.1.1
```

安装与运行支持范围固定为 Linux x86-64、glibc 2.39 或更新版本，以及 Python `>=3.11,<3.14`。wheel 标签保持为 `py3-none-manylinux_2_39_x86_64`。

共享 wheel gate 在 Python 3.11、3.12、3.13 上验证 wheel 与 sdist。封存 job 写出的回执包含源码提交、Python 要求、制品名称、大小与 SHA-256。GitHub Release job 消费同一批字节，不重新构建。

## 第三方分发决策

`contracts/release-distribution.json` 把第三方组件与证据文件、文件摘要绑定。`scripts/check-release-distribution.py` 检查该记录并扫描候选源码树、package 资源、分发制品与渲染后的文档站点：

- staging 模式允许候选构建，但仍拒绝禁止外部分发的 CISBP-RNA 载荷；
- 只要存在 `blocked` 组件，publish 模式就会 fail-closed，并在发布 GitHub Release 前拒绝同一类禁止载荷。

`wga-collapse-fastq` 已按项目自编 MIT 源码批准，并记录源码到可执行文件的来源；它动态使用宿主机 `libz.so.1`，wheel 不捆绑 zlib。

`cpup` 按其上游 MIT 许可随包提供，包含 `cpup.cpp`、`Makefile`、`README`、许可正文与 Linux x86-64 可执行文件。该可执行文件动态使用宿主机 C/C++ 运行库，wheel 不捆绑这些系统库。

CISBP-RNA 2.00 motif 数据记录为 `external`，且 `redistribution: forbidden`。wheel、sdist、源码快照与 Pages 制品不再包含这些数据。用户直接从
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 获取官方
Build 2.00 的 RBP info 与 PFMs，并用 `glycornascout motif-library prepare`
准备本地物种库。合同保留历史上随包 archive 审核的 blocked 记录，并要求发布门禁
拒绝分发内容中出现的官方 CISBP-RNA 表、PWM 文件、ZIP/归档和旧 motif 资源归档。
引用与再分发说明保留在 `THIRD_PARTY_NOTICES.md`。

## Tag 发布

发布前，获授权的维护者必须核对版本 tag 是否已经存在，以及它是否指向通过审计的
发布提交：

```bash
git rev-parse --verify v0.1.1^{commit}
```

如果历史 tag 使用同一版本但指向另一提交，应把它视为发布决策：保持候选版本不变并
选择新的版本号，或取得对 tag 流程的明确授权。准备阶段不得删除或重指既有 tag，也
不得使用 `git push --tags`。对于新的、已获批准的版本，才按正常方式推送精确 tag：

```bash
git tag -a v0.1.1 -m "Release v0.1.1"
git push origin v0.1.1
```

当前仓库还保留着指向旧提交的历史本地 annotated tag `v0.1.0`，仅用于审计，不得
推送或复用到当前正式版本。

tag workflow 按以下顺序执行：

1. `build` 验证精确 tag、发布元数据、代码、测试和双语文档，并在只读仓库权限下构建发行物。
2. `release-gate` 复用 `wheel-gate.yml`，在 Python 3.11-3.13 中安装验证，并封存 `verified-dist` 与 `release-receipt`。
3. `publish-release` 是唯一写入 GitHub Release 资产的 job。它再次核对 tag、源码提交、制品字节、Python 要求和回执，以 publish 模式执行第三方分发决策检查，准备 `RELEASE_NOTES.md`、`SHA256SUMS` 和回执资产，再调用 `scripts/publish-github-release.py` 为精确 tag 创建或恢复 draft。helper 自身也会在任何 `git` 或 `gh` 调用前执行分发门禁；它只上传 draft 缺失的资产，逐个下载回读并校验 SHA-256，只有完整资产集合一致后才公开 Release。已有公开 Release 仅在 tag 与全部资产摘要一致时复用，任何差异都会失败，不会覆盖或使用 `--clobber`。该 job 没有 PyPI、TestPyPI 或 OIDC 权限。
4. `docs-release` 等待 GitHub Release job，以精确 tag 树推进 `release/pages` 调度提交并使其保持 fast-forward，然后在该唯一提交上触发 `Documentation` workflow。GitHub Pages 按 `GITHUB_SHA` 关联部署；若 tag workflow 与已部署 `dev` 的 `main` 使用同一提交，部署 action 可能报告成功却不替换站点。独立 workflow run 会再次核对 tag 提交对应的已公开 Release 资产，发布稳定 Mike 版本与 `latest` copy alias，部署官方 Pages artifact，并把公开 `versions.json` 与关键双语页面和该 artifact 逐字节比对。只有 `Documentation` workflow 持有 `pages: write`、`id-token: write` 权限并经过 `github-pages` 环境保护。

发布准备阶段不会本地创建 tag、远端 Release 或部署。

## GitHub Release 资产

`scripts/prepare-github-release.py` 把已校验的精确字节复制到新输出目录，并生成：

- `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`；
- `glycornascout-0.1.1.tar.gz`；
- `glycornascout-0.1.1-SHA256SUMS`；
- `glycornascout-0.1.1-release-receipt.json`；
- `RELEASE_NOTES.md`。

release notes 从 `CHANGELOG.md` 中冻结的 `[0.1.1]` 段落生成，包含精确 tag、源码提交、资产名称和安装命令。回执、源码提交、tag、文件名、元数据字段或源码 Python 要求中的任何变化，都会在输出目录发布前失败。

## 文档通道

- `dev` 跟随 `main`，保存预览文档；
- 只有精确 tag 提交对应的 GitHub Release job 成功，并且该唯一 `release/pages` 调度提交上的 Documentation workflow 完成公开站点核验后，稳定版本与 `latest` 才更新；
- 每个通道都在根路径提供英文页面，在 `/zh/` 提供中文页面；
- `scripts/verify-pages-install-links.py` 只对本次事务重建的渠道严格检查旧 Pages wheel、PyPI 地址和裸 PyPI 安装命令。`dev` 事务严格检查 `dev` 并保留继承的稳定渠道；稳定事务严格检查 `0.1.1` 与 `latest`，从公开 Pages 目录和索引移除 `0.1.0` 等已退役数字版本渠道，保留继承的 `dev`，并将旧版本留在 Git 历史中。所有剩余渠道都必须保留英文和中文入口与安装页面。

这种分渠道校验允许当前混合 Pages 历史平滑迁移，而不因未重建的其他渠道阻断本次部署。
更新 `dev` 时保留现有稳定入口，直到发布事务更新稳定渠道；更新稳定渠道时保留继承的
`dev` 入口。

若 GitHub Release 已成功公开但 `docs-release` 或派发的 Documentation workflow 失败，可重跑失败的 job，或对同一提交重跑 tag workflow。每次重试都会把 `release/pages` 推进到树内容严格等于发布 tag 的新提交，使 Pages 部署获得新的身份。Release job 会核对并复用已公开且摘要一致的资产，不会重新上传替换；随后稳定 Pages 事务重试唯一一次非强推 Pages 推送。不得为仅重试 Pages 而删除、重建 Release、创建第二版本或强推 `gh-pages`。

Pages 历史中曾保存过 `0.1.0` 旧预览 wheel，它来自更早的 12 流程修订并带有旧随包 motif 资源。新文档不再链接该包，稳定 Pages 事务也会从公开版本索引移除已退役的 `0.1.0` 渠道。已安装旧 wheel 的用户应改用 `v0.1.1` GitHub Release 资产，并用 `glycornascout catalog --json` 确认公开 catalog 包含 13 个流程及 `General Pipeline`。

## 版本化文档门禁

```bash
python scripts/verify-versioned-docs.py
```

该检查在临时仓库构建 `dev`、`0.1.1` 和 `latest`，核对中英文路由、canonical 与语言切换。正式事务在全部检查通过后用一次非强推更新 Pages，并以内容地址保存不可变根资产。

## 排除的分发渠道

本项目不提供 Bioconda package。历史 recipe 及其候选构建 helper 已直接移除，不会改写为 GitHub Release recipe；PyPI 与 TestPyPI 也一并排除。用户只从 GitHub Releases 安装版本化制品，GitHub Pages 仅提供文档，不是 package 下载渠道。

## 容器

```bash
docker build -t glycornascout:0.1.1 .
```

发布容器镜像需要另行确认目标 registry 与授权。
