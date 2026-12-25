# 测试

## 单元测试

```bash
pytest
```

覆盖：

- 13 个公开流程、12 个原生适配器与 84 个核心组合；
- YAML 结构与设计规则；
- 物种别名和显式 auto-build 计划；
- 运行时目录校验；
- 结果选择与 FASTA 导出；
- CLI catalog 行为。

## 质量检查

```bash
ruff check .
ruff format --check .
mypy --strict src
mkdocs build --strict
python -m build
twine check dist/*
python scripts/verify-release-artifacts.py --dist dist
```

## 版本化文档

在临时仓库中构建并检查版本化站点，不向远端推送：

```bash
python scripts/verify-versioned-docs.py
```

该检查使用临时 Git 仓库构建 `0.1.1` 和指向它的 `latest` copy alias，将
`latest` 设为默认版本，并确认两个版本路径都包含英文和中文页面。本地检查不会
推送分支。

Mike 在 `gh-pages` 中维护 `dev` 与当前 `0.1.1` 版本的数据；稳定事务会从 Pages 目录和
版本索引移除 `0.1.0` 等已退役的公开数字版本，同时保留其 Git 历史。工作流把这份数据
安全导出为 `.pages-artifact`，再通过 `actions/upload-pages-artifact` 和
`actions/deploy-pages` 正式部署。开发更新只重建 `dev`；别名修复会把 `latest`
指向最新正式语义版本。

tag 工作流必须先通过同一共享 wheel 门禁，之后才能发布 GitHub Release。只有精确
tag 提交的 Release job 成功后，稳定文档与 `latest` 才会更新。发布动作单独拥有
`contents: write` 权限；build 与 wheel-gate 保持只读，并且没有任何 job 调用
PyPI 或 TestPyPI。

```bash
python scripts/export-pages-site.py --branch gh-pages --output .pages-artifact
```

验收确认 `versions.json` 列出各正式版本，`latest` 只有一个正式版本所有者，英文
与中文链接都留在对应版本通道内，并且只有严格文档检查与 wheel 合同全部通过后才
启动官方 Pages 部署。

## 中英文文档

`mkdocs-static-i18n` 使用 suffix 结构生成根路径英文和 `/zh/` 中文页面：

```bash
mkdocs build --strict
test -f site/index.html
test -f site/zh/index.html
test -f site/search/search_index.json
test -f site/zh/search/search_index.json
```

验收覆盖：

- 每个导航页都有对应 `.zh.md`；
- 两种语言的导航和搜索索引可用；
- 语言按钮从当前页面切换到对应语言；
- Mike 的 `dev`、`0.1.1` 和 `latest` 下均保留语言路径；
- 桌面与移动端都能打开语言切换菜单。

## 原生合同测试

package 必须覆盖：

- 12 套流程的 parameter binding；
- 样本角色和条件合同；
- 12 × 7 组合的参考角色清单；
- 工具请求与结果兼容性；
- auto-build 来源模板生成。

## Web 权威合同一致性

同时运行两层合同检查：

```bash
PYTHONPATH=src python scripts/validate-cross-runtime-receipt.py
PYTHONPATH=src python scripts/export-web-contract-snapshot.py --check
PYTHONPATH=src python scripts/check-web-authority-contract.py
```

回执门禁覆盖三次隔离执行：从封存原生计数完成 WGA glycoRNA profiling 鉴定，通过
edgeR 与精确检验回退分支完成 GlycoRNA RT-stop mapping 推断，以及完整执行
AME/FIMO/STREME 的 Motif 分析。数值文本只允许在绝对容差 `1e-15` 和相对容差
`1e-12` 内不同，并逐条记录所有被容忍差异。RNA 案例从原生计数开始，RT-stop 与
Motif 使用确定性的合成夹具。

当任务挂载了经授权的 Web 源码 checkout 时，可在不修改 package 文件的情况下重新生成并
比较当前合同：

```bash
PYTHONPATH=src python scripts/verify-current-web-authority.py \
  --root /path/to/GlycoRNA_webserver
```

测试会逐字段修改 Web 权威基线，并要求失败信息指出发生漂移的流程、参数、来源、
结果字段或工具合同。检查范围覆盖全部 12 套流程、公开参数投影、84 个流程／物种
参考计划、数据库 release 与 assembly 身份、结果 schema、坐标口径、计量单位和
Motif 下游合同。package 快照自检与跨仓库一致性检查分别记录结果。当前 checkout
门禁会报告准确的 Web commit 和每个漂移字段，但不宣称生产已切换。另行冻结的跨
运行时回执验证三个代表科学案例，不覆盖全部 84 个流程／物种规划组合或生产 Web 激活。

## 发布工件回执

共享 wheel gate 在 Python 3.11、3.12、3.13 上验证 wheel 与 sdist，然后上传同名
字节为 `verified-dist`，并附上绑定 `0.1.1` 版本、Python `>=3.11,<3.14`、源码提交、
文件大小与 SHA-256 的回执：

```bash
python scripts/verify-release-artifacts.py \
  --dist dist \
  --write-receipt release-receipt/release-receipt.json \
  --source-commit "$(git rev-parse HEAD)"
```

`publish-release` job 只下载封存工件与回执，拒绝 `v0.1.1` 之外的 tag，并在准备
GitHub Release 资产前再次校验字节。`scripts/prepare-github-release.py` 会生成
checksum 清单、版本化回执与发布说明：

```bash
python scripts/check-release-distribution.py --mode staging
python scripts/prepare-github-release.py \
  --dist verified-dist \
  --receipt release-receipt/release-receipt.json \
  --tag v0.1.1 \
  --source-commit "$(git rev-parse HEAD)" \
  --output release-assets
```

分发门禁把 CISBP-RNA 2.00 记录为禁止再分发的外部组件，并拒绝候选源码树、分发
制品和渲染后的文档站点中出现官方表、PWMs、ZIP/归档或旧 motif 载荷。只要仍有
`blocked` 组件，publish 模式也会 fail-closed。`publish-github-release.py` 自身也会在
任何 `git` 或 `gh` 调用前执行该门禁，因此不能通过直接运行 helper 绕过 workflow
准入。helper 为精确 tag 创建 draft，逐个回读并用 SHA-256 校验远程资产；只有完整
资产集合一致后才公开。后续运行只复用摘要完全一致的已公开 Release；资产变化会失败
且不会覆盖。

稳定文档只在该 GitHub Release job 成功后运行。Pages 事务不再接收或嵌入分发文件；
开发事务严格校验重建的 `dev` 页面，同时保留继承的稳定渠道；稳定事务
严格校验 `0.1.1` 与 `latest`，仅当公开版本索引精确包含 `dev`、`0.1.1` 与 `latest` 时成功；
`0.1.0` 等已退役数字版本会被移除，同时保留继承的 `dev`。所有必需渠道入口都必须存在。
被更新渠道必须使用 GitHub Releases 说明，且不包含旧 Pages wheel 或 PyPI 路径；全部
通过后才执行唯一一次非强推 `git push`。相同内容重跑幂等。若 Release 已成功而 Pages
失败，可重跑同一 tag workflow 或失败的文档 job：Release job 会复用已核验资产，Pages
事务随后重试。

## 完整 FASTQ 验收

需要两次完整代表性运行：

- GlycoRNA RT-stop mapping human：位点级鉴定与注释；
- WGA glycoRNA profiling mouse PMN Input/WGA：RNA 级鉴定与注释。

每次运行都比较 candidates、evidence、统计、来源注释和计数单位与已验收 Web 基线。

从已保存的验收任务运行，并确保输出位置空间充足：

```bash
PYTHONPATH=src python scripts/validate-identify-configuration.py \
  --runtime /path/to/GlycoRNA_webserver \
  --job /path/to/saved-wga-result \
  --out /path/to/new-wga-glycorna-run \
  --threads 32 \
  --validate-fastq \
  --execute
```

使用以下命令比较 package 表与已保存基线：

```bash
python scripts/compare-e2e-result.py \
  --package-result /path/to/new-wga-glycorna-run/task \
  --baseline-job /path/to/saved-wga-result \
  --wga-glycorna-unified-reference \
  --output /path/to/comparison.json
```

WGA glycoRNA profiling 模式验证序列级 purified/Input counts 与选择决定完全一致，再根据每次运行自己的 all-mapped denominator 独立重算 RPM、fold、单侧右尾 Fisher p-value、比较内 BH 和富集判定。它还验证公开 candidate 表等于所选参考的非 Genome 集合，检查 evidence key 闭合、基线身份保留和注释完整性，并报告统一参考重新分类的全部 Genome 序列。因此，不同参考的 mapped denominator 与派生统计可以不同，同时继续使用同一原生算法。只有经过该显式 reference-aware 路径时，注释名称和类型才允许不同；普通比较仍执行严格逐行相等检查。

论文版本 PMN 基线包含 1,618 条展示 candidate 和 3,244 条原生 candidate。统一参考可能把更多精确序列分类为 Genome 之外，因此这些历史数量是审计事实，不是每个参考版本的常数。

独立 Fisher/BH 重算使用 `workflows` 可选依赖中的 NumPy 和 SciPy。

GlycoRNA RT-stop mapping 统一参考运行来源位点和注释扩展审计：

```bash
python scripts/compare-e2e-result.py \
  --package-result /path/to/new-rt-stop-mapping-run/task \
  --baseline-job /path/to/saved-rt-stop-result \
  --rt-stop-mapping-unified-reference \
  --output /path/to/comparison.json
```

该模式把论文 candidate 数保留为历史背景，同时审计所选统一参考。它将 RT-stop 来源位点数、assignment 总数、坐标实体、稳定 RNA ID、投影 locus、annotation evidence、公开 candidate 和公开 evidence 作为一个闭合合同检查。每个公开 candidate ID 都从 projection 和 entity key 重建，每个 candidate/evidence 字段都与原生注释证据比较。

## 一站式 motif 验收

通过 `AnalysisConfig.motif` 或以下命令运行 GlycoRNA RT-stop mapping 结果路径：

```bash
glycornascout identify \
  --config rt-stop-mapping.yml \
  --mode site \
  --motif \
  --motif-cohort H9 \
  --motif-methods ame
```

验收检查 positive/control 窗口生成、任务参考溯源、工具请求构造、原生 AME/FIMO/STREME 执行和 `analysis/motif/motif-result.json`。在原生解析器读取前，package 还会把 MEME AME 文本输出规范化为文档规定的 17 列 header。

对于长任务，通过 `scripts/run-detached.py` 启动。它使用 `start_new_session=True`，记录真实子进程 PID，并把 stdout/stderr 追加到显式日志：

```bash
PYTHONPATH=src python scripts/run-detached.py \
  --cwd "$PWD" \
  --pid-file tmp/e2e/run.pid \
  --log tmp/e2e/run.log \
  -- .venv/bin/python scripts/validate-identify-configuration.py ...
```

## Auto-build 验收

覆盖：

- 7 个核心物种；
- 一个具有有效显式提供程序链接的非核心物种；
- 全部 12 套 prepared-role 链接 manifest 和一次真实非核心 `prepared-role` 构建；
- 无法解析物种时返回可操作 YAML 模板；
- 缺少来源角色；
- 错误 checksum 或格式；
- 多文件角色。
