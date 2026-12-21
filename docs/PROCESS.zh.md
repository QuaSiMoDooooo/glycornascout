# 过程记录

本日志记录独立发行包完成发布准备工作时的事实。每条记录列出实际观察到的
源码状态、验证范围和剩余边界。

## 2026-12-21T00:28:59+08:00

- 包工作树为 `tmp/glycornascout-web-sync-stage2-20261217`，分支为
  `codex/glycornascout-web-sync-stage2-20261217`，基线提交为 `64e3e31`。
- 只读 Web 参考为提交 `beb0b43d`，其已审阅工作树补丁和源码哈希记录在
  `contracts/web-authority/2026-12-20/beb0b43d/contract.json`。此前的
  `2026-12-13/f1a17d4e` authority 与收据保持不变。
- authority 工作增加独立的 General Pipeline 公开合同、为 `em_tolerance`
  补充共享 `exclusive_max` 参数边界，并在导出和验证命令中显式传递收据与
  authority 路径。12 套原生模板适配器合同和 84 个核心参考计划保持独立层。
- 已保存的 WGA glycoRNA profiling、GlycoRNA RT-stop mapping 与 Motif
  跨运行时收据继续作为代表性等价证据。它们分别从封存的原生计数、原生位点
  计数矩阵和完整的 Motif 工具执行开始，并不等同于完整 FASTQ 重跑。
- 最终安装态 wheel 验证覆盖 General Pipeline 富集、双端丰度和显式
  `rpal-compatible` 预设，实际调用 Cutadapt 与 `cutadapt-em-v2`。人类
  GlycoRNA RT-stop mapping 使用包内适配器和 prepared Repeat/tRNA 资源，
  通过小型精确探针核对。固定输入 General 重放复现了保存的 22 候选与
  29 候选集合、19 个交集，以及 30 次未收敛与收敛版本的 EM 对照。
- 本地构建从 wheel 与 sdist 中排除 `.orig`、`.part`、`.tmp`、
  `__pycache__` 和字节码产物。全部门禁结果与产物身份记录在
  `audit-receipts/web-sync-stage-acceptance.md`。
- 剩余边界：未重跑完整 FASTQ cohort，未重建完整参考库，也不声明正式
  Web 已切换。本轮只修改独立包工作树；未修改 Web 代码、参考资产、
  MongoDB、生产结果或发布记录，也未执行 push、发布标签或 PyPI 上传。

## 2026-12-21T10:37:08+08:00

- 发布基线：包工作树为 `tmp/glycornascout-web-sync-stage2-20261217`，分支为
  `codex/glycornascout-web-sync-stage2-20261217`，起始提交为
  `fefa148ef9563c6efd64f6d0d55f2fd619f8201e`。远端 `origin/main` 为
  `e3525a4299f0a8b51ed04d34550509dd81420473`，且是本地发布提交范围的
  祖先，因此本次采用普通快进推送，没有改写历史。
- `.github/workflows/wheel-gate.yml` 改为从 catalog 单一事实来源校验安装态
  合同：公开流程 13 个且包含 `General Pipeline`，原生模板适配器保持 12 个，
  文献流程与核心物种参考组合保持 `12 x 7 = 84` 个。
  `tests/test_release_workflows.py` 会实际执行从工作流提取的 smoke 逻辑，
  并验证缺少 General Pipeline 的陈旧 12 流程 catalog 会被拒绝。
- 定向验收通过：对 `tests/test_release_workflows.py` 运行 `ruff check` 与
  `ruff format --check`；`pytest --no-cov tests/test_release_workflows.py`
  为 `31 passed in 2.38s`；从工作流提取的安装态 smoke 输出为
  `wheel=0.1.0 runtime=bundled workflows=13 native_adapters=12
  reference_combinations=84`；`mkdocs build --strict` 通过；
  `verify-docs-i18n.py` 验证 36 个中英文页面与 5392 条内部链接；
  `verify-versioned-docs.py` 验证 `dev`、`0.1.0`、`latest` 的中英文版本；
  `git diff --check` 与候选文件卫生审计通过。
- 发布提交 `a7bce90f5375cf823dca8e892118fb9ecf8f2d6f`
  （`fix(release): align wheel gate with public workflow catalog`）已推送到
  `QuaSiMoDooooo/glycornascout` 的 `main`。GitHub Actions 全部成功：
  Documentation run `50714504000` 与 CI run `50714504026`（含 Python
  3.11/3.12/3.13 测试、lint/类型/文档检查、发行包构建及 release-candidate
  门禁）。
- GitHub Pages 通过既有事务发布 `dev` 更新，`gh-pages` 提交为
  `1a922a23642bac9f10cb678288ae3097c38a7a0f`，其中包含部署提交
  `30dab00cc849267f70c703baa8db6461550524f0`。`versions.json` 保持 `dev`
  与带 `latest` 别名的 `0.1.0`；General Pipeline 页面位于 `dev`：
  `https://quasimodooooo.github.io/glycornascout/dev/workflows/general-pipeline/`
  与
  `https://quasimodooooo.github.io/glycornascout/dev/zh/workflows/general-pipeline/`。
  既有 `0.1.0`/`latest` 页面仍为上一发行版本的文档，未把本轮尚未发布的
  `dev` 内容伪装为该版本。
- 使用真实 Chrome 在桌面视口与 390 px 窄屏下检查两个页面。语言菜单可双向
  切换，窄屏导航抽屉可展开并显示流程列表；每页 42 个同源链接与资源均无
  HTTP 失败，控制台无错误或警告。页面正文实际覆盖 RNA-level 富集与丰度、
  单端/双端与 concordant pairs、默认不裁剪/不捕获 UMI、显式
  `rpal-compatible` 两轮 Cutadapt 与 R1 5′ 12-nt UMI、自定义 Cutadapt、
  `cutadapt-em-v2`、EM 边界以及 QC/结果产物。
- 范围确认：本次发布只更新包源码、测试、文档与 Pages 部署；未上传
  PyPI/TestPyPI，未创建发布标签，未修改正式 Web 代码或配置，也未重启
  Web。8 个既有 `.orig` 备份继续保留为未跟踪文件，未被修改或提交。

## 2026-12-21T17:33:40+08:00

- 真实应用端到端结果消费发现，`ResultRepository.export_artifact("native",
  ...)` 只在 `analysis/public/native-results.tar.gz` 查找归档；已完成
  General Pipeline 任务的 schema 3 回执将归档保存在
  `analysis/result/native-results.tar.gz`，导致文档声明的 `native` 导出
  在已提交结果上失败。
- `results.py` 现在对通过校验的公开回执回退到任务自身的
  `analysis/result/native-results.tar.gz`；导出仍沿用既有公开投影，对成员
  名与内部别名进行脱敏后再写出归档。
- 在 `tests/test_results.py` 新增 schema 3 回归：从任务自身归档执行
  `native` 导出，并验证内部流程别名被投影为公开名称 `General Pipeline`。
- 验证结果：`pytest --no-cov -q tests/test_results.py`（30 项通过）、
  `mypy --strict src`（35 个源文件无问题）、两个改动文件的 Ruff 检查与
  格式检查、`git diff --check`。
- 范围：本次只修复导出路径，不修改任何科学执行或预处理代码，因此不
  重复已完成的 FASTQ 完整执行。

## 2026-12-21T17:57:15+08:00

- 真实应用端到端场景 C 暴露了公开参考构建合同缺口：对人类的
  `GlycoRNA RT-stop mapping` 执行 `reference --build` 时生成了普通 unified
  来源参考（`repeat_fasta.fa` 为 33,311,721 字节、35,220 条短 Repeat 序列，
  且没有 `repeat_segments`／`trna_sequences`），遗漏了固定 19 类 Repeat
  面板及 393 nt spacer，以及 354 条成熟 tRNA 的 post-CCA 方法资源合同。
- `AutoBuildManager._compile_core_sources()` 现在通过
  `_core_source_design()` 将人类 RT-stop 核心来源构建路由到固定人类
  方法 revision 与 schema；非人类物种及其他流程保持不变。编译器会在
  产出公开 ZIP 前拒绝缺失或被改动的包内方法资源。
- 在 `tests/test_autobuild.py` 增加人类与小鼠设计选择、公开清单保留的
  回归。双语参考文档同步说明人类固定方法合同及方法文件。
- 验证结果：`pytest --no-cov -q tests/test_autobuild.py
  tests/test_source_lock.py tests/test_uploaded_task_contracts.py` 及统一上传
  合同测试套件通过；定向 autobuild 测试通过；
  `mypy --strict src/glycornascout/autobuild.py` 通过；Ruff 检查与格式
  检查通过；`git diff --check` 通过。
- 已中止的场景 C 普通 unified 尝试及其参考构建目录保留在临时评估树中；
  重新启动八 run 执行前必须重建正确的方法参考。

## 2026-12-21T21:40:03+08:00

- 场景 C 暴露了 package 侧两处任务绑定缺陷。封存任务写入器遗漏了人类
  `cell21-paperlike-repeat-trna-v1` 参考的固定 `cell21_rtstop_filters`
  映射，导致定量层按默认值正确使用 tRNA `unique`，而 cohort 层却按
  `30` 校验。`uploaded_task.py` 现在写入固定的 Repeat MAPQ 30、tRNA
  unique、genome MAPQ 30 映射，并拒绝 paperlike 参考下非 30 的 MAPQ。
- 已 `bound` 文献任务重试时再次对既有任务目录调用 `stage_template`。
  `materialize_native_template()` 现在先校验绑定任务，再复用不可变的
  `config.yaml`；公开设计变化时直接拒绝，不再重新 staging。
- 新增 Cell21 过滤合同、非标准 MAPQ 拒绝、已绑定任务复用与公开设计
  变化拒绝的回归测试。
- 验证结果：定向 `pytest --no-cov`（124 项通过）、两个改动模块的
  `mypy --strict`、四个改动文件的 Ruff 检查与格式检查、`git diff --check`
  全部通过。
- 失败尝试中已完成的 HeLa 定量文件保留在隔离评估树内，未删除任何上游
  定量结果。


## 2026-12-21T21:53:28+08:00

- 恢复已绑定的场景 C 任务时发现上一轮失败尝试遗留的派生配置缺口：根任务
  合同早于固定 `cell21_rtstop_filters` 的写入且必须保持不可变，因此
  `group_runtime` 需在按声明的 `cell21-paperlike-repeat-trna-v1` 参考
  schema 派生组级配置时应用固定的 Repeat MAPQ 30、tRNA unique 和 genome
  MAPQ 30 映射。
- 既有组级 `effective.json` 仅在缺少该过滤映射时补录，并保留原时间戳，
  使 Snakemake 复用已完成的样本定量，仅执行缺失的 cohort 和组级阶段；
  显式过滤值冲突时继续 fail-closed。
- 新增聚焦回归，覆盖组级配置派生、effective 参数补录、时间戳保持及固定
  过滤值。
- 验证结果：`tests/test_web_sync_shared_contracts.py` 通过；该测试文件的
  `ruff check` 与 `ruff format --check` 通过；`git diff --check` 通过。
  同步运行时模块既有 lint 提示保持不变。


## 2026-12-21T21:58:09+08:00

- 复用已校验的自定义参考绑定任务时发现参考清单身份口径差异：
  `web-reference.json` 解包后保留公开 `workflow_id`，而保存的 profile 和
  bundle 检查使用原生 `pipeline_id`。新增的绑定任务校验直接逐字段比较，
  因而误拒绝合法任务。`template_adapter.py` 现在先通过 package 工作流注册表
  规范化公开工作流标识，再执行严格 profile 比较；未知、冲突身份和参考
  payload 改动仍被拒绝。
- 新增回归覆盖合法公开参考 `workflow_id` 接受及未注册工作流身份拒绝。
- 验证结果：`tests/test_template_adapter_contracts.py` 与
  `tests/test_web_sync_shared_contracts.py` 共 26 项测试通过；
  `mypy --strict src/glycornascout/template_adapter.py` 通过；两个改动文件的
  Ruff 检查与格式检查通过；`git diff --check` 通过。


## 2026-12-21T22:10:12+08:00

- 复核首次场景 C 续跑后进一步收紧了旧 Cell21 任务的组级恢复逻辑。此前
  修改会把 `cell21_rtstop_filters` 写入派生 `config.yaml`，从而改变
  Snakemake `effective_configuration` 的参数快照，并可能使已完成的四个
  HeLa 定量任务失效。本次在公开入口 FASTQ 验证阶段、尚未重新启动任何
  科学命令前终止了该续跑进程。
- 对已有组级 `effective.json` 的任务，`group_runtime` 现在保持派生
  `config.yaml` 参数快照不变，仅补齐 effective 参数对象并恢复原时间戳，
  使 cohort 规则采用固定的 Repeat MAPQ 30、tRNA unique 与 genome MAPQ 30
  合同，同时继续复用已完成的样本定量。新任务仍在首次生成 effective
  配置前写入固定映射；显式冲突值继续 fail-closed。
- 更新聚焦回归，分别断言旧参数快照保持并补录 effective，以及首次物化前
  写入固定过滤映射。
- 验证结果：`tests/test_web_sync_shared_contracts.py` 共 7 项通过，
  `git diff --check` 与 `py_compile` 通过；同步运行时模块既有 mypy 提示
  保持不变。


## 2026-12-21T22:55:26+08:00

- 已完成的 Cell21 自定义参考在后续 cohort 失败后恢复绑定时无法复用：
  `build_reference()` 只要发现已有 `built/` 就拒绝，即使构建报告、源文件
  哈希、Bowtie2 身份和解析器 bundle 仍完全匹配。公开入口续跑现在会按
  所选 manifest、源校验和、软件哈希、全部索引组件、库完整性及
  `bundle.json` 校验已完成构建，再返回保存的构建报告；缺失或身份变化仍
  fail-closed。
- 同时同步包内 native-runtime 清单中已修改的 `group_runtime.py` 与
  `unified_cell21_uploads.py` 哈希。若未更新该清单，安装后的 wheel 会
  复用旧运行时缓存并静默加载过期模块。
- 验证结果：13 项聚焦测试通过，包含合成已完成构建复用／篡改回归和
  清单与文件哈希一致性检查；在真实保留的 6.3 GiB 参考上，
  `build_reference()` 以 2.65 秒复用已完成构建且未改动任何文件；
  `py_compile` 与 `git diff --check` 通过。


## 2026-12-22T01:44:26+08:00

- 真实 WGA Cell24 评估在正式计算前暴露了公开输入边界缺陷：正式 source-only
  `mouse.zip` 的 `web-reference.json` 声明已登记的 `WGA-glycoRNA-profiling`
  内部标识，而执行入口此前调用仅接受公开 `workflow_id` 的
  `native_reference_bundle()`，因此合法输入被拒绝。
- 新增面向用户 source-only ZIP 的 `source_reference_bundle()`：接受与所选流程
  匹配的公开 `workflow_id` 或精确注册的内部 `pipeline_id`，拒绝缺失或错配身份，
  且不改写原始归档。执行入口改由该边界校验后再进入 native staging；
  `native_reference_bundle()` 继续严格约束公开任务运行时 bundle。
- 新增辅助函数接受／拒绝回归，并将引擎接入测试参数化为公开与内部两种 manifest。
  聚焦 pytest（runtime、engine runtime contract、public contract sanitization、
  public manifest runtime）共 108 项通过；Ruff 检查与格式、两个改动源码模块的
  mypy strict 及 `git diff --check` 均通过。

## 2026-12-22T06:11:46+08:00

- 在源码树之外以隔离 Python 3.12.3 venv 安装的 `glycornascout 0.1.0` wheel
  完成真实应用端到端评估；未设置 `PYTHONPATH`，导入来自 `site-packages`。
- 四类真实 FASTQ 全量场景完成：General Pipeline 四库 Mouse 富集（29 个候选，
  最终 wheel 来自 `55fa1c3`，耗时 59:30.42，峰值 RSS 1,111,660 KiB）、人类
  GlycoRNA RT-stop mapping 八 run（23,373 个候选，最终续跑 wheel 来自
  `90a4a0a`，耗时 2:39:49，峰值 RSS 6,262,208 KiB）、WGA-glycoRNA-profiling
  两库 Mouse 兼容（排除 Genome 后 2,779 个公开候选，wheel 来自 `7dfa08e`，
  耗时 3:21:37，峰值 RSS 16,088,024 KiB），以及双端 poly(A) mock 的
  General Pipeline 丰度工程验证（3,606 个候选，wheel 来自 `7dfa08e`，
  耗时 35:43.12，峰值 RSS 501,752 KiB）。
- 评估暴露并修复的提交：`9bbd9bb`（词法报告路径）、`55fa1c3`（General
  实际线程传播）、`4baed18`（schema-3 已提交任务的 native 归档导出）、
  `7130b38`（人类 RT-stop 方法合同进入 auto-build）、`b474234`、`191748f`、
  `1bfa2f4`、`fc0e78f`（Cell21 过滤与绑定任务恢复）、`90a4a0a`（已验证完整
  Cell21 构建复用）、`7dfa08e`（已登记 source-only bundle 身份）和
  `4c2d99e`（通过 `repeat_segments.tsv` 解析 Repeat 成员窗口，校验 segment
  SHA-256 并保持 0-based 参考坐标）。场景 A 起始 wheel `61b8d6e` 建立了评估
  开始时的 native 工具绑定。
- 在新 Python 进程中重新打开四个已提交结果（wheel 来自 `7dfa08e`，cwd 为
  `/tmp`）：四个任务的候选、证据、样本与比对表导出均与封存字节一致，注释、
  分布、复现与 native 四类工件均成功导出。机器收据位于
  `test/real-world-end-to-end/main/06-result-consumption/result/result-consumption-summary.json`。
- 基于已完成 H9 RT-stop 结果的 Motif 位点分析首次在外部工具执行前失败，
  错误为 `Task reference FASTA lacks 16 requested record(s)`。提交 `4c2d99e`
  使用 `repeat_segments.tsv` 解析 repeat 成员并校验源 segment SHA-256。
  重建 wheel（SHA-256
  `2fbcd299bc94dab2f9301463709b73c36afef435e8b2239c9eaa7c7277b03c08`）安装后
  仅重试一次即成功：退出码 0，耗时 1:06.13，峰值 RSS 126,832 KiB；1,000 条
  51-nt 窗口（500 positive／500 control），0 条 padded，89 条 ambiguous，
  431／469 条进入分析；AME 0、FIMO 599、STREME 4，共 5,403 个 hit。本阶段
  复用场景 C 已完成产物，未重跑 FASTQ。
- 五项隔离失败边界检查在 5.23 秒内通过（峰值 RSS 96,288 KiB）：缺少配对端、
  修改输入或参考后复用计划目录、复用已提交目录及缺失工具诊断。检查脚本已区分
  任务内参考暂存 TSV 与公开结果表，并匹配当前已提交生命周期错误文本。
- 最终定向检查：`pytest --no-cov -q tests/test_site_evidence.py
  tests/test_docs_cli_parity.py` 共 314 项通过；`mypy --strict
  src/glycornascout/site_evidence.py` 通过；两个评估脚本的 Ruff 检查与格式
  检查通过。为通过公开文档脱敏门禁，两条历史过程记录中的小写内部工作流键已
  替换为公开工作流名称，事实范围保持不变。
- 清理前确认无活动任务进程、打开文件描述符或工作目录引用临时树；随后仅解除
  已忽略的项目内符号链接，并以 `rm -rf --one-file-system` 删除唯一临时目录
  `/mnt/tank/wutian/project/glycornascout-real-world-e2e-20261221T1246+0800`
  （分配占用 122 GiB，表观大小 246,062,907,311 字节）。删除后该路径、逻辑
  路径与映射链接均不存在；tank 可用字节从 38,774,077,390,848 增至
  39,102,662,168,576（释放 128,584,777,728 字节）。原始 FASTQ 与来源参考
  文件均仍在。
- 未执行 push、发布标签、PyPI／TestPyPI 上传、Pages 部署，也未修改正式 Web
  代码、MongoDB、正式参考选择或生产结果。
