# GlycoRNAScout Web 科学能力同步阶段验收记录

本文件是本轮五阶段同步任务的统一验收记录。每个阶段只追加事实、验证命令、实际结果、兼容情况、未验证项和本地提交号，不覆盖历史记录。

## 阶段一：冻结差异与兼容基线

### 工作位置与 Git 基线

- 正式 Web 只读项目：`/mnt/raid/wutian/project/GlycoRNA_webserver`
- 正式 Web HEAD：`d5d2b0f8285204fa068d1ed73e8ab54ce67b48d6`
- package 有效隔离工作树：`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-20261217`
- package 分支：`codex/glycornascout-web-sync-20261217`
- package 基线 HEAD：`e3525a4299f0a8b51ed04d34550509dd81420473`
- package 基线版本：`0.1.0`
- 基线工作树状态：`git status --porcelain=v1 --untracked-files=all` 无输出，工作树干净。
- 外层 `python-package-dist/` 未作为本轮开发树使用，未修改。

### 正式 Web 有效参考选择

#### Unified 参考

- 选择文件：`main/webserver/workflow/active-unified-reference.json`
- unified root：`/mnt/raid/wutian/project/GlycoRNA_pipeline/test/multi-species-pipeline-unified-version`
- registry：`main/webserver/workflow/registry/paperlike-unified-sources-v3-production-v4`
- `registry_sha256`：`00f75b5d4cd42f7ed6ea7827e0b4ad94c5be88f2dfe23b0b4b6af1bb5017ac04`
- `completion_sha256`：`70957c5f3a207003c6ce86884e9f41fd117e74e9f29f4189068ee0e823cf2aa2`

#### General 参考

- 选择文件：`main/webserver/workflow/active-general-reference.json`
- registry：`main/webserver/workflow/registry/general-rpal-source-supported-v2`
- `registry_sha256`：`2817193c78a224fcb874c1c7ef289607f74dffaf44f7caa674edc4a18d516954`
- `completion_sha256`：`9be4e08076b033dfbe14c00f29c2b8f9aca00b6b91ed83dc9f6a5ac36ec20e76`
- 登记状态：`pipeline_id=general`、`workflow_name=Unified General Pipeline`、`source_workflow_id=rpal`、7 个核心物种、`reference_snapshot=unified-2026-11-07-v1`、`reference_revision=source-supported-v2`、`status=verified_general_rpal_reference`、`production_cutover=false`。
- 公开文档名称统一使用 `General Pipeline`；内部机器标识 `general` 仅保留在底层执行和兼容边界。

### package 合同与资源基线

| 资源 | SHA-256 | 字节数 |
| --- | --- | ---: |
| `src/glycornascout/resources/native-runtime/manifest.json` | `431041e8b998ed4cb70c9f807561c3ac4e968eeff7108302b4639a06efc97790` | 169380 |
| `src/glycornascout/resources/adapter-contract.json` | `f33dd5aa3180d5afb2acc92af5663aa6047ea18a1fd9b12615bcfdd1901edfd1` | 38414 |
| `src/glycornascout/resources/workflow-contract.json` | `a07604208b8ea709b3031bc476e9d6d7fd8b2f3dff0909e1212bb8c223bd8ba4` | 52765 |
| `src/glycornascout/resources/source-lock.json` | `19aa051d6986b53c9c1aa075a7a5cf1410abb19904d2c322fd335fec71cc13d8` | 2030040 |
| `src/glycornascout/resources/result-contract.json` | `149dda28c2b15df041ddb41a844a8e9cb1c3fdb4c92132cb137b9c5131ed80c6` | 1365 |
| `src/glycornascout/resources/web-contract-snapshot.json` | `b34bb96db68aaa061c7645ed7d0de60037347384695795fea7928cab0132c45a` | 666564 |

当前 package 仍为 12 套文献流程、12 个 native adapter、12 × 7 = 84 个文献流程/核心物种组合。SCOOPS 动态文库设计、Cell21 既有 1v1 和 read-level 精确检验、rPAL 描述性路径、公共 ID 脱敏、计划/执行/导出、历史结果读取、prepared/custom/auto-build 与离线来源能力均保留在基线中。

### 正式 Web 科学来源冻结

| Web 只读来源 | SHA-256 | 字节数 |
| --- | --- | ---: |
| `main/webserver/glycoserver/general_pipeline.py` | `050a38bd47261c70420733635a36f07f1a8d9b910b85934a745e887c2115762a` | 161602 |
| `main/webserver/glycoserver/general_preprocessing.py` | `2664cb03e7980e505717eaee14b81639a1c059806ca00256fb50ac720ec926c6` | 48519 |
| `main/webserver/glycoserver/general_alignment_records.py` | `760a586a25c5447862d2ea83143e210add16eb2be70005a4816df15d03ad1799` | 17291 |
| `main/webserver/glycoserver/general_em.py` | `5f7ff685bbaa2e2bd791262e747dd6ce13ae8917fc061b22dde5b8eb980397d4` | 18165 |
| `main/webserver/glycoserver/general_reference.py` | `a7ba693e39c585e11591b56cbcdc3b56dddbb2b1f93503d7f644db180b07fcad` | 35891 |
| `main/webserver/glycoserver/general_tools.py` | `e27a7c47033e58bd17786f11ce96cf24a55efd35fdaddcc140817dc2ea488803` | 3727 |
| `main/webserver/glycoserver/comparison_status.py` | `10ff8f745ab3ad94c9eb4b41f95fe5902d4d3295e34eb1190621477b60476afe` | 4560 |
| `main/webserver/glycoserver/reference_cell21.py` | `6d893d384e4bc6836690441be5653c0e7075edd9e644ae0291aec49d0bdc1a07` | 37396 |
| `main/webserver/glycoserver/reference_contracts.py` | `c92defde88d1fbebaf4ad1471cd8a27e1972bb91e23afade0d0da23a0d4847a4` | 21945 |
| `main/webserver/glycoserver/reference_integrity.py` | `adfbd2775bb3a7f40b3c13742237db55dd9d2e54a72f287385a30e2553304073` | 29031 |
| `main/webserver/glycoserver/result_annotations.py` | `e473ddccf81553abf516cba87b174487c6039533befbbb3dd0d7e6968eb11b0a` | 77990 |
| `main/webserver/glycoserver/result_distributions.py` | `b6053469780c82d91adeb7bda96de7453332382345612e7c6e5a2983e483e980` | 22677 |
| `main/webserver/glycoserver/group_runtime.py` | `efbbf67dbb91c27888bd53e6f935debcfdf232fab66624f343d72f738c5fd086` | 32968 |
| `main/webserver/glycoserver/sample_schema.py` | `730084edacf1c2ce65691c0d71002a268af25f0f38519019585244095e7b0dc8` | 32936 |
| `main/webserver/glycoserver/replicate_bindings.py` | `8876a6686541d4f7340c311976b39761f592d8e9e5175a95f5a37798d4865a1c` | 27561 |
| `main/webserver/glycoserver/replicate_design.py` | `ecd86be0f243e351abf87e7c407db77cfba59f546ca9083ff7c22e70193e4465` | 9258 |
| `main/webserver/glycoserver/result_alignment.py` | `5a68903383d59d8e503ed73cfc0d57029a21a8f966dfdeed185edc6949c260cd` | 40207 |
| `main/webserver/glycoserver/reproduction.py` | `bb2e53c0a505cd7ae444c32b8aa9e4bada17c751c9bc5fcb82bd73919ebaddd4` | 11959 |
| `main/webserver/glycoserver/workflow_selection.py` | `56fd28c0901705949980427afa3c1139fcb2014ad063989562631f50145ae54d` | 30840 |
| `main/webserver/glycoserver/workflow.py` | `3540bae615b14c1e7ce782c6ba0aab07092a0aa5adfb3c61598a5aee67d3c35e` | 35878 |
| `main/webserver/workflow/templates/cell21-paperlike-v1/21-Cell-GSE136967/snapshot-provenance.json` | `d6ea70f428022c2ff909c5c995368176de62be086e385c9849d705827430dfa8` | 23159 |
| `main/webserver/glycoserver/source_compiler/config/cell21-human-reference-policy.json` | `dcd2e1b944e23151ff384cd5f7ec666e04eaacbabd6a82b8f52abc33a4cacee1` | 831 |
| `main/webserver/glycoserver/source_compiler/config/cell21-human-reference/annotation-admission.tsv` | `3cc65fe5aba6202d57c29fc818345330de3bc6f4e0730faaf60e0f8e913351d7` | 889811 |
| `main/webserver/glycoserver/source_compiler/config/cell21-human-reference/repeat-segments.tsv` | `8b829759bb9721d4231ec564e2a5523779aeee85be4bc6f9ad4509ff7a27b58f` | 5970 |
| `main/webserver/glycoserver/source_compiler/config/cell21-human-reference/trna-sequences.tsv` | `9a291aaee8caff349dd5946f36a4908e17f0204aba081a018fe9f624163c725f` | 97759 |
| `main/webserver/glycoserver/source_compiler/config/cell21-human-reference/reference-policy.json` | `4fb13d09a0912baa66c75e5739826d4d936cf89aaeff14630a616972864aee08` | 2963 |
| `main/webserver/glycoserver/source_compiler/config/cell21-human-reference/complete.json` | `62930cee9194070d293c38ec20e55cbada46dd816c4a99fcae70b4962dfe6f87` | 1299 |

Cell21 新模板文件冻结值：

| 模板文件 | SHA-256 |
| --- | --- |
| `main/src/cell21-analysis.py` | `afb4ad6208879a41f5dbb2caf6b2354e3790a6fb5497e9b0756c68e348a73e25` |
| `main/src/cell21_cascade.py` | `2dea7fa4de6d1b9a9ac962c8cc26509bb5e4034ca8805a54f878eb00b057aff0` |
| `main/src/workflow-runtime.py` | `4102922de5a9b71c4c93732d8c45c788b6d2bb02717e348a0b68a9e9ad9abd08` |
| `main/src/cohort-analysis.py` | `cdb05120098c33e2f426634fd03a499da22b0f2e17f55a1da7b98072bf53e9f9` |

### 迁移矩阵

| 能力 | 正式 Web 来源 | package 接入点 | 兼容处理 | 最小验证 | 阶段依赖 | 分类 |
| --- | --- | --- | --- | --- | --- | --- |
| 人类 Cell21 参考策略 | `source_compiler/config/cell21-human-reference-policy.json`、`cell21-human-reference/` | `runtime.py`、`sync-native-runtime.py`、`prepared_roles.py`、reference bundle 校验 | 保留非人类旧 schema；人类新 schema 不透传旧 concise 路径 | 方法资源哈希、Repeat/tRNA/schema 拒绝用例 | 阶段一 | 需要适配后迁移 |
| 人类 Cell21 新模板与级联 | `workflow/templates/cell21-paperlike-v1/21-Cell-GSE136967` | `sync-native-runtime.py`、`adapter-contract.json`、Cell21 adapter 资源 | 保留 package 的 1v1、参数绑定、read-level 精确检验；合并 Web Repeat 分段和 tRNA unique 新逻辑 | 小型真实级联与 Web 对照 | 阶段二 | 需要适配后迁移 |
| Repeat 成员/窗口与 spacer | `cell21-analysis.py`、`cell21_cascade.py` | Cell21 adapter `cell21-analysis.py`、`cell21_cascade.py` | 保留 393 nt spacer、固定成员顺序、MAPQ30 | 边界、spacer、投射测试 | 阶段二 | 需要适配后迁移 |
| tRNA post-CCA 与 unique | `cell21-analysis.py`、`workflow-runtime.py`、`trna-sequences.tsv` | Cell21 adapter、`reference_cell21.py` | 无 XS 标签即 unique，不额外要求 NM=0；保留旧 schema 行为 | CCA 边界、无 XS 过滤测试 | 阶段二 | 需要适配后迁移 |
| 共享结果注释与分布 | `result_annotations.py`、`result_distributions.py`、`group_runtime.py` | bundled Web runtime、`results.py`、`result_contract.py` | 保留公共 ID 脱敏与旧文件读取；新增 General 与 reference revision/schema 缓存签名 | 旧缓存、旧结果、候选/RNA identity 测试 | 阶段三 | 需要适配后迁移 |
| QC 与比较状态 | `result_alignment.py`、`comparison_status.py`、`reproduce` 相关模块 | bundled Web runtime、`results.py` | 保留旧统计状态；不可比较与不适用不补造显著性 | 科学计数法、NaN/负值拒绝、不可估计 rPAL | 阶段三 | 需要适配后迁移 |
| rPAL 不可估计设计 | `replicate_bindings.py`、`replicate_design.py` | bundled Web runtime、rPAL adapter | 先判可估计再构造/拟合模型；保留 P/FDR 缺失 | 不可估计描述性回归 | 阶段三 | 需要适配后迁移 |
| Motif site/RNA 上限 | `motif_analysis.py`、`motif_api.py`、`motif_worker.py` | `tools.py`、`site_evidence.py` | 保留 package RNA-level Motif 与离线资源；不迁 Web 上传/队列 | site 与 RNA 上限独立测试 | 阶段三 | 仅同步共享科学逻辑 |
| General Pipeline 公开入口 | `general_pipeline.py`、`general_preprocessing.py` 等 | `catalog.py`、`contract.py`、`config.py`、`task_plan.py`、`engine.py`、`api.py`、`cli.py`、docs | 作为第 13 个公开 workflow，但 native template adapter 仍为 12 个；内部 `general` 仅限底层 | CLI/API 规划、配置校验 | 阶段四 | 需要适配后迁移 |
| General 参考 | `general_reference.py`、`general-rpal-source-supported-v2` | `prepared_roles.py`、`autobuild.py`、`runtime.py` | 复用 rPAL 七物种源文件角色；不借用 Cell21 人类参考；支持独立 prepared/custom/auto-build | 七物种 source plan 与离线合同 | 阶段四 | 需要适配后迁移 |
| General 预处理与 EM | `general_preprocessing.py`、`general_em.py`、`general_alignment_records.py` | `general` 执行分支、bundled Web runtime | 普通默认无 UMI/无裁剪；`rPAL-compatible` 显式预设；保留默认 30 次和容差边界 | SE/PE、富集/丰度、无/有 UMI、版本拒绝 | 阶段四 | 需要适配后迁移 |
| General 结果与复算 | `general_pipeline._write_results`、`comparison_status.py`、`reproduction.py` | `results.py`、`report.py`、`engine.py` | 保留 fractional estimates、EM 诊断、历史读取；复算路径防回绕 | 固定 EM 输入对照、复算安全 | 阶段四 | 需要适配后迁移 |
| Web UI、MongoDB、队列、demo 刷新 | `general_demo_refresh.py`、`api.py`、`job_queue.py` | 不迁入 | Web 专属发布/队列逻辑不进入 wheel | 安装态无 Web 依赖 smoke | 不适用 | 不迁移 |

### 阶段一发现的关键设计决策

1. General 作为第 13 个公开 workflow 进入 catalog、CLI、Python API、配置、计划、执行、导出与报告体系；12 个既有文献流程和 12 个 native template adapter 保持原合同。General 使用独立执行分支，不伪装成第 13 个 native template adapter。
2. `sync-native-runtime.py` 必须支持 Web Cell21 模板的绝对路径来源，并将模板与 registry inputs 重定位到 wheel 内相对路径；不得把服务器绝对路径带入安装态依赖。
3. Web `glycoserver` 中的 General 科学模块随 bundled runtime 进入 wheel，但 `general_demo_refresh.py` 等 Web 发布专属模块不纳入公开入口，也不作为 package 依赖。
4. Cell21 新模板不得被旧 package adapter 覆盖。阶段二将把 Web 新科学逻辑合并进 package Cell21 adapter，同时保留 package 的 1v1、参数绑定、公共 ID 和 read-level 精确检验合同。
5. 旧 authority 和等价收据保持原始覆盖范围；阶段五只新增覆盖人类 Cell21 与 General 的收据，不把代表性用例扩大为全流程、全物种完整等价。

### 阶段一验证

- 已核对 package 工作树、分支、HEAD、暂存区和未提交修改。
- 已核对正式 Web HEAD、两个有效参考选择文件、registry SHA-256 和关键科学来源 SHA-256。
- 已对比 package bundled `glycoserver` 与正式 Web 同名模块，确认 General 七个核心模块在 package 中缺失，Cell21、结果注释、分布、QC、比较状态、rPAL 与 Motif 相关共享模块存在版本差异。
- 已确认 Cell21 Web 新模板位于 `unified_root` 之外，现有 `_safe_relative()` 与 `_materialize_registry_contract()` 不能直接处理该路径。
- 本阶段不修改科学执行逻辑，不运行耗时科学计算。

### 阶段一未验证项

- 阶段二至阶段五的代码、文档和安装产物验证尚未开始。
- 本阶段未重新运行全量 pytest、mypy、Ruff、MkDocs、build 或 twine；最终发布门禁集中在阶段五执行。

### 阶段一提交

- 状态：已完成。
- 阶段一提交：`cf0473194eb6edd112028a5e2bb983fb88e51ce8`；该提交之后的记录修订提交仅补齐此提交号，不改变基线内容。
- 下一阶段：阶段二，同步人类 RT-stop 参考与完整执行链。

## 阶段二：同步人类 Cell21 RT-stop 参考合同与执行链

### 状态与工作树

- 记录时间：`2026-12-20T19:19:14+08:00`。
- 开发工作树：`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`。
- 分支：`codex/glycornascout-web-sync-stage2-20261217`。
- 阶段二开始基线：`4d346d513af0008f0a0f2cf57b3433a2004e5fc3`（保留 `e3525a4299f0a8b51ed04d34550509dd81420473`、`cf0473194eb6edd112028a5e2bb983fb88e51ce8` 和阶段一补录历史）。
- 阶段二核心实现提交：`8429002686681d4653e23d86b2671256341b2a2b`。
- 修改范围：38 个明确文件，其中 26 个原已跟踪文件、11 个新增小型方法资源文件，以及为冻结上游 TSV 增加 1 条精确路径 whitespace 规则的 `.gitattributes`。未修改正式 Web、相邻 `GlycoRNA_pipeline`、既有参考目录或生产结果。
- 临时落点：本轮未在 package 工作树外创建调试产物；本轮未提交的 8 个 `.orig` 备份位于同一工作树内，已明确排除，不进入暂存或提交。缓存、`.pyc`、`.part`、`.tmp`、`.rej` 未进入候选提交。

### 阶段二实现范围

1. **参考 revision/schema 单一合同**
   - 在 `reference_cell21.py`、`reference_contracts.py` 中明确：
     - `PAPERLIKE_REVISION = "paperlike-unified-sources-v3"`
     - `PAPERLIKE_SCHEMA = "cell21-paperlike-repeat-trna-v1"`
   - paperlike schema 仅允许人类 Cell21；revision/schema 冲突提前拒绝。
   - 旧 unified Cell21 schema 保持可读，旧可选 `projection_*`／`reference_catalog` 角色继续兼容。
   - 未把 revision/schema 扩展到全局 `EffectiveConfig`；由任务配置、参考 manifest、绑定收据和运行时校验共同承载，旧配置可读。

2. **参考编译、上传与完整性链**
   - synced Web 共享模块覆盖：`reference_builders.py`、`reference_integrity.py`、`raw_references.py`、`reference_uploads.py`、`unified_cell21_uploads.py`、`source_zip.py`、`compact_references.py`、`workflow_selection.py`、`source_compiler/compile_sources.py`、`source_compiler/source_contract.py`。
   - paperlike 资产被拒绝走旧 concise 路径；缓存身份纳入 revision/schema/method contract；上传在昂贵构建前规范化并校验。
   - `raw_references` 与构建产物写入解析后的 revision/schema、`web-assets.json`、`build-report.json`。

3. **任务绑定与公开适配器**
   - `uploaded_task.py` 将 revision/schema 写入任务 `config.yaml`、`references.json`、`uploaded_reference` 与 `task-binding.json`，并拒绝设计/manifest 冲突。
   - Cell21 三个 adapter 同步：`cell21-analysis.py`、`cell21_cascade.py`、`workflow-runtime.py`；`adapter-contract.json` 更新三份 adapter SHA-256，保留 package 的 1v1、参数绑定、动态 SCOOPS 和 read-level 精确检验路径。
   - `engine.py` 的 `build_design()` 支持 `reference_schema`，传入设计合同。

4. **方法资源与打包清单**
   - 新增并提交 11 个小文件：两份源头脚本（`freeze-cell21-human-method.py`、`prepare-cell21-paperlike.py`）、`cell21-human-reference-policy.json`、`cell21-human-reference/` 下 5 个合同/表文件、以及 3 个小型固定 filter FASTA。
   - `native-runtime/manifest.json` 当前记录：`files=845`、`copied_files.web_modules=161`、`files` 中方法参考源 3 个。
   - `source-lock.json` 同步 `method_resources` 与 `method_sources`；`source-lock` 生成器新增辅助函数只读回放结果与现有锁文件一致。
   - 冻结 `trna-sequences.tsv` 保留 Web 原始字节与 SHA-256 `9a291aaee8caff349dd5946f36a4908e17f0204aba081a018fe9f624163c725f`；其 12 列数据行的尾部制表符按上游冻结内容保留，通过 `.gitattributes` 对单一精确路径设置 `whitespace=-trailing-space`，不改变解析字段和 `complete.json` 引用的哈希。

5. **回归测试补充**
   - 扩展 `test_unified_cell21_upload_contract.py`、`test_uploaded_task_contracts.py`、`test_source_lock.py`、`test_web_contract_snapshot.py`，覆盖 human-only paperlike、revision/schema 冲突、旧 unified schema 兼容、严格角色集合、任务绑定字段、锁文件方法资源与参考快照。

### 阶段二验收命令与实际结果

- 定向 pytest：

  ```bash
  cd /mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217
  PYTHONPATH=src /mnt/raid/wutian/project/GlycoRNA_webserver/python-package-dist/.venv/bin/python -m pytest --no-cov     tests/test_runtime.py     tests/test_adapter_contract.py     tests/test_web_contract_snapshot.py     tests/test_unified_cell21_upload_contract.py     tests/test_source_lock.py     tests/test_uploaded_task_contracts.py     tests/test_engine_runtime_contract.py     tests/test_public_reference_manifest_runtime.py     tests/test_uploaded_reference_runtime.py
  ```

  结果：退出码 0，180 项测试通过。

- 静态类型检查：

  ```bash
  /mnt/raid/wutian/project/GlycoRNA_webserver/python-package-dist/.venv/bin/python -m mypy --strict src
  ```

  结果：`Success: no issues found in 32 source files`（仅保留既有 pyproject unused section 提示）。

- 受影响 Python 文件语法检查：对 `git diff --name-only -- '*.py'` 与新增 `.py` 逐个执行 `python -m py_compile`，全部通过。

- package-owned 范围 Ruff：

  ```bash
  .../python -m ruff check scripts/generate-source-lock.py src/glycornascout/engine.py src/glycornascout/uploaded_task.py tests/test_source_lock.py tests/test_unified_cell21_upload_contract.py tests/test_uploaded_task_contracts.py tests/test_web_contract_snapshot.py
  .../python -m ruff format --check <同一组 7 个文件>
  ```

  结果：`All checks passed!`，格式检查 7 files already formatted。

- 项目配置下的标准 `ruff check src tests scripts`：退出码 0；`pyproject.toml` 已明确排除 `src/glycornascout/resources/adapters` 与 `src/glycornascout/resources/native-runtime`。直接检查同步的 Web/native 源码时存在继承自上游的 E501/C408 等风格差异；本轮未对这些 vendor/native 模板做大规模格式化，也未把该既有 lint 差异包装成本轮新增问题。仅修复了本轮 package-owned `uploaded_task.py` 的一处超长行及 5 个 package-owned 文件的格式。

- 差异与卫生：

  ```bash
  git diff --cached --check
  git-hygiene audit --repo <worktree> --threshold-mib 10 --max-siblings 100
  ```

  结果：`git diff --check` 通过（含单一 `.gitattributes` 精确豁免后）；`git-hygiene` 审计 46 个候选，摘要为 `OK: audited 46 Git candidate(s); no blocking findings above 10485760 bytes or 100 siblings`。

- 清单与资源只读核对：
  - `source_lock_method_resources_match=yes`
  - `source_lock_method_sources_match=yes`
  - `manifest files=845`；`copied_files.web_modules=161`；方法参考源 3 个。
  - `cell21-human-reference/` 5 个文件、`method-reference-sources/` 3 个文件；`src/`、`tests/`、`scripts/` 未发现大于 10 MiB 的文件，未发现缓存/临时候选。

- 提交与实际状态：核心实现已提交为 `8429002686681d4653e23d86b2671256341b2a2b`；本验收记录随后以独立 docs 提交保存。8 个 `.orig` 仍作为未跟踪备份保留，不进入 Git。

### 阶段二未验证项与边界

- **大型人类 Prepared 参考资产未随 wheel 内置**：本阶段同步了参考合同、方法资源、构建脚本、adapter 与 manifest，不把 Web 服务器绝对路径写入包；完整大型参考仍需外部 prepared source／custom ZIP／独立 auto-build，属于阶段四至阶段五安装产物联调范围。
- **Dfam 未入 wheel**：继续通过固定 URL、缓存和 SHA-256 物化；本阶段未联网下载或重建 Dfam。
- **未执行真实 FASTQ 级联／全量参考重建**：本阶段验证为小型合成夹具和合同回归，未重跑真实多 FASTQ、全物种参考或生产 Web 对照；不把测试夹具表述为完整科学实跑。该边界需在后续阶段按授权范围复核。
- **未执行阶段五最终发布门禁**：全量 pytest、完整构建、wheel 隔离安装、twine、mkdocs 严格构建留待最终阶段集中运行。
- 阶段二后续入口：阶段三，共享结果合同、QC/统计状态、rPAL 可估计性、Motif 上限与结果名称传递。
