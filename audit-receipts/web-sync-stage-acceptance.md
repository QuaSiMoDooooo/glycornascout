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

## 阶段三：共享结果合同、QC/统计状态、rPAL 可估计性与 Motif 上限

### 状态与工作树

- 记录时间：`2026-12-20T19:45:05+08:00`。
- 开发工作树：`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`。
- 分支：`codex/glycornascout-web-sync-stage2-20261217`。
- 阶段三开始基线：`624e90b`（阶段二验收记录提交）；阶段二实现提交为 `8429002686681d4653e23d86b2671256341b2a2b`。
- 阶段三实现提交：`0a02bb9d0d2a198198e47754c536cdc36ca38f2a`。
- 修改范围：15 个明确文件（13 个原已跟踪资源文件、新增 `comparison_status.py`、新增阶段三回归测试），实现提交统计 `631 insertions(+), 79 deletions(-)`。未修改正式 Web、相邻 `GlycoRNA_pipeline`、既有参考、生产结果或发布配置。
- 临时落点：仅在 package 工作树 `tmp/` 内生成并删除本次快照核验临时文件；工作树外未新建调试产物。既有 8 个未跟踪 `.orig` 备份继续保留且未暂存。

### 阶段三实现范围

1. **候选与 RNA 身份、公共结果与缓存身份**
   - `group_runtime.py`：`_merge_candidates()` 仅在 `pipeline_id != 'cell21'` 时把重复 `rna_id` 替换为 `candidate_id`；Cell21 多组汇总保留生物学 `rna_id`。
   - `public_results.py`：`fold_change_status == 'not_applicable'` 时输出空 log2FC 并保留状态；注释连接优先 `original_candidate`，再回退 `original_rna`。
   - `result_annotations.py`：纳入 `reference_snapshot/reference_revision/reference_variant/reference_schema` 和 `web_source_binding`；新增 `_compatible_signature()`，兼容 `candidate-annotations-v16` 且拒绝 reference 身份已变化的旧缓存；保留 package 公共 ID 脱敏和旧结果读取。
   - `result_distributions.py`：缓存版本升至 `native-candidate-counts-v6`，签名纳入 reference 身份；兼容 v4/v5 读取边界并拒绝 reference/schema 变化后的旧缓存；保留现有 12 流程分布与公共脱敏逻辑。
   - `comparison_status.py`：新增共享比较状态读取/应用/合并/行状态模块，保留设计期状态与运行期 `statistical`/`unavailable` 状态。

2. **共享 QC 数值合同与输出一致性**
   - `result_alignment.py`：`VERSION` 升至 6；新增 `measurement()` 和 `public_metrics()`，支持有限非负普通十进制与科学计数法，拒绝 NaN、Infinity、负数、溢出和非法类型；布尔度量规范化，未知字段不输出。
   - `public_qc_rows()`、`legacy_tsv()` 与 `alignment_tsv()` 统一使用公共指标合同；Alignment TSV 保留明细 `value` 与显式 `status`（含 `not_applicable`），避免 JSON/TSV 丢字段。
   - 保留 package 的 Alignment 摘要重建与缓存失效版本检查；未迁入 General Pipeline 专属 EM 结果构建分支。

3. **比较状态在结果面板与筛选证据中的传递**
   - `result_sections.py`：比较计划合并 `comparison-status.json`，证据预览输出 `comparison_status`、`comparison_reason`，QC 摘要使用 `public_metrics()`。
   - `screening_evidence.py`：合入 runtime comparison status，输出不可用比较行与回退状态，不把描述性/不可比较结果补造为显著性结果。
   - `screening_overview.py`：面板计划合并运行期状态，不可用面板显式标记 unavailable；缓存输入纳入 `comparison-status.json`，版本升至 3。

4. **rPAL 可估计性保护**
   - `replicate_bindings.py`：`bind_rpal_enrichment()` 在构造 `DESeqDataSetFromMatrix` 前检查 replicate 数和设计秩；不可估计时使用归一化矩阵的 `sweep()` 生成描述性效应及缺失 P/FDR；纠偏步骤允许缺少成对 IP/Control 的 replicate，并把缺失纠正值排除出均值。
   - 用原生 `isolated-rpal-v4/25-biorixv-rPAL-seq` 模板实际执行绑定验证：绑定产物含 `replicated <-`、秩判定、条件 `DESeqDataSetFromMatrix`、`if (is.null(fitted))`、`sweep(counts[, selected, drop = FALSE], 2L, sf[selected], '/')` 与 `model_status <- 'descriptive'`，且不再调用 `counts(dds, normalized = TRUE)`。

5. **Motif 独立上限**
   - `motif_analysis.py`：`MAX_SITES = 50000`、`MAX_RNA_RECORDS = 20000` 分别独立；`prepare_windows()`、`prepare_inputs()`、`run_analysis()` 接受 `max_sites` 参数，RNA-level 仍使用独立记录上限。
   - `motif_worker.py`：向 `run_analysis()` 显式传递 `MAX_SITES`。
   - `web-contract-snapshot.json`：同步 `downstream_tools.motif.max_sites = 50000`、新 manifest 哈希及 4 个共享模块哈希。

6. **参考输入名称核对**
   - 只读核对 `prepared_roles.REQUIRED_ROLES`、`template_name()`、`AutoBuildPlan.as_dict()`、`download_plan()` 与 `PreparedRoleBuilder.build()` 的公开 source plan、下载落盘名和最终角色文件关系。
   - 与 Web `reference_contracts.required_roles()` 的差异属于既有 schema/species 分发与离线来源适配；本轮未发现可复现的公开名称到实际输入不可用断层，因此不强行改动命名，也不新增额外测试。

7. **资源清单与包内契约快照**
   - `native-runtime/manifest.json`：`files=846`、`copied_files.web_modules=162`，更新 11 个修改模块并新增 `comparison_status.py` 哈希；manifest SHA-256 为 `9e9490365aa57806f82f5d2554f8194cf61108328dbfe2825b9a4006eeb8e1bb`。
   - `scripts/export-web-contract-snapshot.py --check` 通过；包内 `web-contract-snapshot.json` 与包资源一致。该快照不等同于当前正式 Web 的 authority 结论，冻结 authority 留阶段五更新。

### 阶段三验证命令与实际结果

- 定向 pytest（受影响的共享结果、工具、参考、契约快照与锁文件范围）：

  ```bash
  cd /mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217
  PYTHONPATH=src /mnt/raid/wutian/project/GlycoRNA_webserver/python-package-dist/.venv/bin/python -m pytest -o addopts="--strict-markers --no-cov" \
    tests/test_results.py \
    tests/test_engine_runtime_contract.py \
    tests/test_result_commit_guards.py \
    tests/test_public_contract_sanitization.py \
    tests/test_tools_runtime.py \
    tests/test_literature_scope_regressions.py \
    tests/test_distribution.py \
    tests/test_web_sync_shared_contracts.py \
    tests/test_prepared_roles.py \
    tests/test_web_adapter_config.py \
    tests/test_web_contract_snapshot.py \
    tests/test_source_lock.py
  ```

  结果：`210 passed in 9.26s`。新增 5 个最小回归夹具覆盖：QC 科学计数法/非法值及 Alignment TSV、Cell21 重复 `rna_id`、reference/schema 缓存失效、rPAL 可估计性绑定、Motif Site/RNA 独立上限。

- 包含冻结 Web authority 比对的同一批测试：

  ```bash
  PYTHONPATH=src .../python -m pytest -o addopts="--strict-markers --no-cov" <上述 12 个文件> tests/test_web_authority_contract.py
  ```

  结果：`226 passed, 1 failed`（共 227 项）。唯一失败为 `test_web_authority_matches_every_checked_in_package_contract`，其原因是包内冻结的 `contracts/web-authority/2026-12-13/f1a17d4e/contract.json` 仍记录旧 `motif.max_sites=20000` 与旧模块哈希；比对器报告 9 项差异：`motif.max_sites`、`motif_analysis.py` 的 package/web 两个哈希、`public_results.py` 的 package/web 两个哈希、`result_annotations.py` 的 package 哈希、`result_distributions.py` 的 package/web 两个哈希，以及阶段二已形成的 `source_contract.py` package 哈希差异。该冻结 authority 与等价收据按阶段五要求更新，本阶段不通过放宽测试或回改科学实现消除差异。

- 类型、静态与语法检查：

  ```bash
  .../python -m mypy --strict src
  .../python -m ruff check src tests scripts
  .../python -m ruff format --check src tests scripts
  .../python -m py_compile <13 个修改/新增 Python 文件>
  ```

  结果：`mypy` `Success: no issues found in 32 source files`（仅既有 pyproject unused section 提示）；Ruff `All checks passed!`，格式检查 `112 files already formatted`；13 个 Python 文件语法编译通过。

- 契约与 Git 审计：

  ```bash
  PYTHONPATH=src .../python scripts/export-web-contract-snapshot.py --check
  git diff --cached --check
  git-hygiene audit --repo <worktree> --threshold-mib 10 --max-siblings 100
  ```

  结果：Web 契约快照验证通过；暂存差异检查通过；候选审计 `OK: audited 23 Git candidate(s); no blocking findings above 10485760 bytes or 100 siblings`（23 = 15 个本次候选 + 8 个既有未跟踪 `.orig`，均未进入暂存）。

### 阶段三未验证项与交接

- `contracts/web-authority/2026-12-13/f1a17d4e/contract.json` 与对应 equivalence receipt 未在阶段三更新；上述 9 项 authority 差异留阶段五依据最终 Web 迁移范围和重新核验结果统一更新，不把包内 snapshot 刷新表述为生产等价。
- General Pipeline 的公开入口、独立执行、EM/QC 全分支、General 专属结果与复算安全仍属阶段四；阶段三已完成其直接依赖的共享比较状态、QC 数值合同、Motif 上限和缓存身份基础。
- 未执行真实 FASTQ 级联、全量参考重建或最终发布门禁；留待阶段五集中运行。
- 既有 8 个 `.orig` 备份仍为未跟踪文件，不提交、不删除。
- 下一阶段：阶段四，接入 General Pipeline 的公开配置、CLI/API、独立执行与结果体系。

## 阶段四：General Pipeline、独立执行与绑定复算安全

### 状态与工作树

- 记录时间：`2026-12-20T20:55:00+08:00`。
- 开发工作树：`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`。
- 分支：`codex/glycornascout-web-sync-stage2-20261217`。
- 阶段四开始基线：`74dbb5d30885b41e7dc98ba19474ac64eefb147a`。
- 阶段四实现提交：`468b45cdc28a37d886173b807902febd68c576b1`（`feat(web-sync): add general pipeline and binding guard`）。
- 修改边界：只在上述 package 工作树内修改；未修改正式 Web、生产参考、生产结果、MongoDB 或正式服务。
- 临时落点：阶段四小夹具位于授权工作树内 `tmp/general-stage4-smoke-p1to5z7d/`；该目录不进入 Git。既有 8 个未跟踪 `.orig` 备份保留且不进入提交。

### 阶段四实现范围

1. **General 公开入口与配置合同**
   - 在 `catalog.py` 增加第 13 个公开入口 `General Pipeline`；保留原 12 套原生模板与冻结 84 个核心物种组合，General 是独立 RNA-level 入口，不进入原生模板 engine/adapter 映射。
   - 新增 `general_config.py`、`general_contract.py`、`general_runtime.py`：实现 General 配置、参数/预处理解析、样本条件校验、参考来源选择与离线来源适配。
   - 默认分析模式为 `enrichment_comparison`，要求每个实验组同时提供 `input` 与 `enriched`；`abundance_detection` 只接受 `input`。默认 `read_layout` 从输入自动推断为 `single_end` 或 `paired_end`，显式值与输入冲突时拒绝。
   - 默认 `preprocessing_preset="none"`：不裁剪、不捕获 UMI；`rpal-compatible` 必须显式选择，解析为两轮 Cutadapt 与 R1 5′ 12-nt UMI；`custom` 必须提供显式预处理块。
   - 新任务执行器为 `cutadapt-em-v2`；`cutadapt-em-v1` 与 `legacy-primary-v1` 只保留历史结果读取语义，不作为新任务执行器。`em_tolerance` 严格执行 `0 < value < 1`，默认迭代上限保持 30。
   - General 支持 7 个核心物种；custom reference 不借用 Cell21 人类专用参考，原生流程的历史默认值不变。

2. **CLI、Python API 与独立执行**
   - `cli.py` 接入 `--quantification-mode`、`--read-layout`、`--execution-version`、`--preprocessing-preset` 等选项，并在帮助文本中明确默认行为、适用条件与历史版本边界。
   - `config.py`、`engine.py`、`results.py`、`runtime.py`、`autobuild.py` 补齐 General 的计划、执行、结果、报告、导出、auto-build 与旧结果读取边界。
   - 包内新增 6 个 General 原生运行模块：`general_alignment_records.py`、`general_em.py`、`general_pipeline.py`、`general_preprocessing.py`、`general_reference.py`、`general_tools.py`；任务执行不依赖 Web 仓库或 MongoDB。

3. **包内资源与契约快照**
   - `src/glycornascout/resources/native-runtime/manifest.json`：纳入 6 个 General 模块并刷新 4 个共享结果模块的哈希。最终 `files=852`，manifest SHA-256 为 `10f445fffe0e7a04831e6e7b1c4d55615a58496cb65909183540cc87605420b0`。
   - `src/glycornascout/resources/web-contract-snapshot.json`：刷新包内 12 个原生模板合同的 manifest/源哈希，保持 84 个核心来源计划；没有把该刷新表述为正式 Web authority 等价。
   - `scripts/export-web-authority-contract.py`、`scripts/export-web-contract-snapshot.py`、`scripts/render-contract-docs.py`、`scripts/verify-docs-i18n.py` 与相关测试按“12 套原生模板 + 1 个独立 General 公开入口”收口。
   - `docs/support-matrix.md` 与 `docs/support-matrix.zh.md` 同步 General 的能力与来源角色说明；完整双语 General 教程与导航页面留阶段五按最终安装产物补全。

4. **bound General custom-root 复算竞态根因修复**
   - 问题根因：原 `_write_general_binding()` 只记录任务内 `analysis/native/general-reference/` 的参考文件哈希，没有记录外部 custom root/bundle 与输入 FASTQ 的不可变来源摘要。已 `bound` 任务的同合同重跑可先通过任务内哈希校验，随后 `_prepare_execution_lifecycle()` 删除 `analysis/` 并重新从当前外部 root 归档；外部 `web-reference.json`、参考 FASTQ 或输入 FASTQ 在两次运行之间变化会被静默接纳。
   - 修复 `template_adapter.py`：
     - 抽取 `bound_reference_source_record()`，在写入绑定收据前构建外部来源记录；`record_bound_reference_source()` 保持原原生流程调用语义。
     - General 自定义 root 记录源路径、逐文件 SHA-256 清单、任务内 `reference-root.zip` 相对路径及其 SHA-256；bundle 记录源 ZIP 路径与 SHA-256。
     - `_verify_bound_general_task()` 在清理或写入前校验：输入 FASTQ 清单（路径、字节数、SHA-256）、任务内参考文件哈希、`reference_mode` 与 effective 一致、custom 模式必须有 `source_input` 且路径与 effective 一致，再调用 `_verify_source_input()` 比较当前外部源与绑定摘要。
   - 修复 `engine.py`：
     - `_general_input_records()` 在首次绑定时为每个输入 FASTQ 记录绝对路径、字节数与 SHA-256；`_write_general_binding()` 将输入清单与外部 source receipt 一次写入绑定的 `task-binding.json`。
     - `_run_general_in_runtime()` 对 custom root/bundle 先调用 `bound_reference_source_record()`，再进行绑定；源内容与任务快照不一致时在标记 `bound` 前拒绝。
     - `WebserverEngine.execute()` 的既有顺序保持为：获取目录锁 → `verify_bound_task()` → `_prepare_execution_lifecycle()`。外部参考或输入变化在删除 `analysis/`、写运行状态、调用 `_execute_locked()` 之前抛出 `WorkflowError`。
   - 新增 `tests/test_general_pipeline.py` 最小夹具覆盖：
     - 未变化 custom root 可通过 `verify_bound_task()` 并进入 `_execute_locked()`；
     - 外部 `web-reference.json`、参考载荷、输入 FASTQ、任务内参考文件、custom bundle 任一变化均在首次任务写入前拒绝；
     - 拒绝后 `config.json`、`effective.json`、`config.yaml`、`task-binding.json`、参考快照、已提取任务内参考文件和哨兵文件逐文件 SHA-256 保持不变；
     - 缺少 custom `source_input` 收据时 fail-closed。
   - 实测 `job5` 真实小夹具（公开 CLI，custom root，1 个 input + 1 个 enriched FASTQ）成功完成：`workflow="General Pipeline"`，1 条候选；`task-binding.json` 记录外部参考 6 个文件、`analysis/native/reference-root.zip` SHA-256 `5ab009d537fc2594fcba28715d08b63c9af0a85eae66f6e5c6b69ccff491f651`，以及 `s1_r1_1`/`s2_r1_1` 两个输入 FASTQ 的字节数与 SHA-256；写后再次调用 `verify_bound_task(job5)` 通过。

### 阶段四验证命令与实际结果

- General 定向回归：

  ```bash
  cd /mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217
  PYTHONPATH=src /mnt/raid/wutian/project/GlycoRNA_webserver/python-package-dist/.venv/bin/python -m pytest --no-cov -q tests/test_general_pipeline.py
  ```

  结果：`23 passed`（0 failed）。覆盖 General 配置默认值、成组/条件与范围校验、处理预设、7 核心物种、参考角色/损坏/逃逸拦截，以及新增的 bound custom-root/bundle 复算拒绝分支。

- 关键调用链回归：

  ```bash
  PYTHONPATH=src .../python -m pytest --no-cov -q \
    tests/test_template_adapter_contracts.py tests/test_general_pipeline.py \
    tests/test_contract.py tests/test_api.py tests/test_cli.py tests/test_engine_runtime_contract.py
  ```

  结果：全部通过（121 项进度点，无失败）。

- 全量 pytest（排除冻结 Web authority 用例）：

  ```bash
  PYTHONPATH=src .../python -m pytest -o "addopts=--strict-markers --no-cov" \
    --ignore=tests/test_web_authority_contract.py
  ```

  结果：`996 passed in 25.67s`。此前单独运行 `tests/test_web_contract_snapshot.py` 时发现包内快照仍记录旧 manifest 哈希；运行 `scripts/export-web-contract-snapshot.py` 刷新 3 行后，该组 `5 passed`。

- 冻结 Web authority 单独复核：

  ```bash
  PYTHONPATH=src .../python -m pytest --no-cov -q tests/test_web_authority_contract.py
  ```

  结果：`1 failed, 16 passed`。唯一失败仍是阶段三已记录的冻结 authority 9 项差异，包括 `motif.max_sites`、共享结果模块哈希及阶段二来源合同哈希；该冻结对照与 equivalence receipt 按计划留阶段五统一更新，未放宽测试或以刷新 snapshot 代替 authority 处理。

- 类型、静态检查与差异检查：

  ```bash
  .../python -m mypy --strict src
  .../ruff check src/glycornascout/engine.py src/glycornascout/template_adapter.py \
    src/glycornascout/contract.py src/glycornascout/general_config.py \
    src/glycornascout/general_contract.py tests/test_general_pipeline.py
  .../ruff format --check <同一组 6 个文件>
  git diff --check
  ```

  结果：mypy `Success: no issues found in 35 source files`；Ruff `All checks passed!`；格式检查 `6 files already formatted`；`git diff --check` 无输出。

### 阶段四未验证项与交接

- 公开产品级中英文 General 教程、导航、CLI/API 文档与配置示例尚未在本阶段成体系补齐；阶段四只完成 support matrix 和包内合同/测试，完整 `docs/` 页面与 i18n 同步留阶段五。
- 未运行完整多物种参考重建、全量 FASTQ 或生产 Web 对照；`job5` 是小型合成夹具真实执行，用于验证绑定与公共产物合同，不代表完整数据科学验收。
- `cutadapt-em-v1` 与 `legacy-primary-v1` 新任务拒绝分支和历史结果读取边界已有合同测试；真实历史结果复算仍按“执行器不可用则明确拒绝”的合同处理。
- 阶段五仍需集中运行全量 pytest（含覆盖率门禁）、`mypy`、`ruff` 全体范围、`mkdocs build --strict`、i18n 校验、构建 wheel/sdist、`twine check`、隔离安装与 `.venv` 可编辑安装同步；并处理冻结 authority 与最终权威对照。
- 既有 8 个 `.orig` 仍为未跟踪备份，不提交、不删除；`tmp/general-stage4-smoke-p1to5z7d/` 不进入 Git。
- 下一阶段：阶段五，冻结源码、补齐全套双语文档与安装产物验收、处理 authority 对照并完成最终本地提交。

## 阶段五：发布门禁、双语文档与安装产物验收（部分完成，authority 受阻）

- 记录时间：`2026-12-20T21:20:00+08:00`。
- 开发工作树与分支同上；阶段五起始 HEAD：`28c486e`（阶段四验收记录）。
- 完成范围：
  - 新增 `docs/workflows/general-pipeline.md` 与 `general-pipeline.zh.md`，并在 `mkdocs.yml` 接入 Workflows 导航。文档覆盖默认 `enrichment_comparison`、仅 Input 的 `abundance_detection`、SE/PE 自动推断、默认无裁剪/无 UMI、显式 `rpal-compatible`、执行版本与 `em_tolerance` 边界、custom 参考角色、CLI/Python API 与输出。
  - 对阶段四 package-owned 变更运行 Ruff 格式化与必要静态修复；清理 `general_runtime.noop_preprocessing()` 中未使用变量，并使 `config.py`、`general_runtime.py`、相关测试符合仓库格式门禁。
  - 未修改正式 Web、生产参考、生产结果或 MongoDB；未执行 push、正式标签、PyPI/TestPyPI。

### 阶段五门禁结果

- 全量 `pytest`（含冻结 authority 测试）：

  ```text
  1018 passed, 1 failed in 49.52s
  Total coverage: 77.95% (fail-under=75 reached)
  template_adapter.py 77%, uploaded_task.py 84%, tools.py 87%
  ```

  唯一失败：`tests/test_web_authority_contract.py::test_web_authority_matches_every_checked_in_package_contract`，仍为已记录的 9 项冻结 authority 差异。

- 全量 `pytest`（排除 authority 测试）：

  ```text
  1002 passed in 48.39s
  Total coverage: 74.48% (仅因排除 web_authority 对照测试；不作为覆盖率门禁通过声明)
  ```

- 静态与文档门禁：
  - `mypy --strict src`：`Success: no issues found in 35 source files`。
  - `ruff check src tests scripts`：`All checks passed!`。
  - `ruff format --check src tests scripts`：`116 files already formatted`。
  - `mkdocs build --strict`：通过（仅 Material for MkDocs 生命周期提示，无严格构建警告）。
  - `scripts/verify-docs-i18n.py`：`Verified 35 English and Chinese documentation pages and 5227 internal links`。
  - 文档与契约定向 pytest：`69 passed`（General、文档 i18n、公开文档合同、web-contract snapshot 组合）。

- 构建与隔离安装：
  - `python -m build`：成功生成 `glycornascout-0.1.0.tar.gz` 与 `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`。
  - `twine check dist/*`：wheel 与 sdist 均 `PASSED`。
  - 在工作树内 `tmp/stage5-venv` 创建隔离环境并安装最终 wheel；从工作树 `tmp/` 目录且不设置 `PYTHONPATH` 验证：
    - 导入路径位于 `tmp/stage5-venv/lib/python3.11/site-packages/glycornascout/__init__.py`；
    - `__version__ == "0.1.0"`；
    - `GlycoRNAScout().workflows()` 返回 13 项且包含 `General Pipeline`；
    - `glycornascout catalog --route rna --json` 包含 `General Pipeline`；
    - `glycornascout --help`、`glycornascout tool --help` 正常；
    - 隔离环境 `glycornascout example --out stage5-install-run` 后 API 读取 39 条候选。

### 阶段五未完成项与明确阻塞

- **Web authority 受阻**：只读核验正式 Web 工作树当前 HEAD 为 `beb0b43d9ac92e8a34d321a958dc37c40a82afe5`，且存在大量用户未提交改动；现有冻结 authority 绑定 `f1a17d4e858e4bb3eb7cfc7e24b42adeabcaadc9` 与对应 equivalence receipt。`scripts/verify-current-web-authority.py` 因 “Cross-runtime receipt Web commit differs from the authority contract commit” 退出，无法以现有收据为移动后的 Web HEAD 签发新 authority。未刷新 `contracts/web-authority/...`，也未把包内 snapshot 刷新表述为生产等价。
- 若要收口阶段五 authority，需要在稳定、明确的 Web 提交上重新执行三类跨运行时科学对照（WGA RNA 计数、Cell21 RT-stop、Motif 全套）并生成新 equivalence receipt，再更新 authority 与测试引用；这会超出当前只读与小型夹具验证范围，需用户确认 Web 提交及是否授权重跑对照。
- 未执行完整 FASTQ、全量参考重建或生产 Web 对比；隔离 wheel 只验证公开入口和 packages 示例，不将小型夹具或示例读取表述为全量科学验收。
- 因 authority 门禁未通过，本轮不把阶段五标记为已验收，也不创建“阶段五完成”提交；已通过的双语文档、格式化和受阻事实分别以独立 docs/style 提交保存，后续可在解除 authority 阻塞后追加最终收口提交。

## 最终收尾：authority 更新、科学验证与最终安装包验收

- 记录时间：`2026-12-21T00:28:59+08:00`。
- 有效 package 工作树：`tmp/glycornascout-web-sync-stage2-20261217`，分支
  `codex/glycornascout-web-sync-stage2-20261217`，起始 HEAD：
  `64e3e31fca3319bfbe534f13ba01a6123443b9a9`。
- 正式 Web 只读基线：HEAD
  `beb0b43d9ac92e8a34d321a958dc37c40a82afe5`。未修改正式 Web 的代码、
  运行配置、参考登记、示例发布记录或 MongoDB，也未执行 push、发布标签、
  PyPI/TestPyPI 上传或历史改写。

### Authority 与 General 公开合同

- 旧基线 `contracts/web-authority/2026-12-13/f1a17d4e/` 及其收据保持原样；
  新基线写入独立位置 `contracts/web-authority/2026-12-20/beb0b43d/`。
  新收据的 `package.source_commit` 仍为生成时 HEAD `64e3e31`，没有手工改写
  为后续提交；新 authority 通过固定 Web 提交、工作树补丁摘要和相关源码哈希
  绑定实际审阅状态。
- 导出、比较、快照、收据验证和当前 Web 验证入口均显式传递本次 authority
  与收据路径，旧格式继续可读；`check-web-authority-contract.py` 保持 schema 2。
- 公开流程层增加独立 General Pipeline 合同，覆盖 RNA-level、SE/PE、
  Input–Enriched 富集、仅 Input 丰度、默认 `none`（无 UMI、无裁剪）、显式
  `rpal-compatible` 预设、`cutadapt-em-v2`、UMI、EM、统计、参考选择和
  结果单位；不把 12 套原生模板适配器改为 13 套，84 个核心参考组合保持
  原有约束。
- `ParameterSpec`、authority 导出与比较补充 `exclusive_max`；
  `em_tolerance` 的有效范围为 `0 < em_tolerance < 1`。
- schema 1 旧文件保持原样，继续可作为历史 JSON 读取和追溯；它们不直接改写成
  schema 2 对照。迁移路径是以新审阅的 Web 状态调用
  `export-web-authority-contract.py --web-root ... --web-commit ... --receipt ... --output <新路径>`
  独立生成 schema 2 authority，并在快照、检查和当前 Web 验证入口中通过
  `--authority` 与 `--receipt` 显式指向对应文件；所有旧文件、旧收据及原始来源
  信息均保留，不覆盖迁移前证据。
- 两个代表性的包级有意差异保持为 `package-general-runtime-boundary` 与
  `package-configuration-validation-boundary`；`production_cutover=false`，
  `production_equivalence_verified=true` 只表示三个代表用例科学等价。

### 证据复用与科学执行范围

- 旧跨运行时收据的 WGA glycoRNA profiling、GlycoRNA RT-stop mapping 与
  Motif 三个代表用例在输入、参考、参数和相关源码哈希一致时复用；它们分别
  从封存的原生序列计数、原生位点计数矩阵和完整 Motif 工具执行开始，不称为
  完整 FASTQ 重跑。新 authority 明确记录 Web 提交、工作树补丁和双端源码哈希。
- 人类 GlycoRNA RT-stop mapping 小型真实执行：使用最终隔离 wheel 中与
  `adapter-contract.json` 一致的三个适配器，以及 prepared 人类 Repeat/tRNA
  真实 Bowtie2 索引。人类级联顺序为
  `DV -> ZV -> HCV_JFH1 -> repeat -> retroviral -> trna -> genome`，非人类为
  `repeat -> trna -> genome`。Repeat 面板 19 个成员、顺序 1–19、393 nt
  spacer、容器长度 16429，MAPQ 30 映射 `URS000000A142_9606:7` 守恒；tRNA
  354 条经精确 post-CCA 哈希去重、285 条补 CCA，`unique` 通道无 `XS` 且不要求
  `NM=0`，精确探针映射到预期 tRNA 成员且计数守恒。收据：
  `tmp/final-general-wheel-validation-20261221-001/cell21-human-prepared-execution-summary.json`；
  最终 wheel 重装后全部 claims 仍为 true。未运行完整基因组与完整 cohort。
- General 固定输入重放：同一计数/EM 输入上，30 次上限臂为 29 个候选且
  四库均未收敛；5000 次上限臂四库分别在 49、50、54、51 次收敛，候选 30 个；
  候选交集 28，B 新增 `URS0000D54E0F_10090`、`URS00022ADFBC_10090`，
  移除 `URS00000EF58B_10090`。逐库估计总量与保存计数最大相对差小于
  `5e-12`，候选 count、baseline count、fold、P 和 FDR 与保存表最大差为 0。
  同一输入上独立重放原 read 名称臂得到 22 个候选，22 与 29 的交集 19、
  原名称独有 3、唯一内部身份独有 10。两臂 RPM 分母均为逐库 EM 估计总量；
  preset 比对分支没有向 Bowtie2 显式传入 `score_min`；名称或内部身份先影响
  SAM alignment-unit 聚合，再影响候选集合和 EM 输入，UMI 分组键使用 UMI
  与序列，不包含 read 名称，Bowtie2 名称相关机制仅表述为可能机制。重放所用
  `general_pipeline.py`、`general_em.py`、`general_preprocessing.py` 哈希
  与最终 wheel 一致。收据：
  `tmp/final-general-wheel-validation-20261221-001/fixed-input-replay-summary.json`、
  `tmp/final-general-wheel-validation-20261221-001/original-name-fixed-input-replay-summary.json`。
  5000 次只用于灵敏度对照，正式默认值不变。
- 最终安装态 wheel 在清空 `PYTHONPATH` 后从源码树外运行三类真实 General
  任务：SE 无 UMI 无裁剪富集（两库各 40 reads，`TX1` count 30、baseline 2、
  fold 15、P `3.06792436e-11`、FDR `6.135848721e-11`，每库 40 个 read
  EM 组、2 次迭代收敛）；PE 无 UMI 无裁剪丰度（40 reads 形成 20 个
  concordant fragment，每库 20 个 fragment EM 组，`TX1`/`TX2` 各 10，
  RPM 500000，P/FDR 缺失且 `fold_change_status=not_applicable`）；显式
  `rpal-compatible` 富集（两轮真实 Cutadapt、捕获 R1 5′ 12 nt UMI，每库
  20 个 UMI 组，`TX1` count 20、baseline 4、fold 5、P `7.708572781e-08`、
  FDR `1.541714556e-07`）。三条任务公开 workflow 均为 `General Pipeline`，
  候选 TSV、证据 TSV、`candidate-annotations.json` 与 `report.html` 均生成；
  收据：`tmp/final-candidate-build-20261221-002/final-installed-wheel-validation-summary.json`。

### 自动化门禁与打包

- 全量 `.venv/bin/python -m pytest`：`1029 passed in 51.80s`，总覆盖率
  `77.95%`，`tools.py` `87%`、`template_adapter.py` `77%`、
  `uploaded_task.py` `84%`。
- `.venv/bin/python -m mypy --strict src`：
  `Success: no issues found in 35 source files`。
- `.venv/bin/ruff check src tests scripts`：`All checks passed!`；
  `.venv/bin/ruff format --check src tests scripts`：
  `116 files already formatted`。
- 文档、authority、合同与分发规则定稿后的受影响回归：
  `tests/test_contract.py`、`tests/test_cross_runtime_equivalence.py`、
  `tests/test_distribution.py`、`tests/test_docs_cli_parity.py`、
  `tests/test_docs_i18n.py`、`tests/test_docs_public_contract.py`、
  `tests/test_web_authority_contract.py`、`tests/test_web_contract_snapshot.py`
  共 `412 passed in 12.69s`（`--no-cov`，不影响此前全量覆盖率结果）。
- `.venv/bin/python -m mkdocs build --strict` 通过；
  `PYTHONPATH=src .venv/bin/python scripts/verify-docs-i18n.py`：
  阶段五为 35 页与 5227 条内部链接；最终新增双语过程记录后为
  `Verified 36 English and Chinese documentation pages and 5392 internal links`。
- authority 定向入口全部通过：
  `validate-cross-runtime-receipt.py`、`export-web-contract-snapshot.py --check`、
  `check-web-authority-contract.py`、
  `verify-current-web-authority.py --root /mnt/raid/wutian/project/GlycoRNA_webserver`。
- 打包曾发现 `.orig` 被 Hatch `artifacts` 模式重新纳入 wheel/sdist；根因是
  `artifacts` 优先级高于普通 `exclude`。已在 `pyproject.toml` 的 `artifacts`
  中追加 `.orig`、`.part`、`.tmp`、`__pycache__`、`.pyc` 与 `.pyo` 的否定模式，
  并在 `tests/test_distribution.py` 增加回归断言。最终构建扫描 wheel 1036
  个成员与 sdist 1226 个成员，均无上述残留模式。
- 首次候选构建位于 `tmp/final-candidate-build-20261221-002/dist/`：
  `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`（SHA-256
  `3a78a69578196263c30ce49f219f875bcb9a5bb905124895d7d29ef5d4669bfc`）
  与 `glycornascout-0.1.0.tar.gz`（SHA-256
  `2fd30c2db2f0886a9d2937476d9cdad1ffdd93e9662a28ebd06dd3ec9d053386`）。
- 文档、忽略规则与验收记录定稿后重建至
  `tmp/final-candidate-build-20261221-003/dist/`。003 wheel 与 002 字节相同，
  SHA-256 同为
  `3a78a69578196263c30ce49f219f875bcb9a5bb905124895d7d29ef5d4669bfc`，
  因此 002 目录中基于该 wheel 的 General 三类安装态真实执行继续绑定同一
  发行包；003 sdist 因新增双语过程记录由 1226 个成员变为 1228 个，SHA-256 为
  `a85b06a476a3d208af60b5c35802f7d26e304dbac48c5b0cba68a3ccf457d505`。
  `twine check` 对两份 003 归档均 `PASSED`，扫描 wheel 1036 个成员与 sdist
  1228 个成员均未命中 `.orig`、`.part`、`.tmp`、`__pycache__`、`.pyc` 或
  `.pyo`，sdist 含两份 `docs/PROCESS`。wheel 内 `general_pipeline.py`、
  `general_em.py`、`general_preprocessing.py` 的 SHA-256 仍分别为
  `050a38bd...`、`5f7ff685...`、`2664cb03...`，与 authority 收据及固定输入
  重放使用的模块一致。
- 003 wheel 强制重装到 `tmp/final-wheel-venv` 后，从 `/tmp`
  且清除 `PYTHONPATH` 验证导入路径位于 site-packages、版本 `0.1.0`、
  Python API 返回 13 个流程并包含 `General Pipeline`；最终摘要为
  `tmp/final-candidate-build-20261221-003/final-installed-wheel-validation-summary.json`，
  无 `PYTHONPATH` 的帮助输出保存于同目录 `installed-cli-help.txt`
  （SHA-256 `a04c1405...`）与 `installed-tool-help.txt`（SHA-256
  `9991bddc...`），导入检查保存于 `installed-import-check.json`。
- `git diff --check` 与候选文件审计要求所有跟踪候选小于 10 MiB、单目录
  少于 100 个；8 个既有 `.orig` 备份保留但不跟踪、不进入 wheel/sdist、
  不提交。`tmp/`、`dist/`、验证环境与收据不计入 Git。

### 未验证边界与复现说明

- 未运行完整原始 FASTQ cohort、全物种参考重建或正式 Web 生产对照；本轮
  不把这些范围表述为已验证。人类参考使用已封存的小型 prepared 资产验证
  绑定、索引和信号投影，完整基因组级联仍需在完整样本上按正式流程复算。
- 若需人工复核 General 三类小型任务，在隔离环境安装最终 wheel 后，以
  `tmp/final-general-wheel-validation-20261221-001/{se-enrichment,pe-abundance,rpal-enrichment-strong}.yml`
  为配置模板，清空 `PYTHONPATH` 从工作树外执行
  `glycornascout identify --config <yml>`（默认执行，不加 `--dry-run`），再读取任务目录中的
  `glycornascout-run.json` 与 `analysis/public/`。预期公开 workflow 为
  `General Pipeline`，计数、EM 组和预处理字段与上述收据一致。
- 若需人工复核人类 RT-stop 小型执行，使用
  `tmp/final-general-wheel-validation-20261221-001/cell21-human-prepared-execution.py`
  对已登记的只读 prepared 人类参考运行；预期 `claims` 全部为 true，且不写回
  正式参考或生产结果。

---

## 2026-12-21T10:37:08+08:00 发布工作流与 GitHub Pages 验收

### 基线、修复与本地提交

- 本轮发布工作树为 `tmp/glycornascout-web-sync-stage2-20261217`，起始
  `HEAD` 为 `fefa148ef9563c6efd64f6d0d55f2fd619f8201e`；远端
  `origin/main` 为 `e3525a4299f0a8b51ed04d34550509dd81420473`，是本地
  14 个已验收 package 提交的祖先，因此采用普通快进推送，没有 force push
  或历史重写。
- `.github/workflows/wheel-gate.yml` 的安装态 smoke 不再硬编码公开流程
  数量 12，而是从 `catalog.WORKFLOWS`、`catalog.NATIVE_TEMPLATE_WORKFLOWS`
  与 `catalog.GENERAL_PIPELINE` 单一事实来源验证：13 个唯一公开流程且包含
  `General Pipeline`；12 个原生模板适配器与 84 个
  `NATIVE_TEMPLATE_WORKFLOWS x CORE_SPECIES` 参考组合保持独立合同；Python
  API 与 CLI `catalog --json` 的公开流程集合与 catalog 一致。
- `tests/test_release_workflows.py` 从 YAML 中提取实际 Python heredoc 并
  执行：正常 13/12/84 合同通过，删除 `General Pipeline` 的陈旧 12 流程
  catalog 必须失败，避免仅做无效字符串匹配。
- 本次发布修复提交为
  `a7bce90f5375cf823dca8e892118fb9ecf8f2d6f`
  （`fix(release): align wheel gate with public workflow catalog`），仅包含
  `.github/workflows/wheel-gate.yml` 与 `tests/test_release_workflows.py`。

### 定向验收

- `ruff check tests/test_release_workflows.py`：`All checks passed!`；
  `ruff format --check tests/test_release_workflows.py`：通过。
- `PYTHONPATH=src .../.venv/bin/python -m pytest --no-cov
  tests/test_release_workflows.py`：`31 passed in 2.38s`。
- 从工作流 YAML 提取的同一 Python smoke 在最终安装态 wheel 上运行，实际
  输出：`wheel=0.1.0 runtime=bundled workflows=13 native_adapters=12
  reference_combinations=84`，并验证 import 来自隔离安装目录。
- `.../.venv/bin/python -m mkdocs build --strict`：通过；
  `PYTHONPATH=src .../.venv/bin/python scripts/verify-docs-i18n.py`：
  `Verified 36 English and Chinese documentation pages and 5392 internal links`；
  `.../.venv/bin/python scripts/verify-versioned-docs.py`：
  `verified versioned docs: dev, 0.1.0, latest, English and Chinese`。
- `git diff --check` 与 git-hygiene 候选审计通过；未重跑未受影响的完整
  pytest、FASTQ 或参考重建，继续复用上一轮已绑定源码与 wheel 身份的收据。

### 推送、Actions 与 Pages

- 发布提交已普通快进推送至 `QuaSiMoDooooo/glycornascout` 的 `main`：
  `e3525a4..a7bce90 HEAD -> main`，远端 `main` 为
  `a7bce90f5375cf823dca8e892118fb9ecf8f2d6f`。
- GitHub Actions：
  - Documentation run `50714504000`
    （`https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/50714504000`）：
    `completed / success`，`docs` job 成功。
  - CI run `50714504026`
    （`https://github.com/QuaSiMoDooooo/glycornascout/actions/runs/50714504026`）：
    `completed / success`；Python 3.11、3.12、3.13 测试，lint/类型/文档，
    distribution build 与 release-candidate gate 全部成功。
- 既有 Pages 事务发布完成：`origin/gh-pages` 为
  `1a922a23642bac9f10cb678288ae3097c38a7a0f`
  （`Publish verified Pages transaction for e3525a4...`），包含部署提交
  `30dab00cc849267f70c703baa8db6461550524f0`
  （`Deployed a7bce90 to dev with MkDocs 1.6.1 and mike 2.2.0`）。
- `https://quasimodooooo.github.io/glycornascout/versions.json` 实际内容保持
  `dev` 与 `0.1.0`（alias `latest`）。本次 General Pipeline 文档位于
  `dev`；`0.1.0` 与 `latest` 继续展示既有发行文档，不包含本次新增的
  General Pipeline 页面，未被伪装为已发布版本。

### 线上中英文验收

- 英文页面：
  `https://quasimodooooo.github.io/glycornascout/dev/workflows/general-pipeline/`；
  中文页面：
  `https://quasimodooooo.github.io/glycornascout/dev/zh/workflows/general-pipeline/`。
  两页 HTTP 200，`Last-Modified` 均为本次发布窗口，标题为
  `General Pipeline - GlycoRNAScout`，语言分别为 `en` 与 `zh`。
- 真实 Chrome 验收（桌面 2504x1253、窄屏 390x844）：
  - 通过语言菜单实际完成英文到中文、中文到英文切换，切换目标 URL 正确；
  - 桌面导航显示 13 个公开流程入口，窄屏导航抽屉可展开并显示
    `Workflows` 与 `General Pipeline`；
  - 正文在两种语言与窄屏下均无横向溢出（`scrollWidth - innerWidth = -15`），
    标题、正文与版本/语言入口可见；
  - 两页各检查 42 个同源页面链接与静态资源，全部 2xx，失败数 0；
  - 两页浏览器控制台错误与警告数均为 0；
  - 实际渲染正文覆盖 RNA-level、SE/PE 与 concordant pairs、
    `enrichment_comparison` 的 input/enriched、`abundance_detection` 的
    input/RPM/TPM、默认 `preprocessing_preset: none` 与不裁剪/不捕获 UMI、
    显式 `rpal-compatible` 两轮 Cutadapt 与 R1 5′ 12-nt UMI、`custom`
    Cutadapt、`cutadapt-em-v2`、`em_max_iterations` 默认 30、
    `0 < em_tolerance < 1`，以及 `qc.tsv`、`candidate-annotations.json`、
    `rna-distribution.json` 与报告输出。

### 范围与工作树状态

- 本轮未发布 PyPI/TestPyPI，未创建发布标签，未修改正式 Web 服务、参考资产、
  MongoDB 或生产结果，也未重启正式 Web。
- 8 个既有 `.orig` 备份继续保留、不跟踪、不提交；`tmp/`、构建产物与验证
  环境未进入 Git。最终过程记录以独立文档提交追加到 `main`，随后按同一
  `docs.yml` 事务再次验证 `dev` 页面。
