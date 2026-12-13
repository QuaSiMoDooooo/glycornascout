# 物种通用模板 · main/src

`metadata-template-contract.py` 独立校验两套 AnalChem 完整父／子模板，严格限制 CSV 容量与配置路径变更，拒绝重新封存后夹带科学方法、参数、源码或权限差异。`unified-workflow-registry-v2.py` 保留原有 12×7 和原生执行绑定检查并接入明确合同；所有旧活跃验收源码保持封存。真实 32／31 文件合同及完整 937 项输入预检已通过，十二套中仍有 rPAL 未完成，详见统一工程 `docs/metadata-template-contract-2026-11-09.md`。

固定来源任务的新运行时采用 schema v2：`unified-example-results.py` 固定并复用显式完成示例的全部原生结果；`unified-result-runtime.py` 从所选完整参考发布类别、名称、长度与明确的原生计数单位，检查其它候选科学字段不变。任务保存九份代码 SHA，Web 消费者在延后加载前再次校验全部依赖。原 schema v1 的三文件任务继续兼容；生产默认 registry 尚未切换。设计与验收见统一工程 `docs/bound-quick-demo-2026-11-08.md`。

保存工作区复用实现。

`unified-web-entry.py` 将显式统一注册表接入现有 Web 表单、参数、Prepared 下载、完整来源 ZIP 检查和任务配置；七物种与无需物种名称的 Others 共用原生样本分组约束，准确版本与冻结示例必须匹配。来源与方法指纹分开记录，同一流程指纹不受先前其它流程请求影响；生产模块不改写，详见统一工程 `docs/web-entry-2026-11-08.md`。

`unified-task-config.py` 将注册表选定的完整模板复制为任务内源码，显式绑定本地工具、样本／FASTQ、单一参考及默认／高级参数；Prepared与De novo使用同包来源，Custom只使用上传manifest并支持无物种名称的custom标识。Surface／VEGF参数绑定实际cohort脚本，Cell24直接配置固定代表量化器。原模板保持封存，任务变更另有逐文件SHA；当前用于隔离接入验收，见统一工程 `docs/web-task-config-2026-11-08.md`。

`unified-workflow-registry.py` 按显式十二模板、七物种来源和准确原生 run 绑定 Web 迁移输入，核验完整模板源码并仅复制封存 payload。来源消费复用 `prepared-reference-contract.py`；示例读取拒绝未完成或指纹变化的 run，禁止回退旧缓存。执行／分发模板、原生执行终态与完整科学验收分别记录，见统一工程 `docs/web-registry-2026-11-08.md`。

`reference-rna-categories.py` 从任务所选完整 GTF／metadata／feature map 恢复八套流程的真实 RNA 类别，保留其 gene／transcript／序列／family 单位；另外四套保留明确的原生类别。按来源 SHA 核验全库并拒绝未参与当前候选的类别冲突，不改变候选身份和统计值。对应真实计数门槛见统一工程 `docs/result-rna-categories-2026-11-08.md`，生产连接尚待完成。

`prepared-reference-contract.py` 按完整导出包的封存 manifest 消费 Prepared 源文件，检查 native 完成收据绑定、来源角色／文件全集／实际 SHA、安全路径和整库注释审核；不再推断旧参考目录布局。真实84套／721项输入校验已完成，范围唯一性规则另有19项回归及完成catalogue实核。当前尚未接入生产resolver；详见统一工程 `docs/prepared-source-contract-2026-11-08.md`。

`cell24-reference-quantification.py`在独立Cell24模板中复制为`web_cell24_annotations.py`。使用原始序列SHA生成query ID，固定Bowtie种子，丰度单独保存；ncRNA／genome的原生有界命中中先取最高AS，再按完整参考rank及区间选代表。全靶序列相同的来源使用参考定义的canonical ID；同序列跨样本代表不一致时拒绝静默选首条。每条原始序列只记一次原丰度，不累加secondary命中。该实现没有穷举全部genomic位点，也没有通过序列重比对制造来源坐标。
## 完整来源结果注释

`ev-result-annotations.py`校验所选EV完整feature map与RNA FASTA全部成员、长度和序列SHA，拒绝未命中成员的冲突；结果长度取完整来源RNA长度，gene单位保留GTF merged-exonic长度，原生身份／比对区间／科学统计不变。不能把带gap的genomic span作为RNA长度。

`reference-gene-labels.py`读取完整所选GTF，保留官方gene_name；源文件未提供gene_name时，以同一条记录的gene_id作为可追溯参考标签并记录原因，不查询其它版本或编造符号。来源中的未命中gene名称冲突同样拒绝。两模块目前接入独立发布验收，生产采用仍待完整门槛。

`reference-coordinate-labels.py` 从完整所选 `rna_coordinates` 恢复通用读取器此前遗漏的官方 RNA 名称与 gene ID，兼容同记录 `gene_id`／`source_gene_id`，缺失关系保留为空、冲突拒绝，并按准确 RNA 身份和序列 SHA 连接，不改变候选、长度和坐标。AMOUR 的1,082个缺名全部恢复；四流程七物种共28个完整来源组合及92项输入SHA核验通过。兼容修正后VEGF补回48个来源gene ID，三份科学表SHA不变；当前仅接入独立发布验收，生产采用仍待完整门槛，见统一工程 `docs/coordinate-source-labels-2026-11-08.md`。


`unified-job-sources.py` 保存单任务不可覆盖的 `reference-source-binding.json`，固定完整来源 manifest、设计身份、所选源路径、Prepared 三份封存文件 SHA 或上传 ZIP SHA；不读取全局当前参考设置。Custom／De novo 来源限定在本任务 staging，Prepared 使用显式合同。该文件目前是独立基础组件，尚未接入任务构图、worker 或结果读取器；不能据此宣称运行时源文件已经校验或生产已经切换。见统一工程 `docs/job-source-binding-2026-11-08.md`。


`unified-job-runtime.py`读取任务固定来源，验证完整角色和实际字节；De novo使用保存的Prepared origin，Custom来源必须匹配原上传ZIP。任务适配器已写入binding及三个任务内运行时代码快照，Web worker按显式sources生成RNA／Site注释，避免当前全局settings重选。基础组件后的运行时接入及尚未切换的生产门槛见统一工程 `docs/job-source-runtime-2026-11-08.md`。

Custom 来源由同一任务内 runtime 的 `stage_upload` 安全解包，不再委托查询旧物种设置的 legacy staging。仅接受 manifest 声明的源文件和祖先目录，拒绝额外索引、路径越界、重复／大小写冲突、加密或特殊成员，并限制成员数与展开大小。全部字节校验后独占发布 `validated-reference.json`；重试须同时匹配 ZIP、binding、manifest 和源文件，保留已有 build，失败的半成品不会覆盖或自动采用。此处负责上传来源隔离，索引重建、全库注释和完整 FASTQ 科学等价仍由各自验收负责。
