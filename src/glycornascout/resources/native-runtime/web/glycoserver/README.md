# Flask 服务模块

`reference_downloads.py` 提供 `/api/downloads` 的独立统一／论文归档命名空间。统一来源只按明确 registry 的完整角色合同读取，核验源包完成收据、manifest、ZIP成员和大小，元信息保留原生构建身份并省略服务器绝对目录。论文归档显式调用历史源合同，保持完整原物种集合；不会调用当前提交选择器。完整归档 ZIP 以 1 MiB 块流式传送，统一预构建 ZIP 与单文件则支持 Range。下载版本选择不会启用或回退 Analyze 的运行时。原论文Download分区已接入，整体生产默认切换仍待完整科学门槛。

`workflow_selection.py` 按 request／app context 加载显式配置的统一 `WebEntry`，实际接通模板、参考下载、参数、示例审核、上传预检和新任务配置；不替换历史 `literature` 全局函数。统一入口激活时拒绝 generic／未知流程绕过；缺失显式入口的统一新提交明确失败。历史任务读取其已保存来源。Quick demo 使用规范示例设计并委托固定代次发布，不因个人项目／分析名称反复重建；上传审核重验 ZIP 与预检合同是否一致。独立真实路由验收 `entry-v3-direct` 覆盖84组合、680请求和12任务DAG。`GLYCO_UNIFIED_REGISTRY` 尚未设为生产默认，整体默认切换仍待完整科学门槛；不能把可配置入口或小型调度测试当作最终切换。

`unified_demo_refresh.py` 为显式统一入口创建固定路径的永久 demo 代次；全部产物就绪后，仅以数据库中的 `demo_generation` 指针发布，不移动旧目录或切换公共文件链接。`result_locations.py` 验证代次、配置 SHA 和所选设计；`api.job_record` 在每个请求中固定一份记录，使授权、元信息和结果文件读取同一代次。损坏或缺失的代次明确返回409，不能退回旧目录。`demo_refresh.refresh_if_stale(..., entry=...)` 委托此实现，缺少显式入口的统一 snapshot 拒绝回退。`store.replace_completed_demo` 比较原记录更新时间并完整替换已完成永久任务；生成失败、数据库冲突或提交响应丢失均不改写旧结果。RNA／Site 实际验收见相邻统一工程 `docs/demo-generation-publication-2026-11-08.md`；默认分析入口、统一 registry 和十二套永久 demo 仍待整体切换。

固定来源任务的 schema v2 扩展：`literature_worker.py` 按任务保存的完成收据复用准确 Quick demo；`task_reference_sources.py` 在任务启动和延后加载扩展前校验九份任务内代码，按完整所选来源发布 RNA 类别／名称／长度和原生计数单位；`workflow.py` 保留提交 configuration，不在输出 manifest 时查询当前全局设置。历史三文件 schema v1 继续兼容。实现通过相邻 Pipeline 的任务内运行时显式注入，不改共享读取器全局状态。生产默认统一 registry 与永久 demo 尚未切换；真实复用范围见相邻统一工程 `docs/bound-quick-demo-2026-11-08.md` 和本项目 PROCESS。

`reference_cell21.py`复用相邻统一工程已独立验证的Cell21全库来源审核逻辑，检查完整RNA序列、固定代表与别名、BED12／metadata、声明外显子与序列SHA、全部短参考直接投影及未定位原因。`unified_cell21_uploads.py`提供独立的统一快照建库入口：非人类九个源角色，human十四个源角色；仅用上传目录文件重建原生Bowtie2 2.4.4级联与任务内FAI，保留完整RNA／catalog／直接映射供后续注释及结构使用。缺源、旧投影合同、路径逃逸、校验和或整库注释错误在索引前拒绝，失败不发布`web-assets.json`。该入口尚未接入共享生产上传dispatcher；七物种完整建库、FASTQ科学等价及生产选择仍须完成独立验收，不能据小型测试或酵母单物种建库报告生产已切换。

RNA detail 的结构接口只读取共享预计算目录。API 从提交时绑定的参考解析完整 RNA 序列，并按完整序列、RNA 类型和已发布范围校验结构；未收录或不符合类型策略时返回 unavailable。Cell24 使用代表 RNA 的全长序列，不使用候选片段或含 flank 的搜索靶。Results 页面不提供预测请求；结构布局下载读取页面显示的同一模型。

详情中的结构状态为`precomputed`或`unavailable`。已验证的共享目录记录按序列与长度精确匹配；类型排除、超出已构建范围或缺少完整 RNA 序列时不读取其他任务的结构，也不回退到片段结构。用户上传参考采用相同的共享目录查找规则，不生成任务级结构记录。回归覆盖十二流程，见`tests/test_unified_structure_unavailability.py`。

`unified_structure_sources.py`独立枚举所选统一参考的完整RNA来源，包含未命中及无直接坐标成员、真实gene代表转录本与独立miRBase角色；Cell24带flank的比对靶明确不参与RNA结构建模。共享`reference_structures.build_reference_structures`接受显式`source_records`及安全的独立`index_name`，使统一参考结构准备复用现有模型与深度验证而不读取旧bundle。来源目录、诊断与全库预测分别记录，见相邻统一工程`docs/unified-structure-preparation-2026-11-08.md`。

EV全库结构按所选manifest的实际角色枚举：RNA feature层始终保留；仅在同时声明`feature_gene_map`与`gene_annotation`时枚举原生gene代表转录本，两角色缺一即拒绝。六个非人类物种不要求不存在的gene层，也不读取人类或其它流程的注释。七物种角色回归、选定gene层与半缺合同拒绝纳入`test_unified_structure_sources.py`。

RNAfold对单核苷酸仍执行真实`RNA.fold`并保存其配对和MFE。ViennaRNA 2.7.2的单点绘图坐标为NaN，因此对长度为1且结构为`.`的记录明确使用`[[0,0]]`，`layout_source=single_nucleotide_origin`。其余序列保持原生坐标及有限值校验；不删除短来源RNA，不伪造碱基配对或放宽多碱基异常。真实工具、独立worker及落盘读回见`tests/test_structure_monomers.py`。

统一参考快照的序列／结构输入由`reference_sequences.py`从任务保存的config及明确源manifest读取。Cell21使用完整`rna_fasta`与精确metadata occurrence，详情按exon和链换算RNA内位置；小RNA流程连接canonical class/ID到BLAST subject，成熟miRNA使用独立角色。Surface/MERR及EV gene候选明确采用来源GTF的一条代表转录本（Ensembl canonical优先，其次最长，再精确ID排序），不把gene span或跨异构体exon并集合成为RNA。EV的完整源修订使用feature ID连接`rna_fasta`及feature_map长度/SHA，不把含内含子的原生BED span当RNA序列。其余transcript与Cell24精确序列单位保持不变。每个访问源复核SHA；上传／De novo拒绝目录或符号链接逃逸，缺角色／身份／序列直接报错，gzip解压及FAI只写任务派生缓存。历史任务沿用历史路径；此兼容接入尚未切换生产参考或demo。全库结构预计算仍须另行接入统一源合同。

本目录保存任务 API、输入合同、任务记录、工作进程和结果转换。`parameters.py` 集中定义两路线可用参数、默认值、格式适用性与后端校验，由 `/api/parameters` 提供给前端；MongoDB 只保存任务实际选择。`workflow.py` 从相邻 `GlycoRNA_pipeline` 只读加载归档配置与参考，并按任务生成 RNA 样本、比较与统计配置；`mouse_results.py` 将 RNA 汇总表转换为查询表，不将映射位点称作 RT-stop。两条路线空白模板分别由 `/api/templates/site`、`/api/templates/rna` 提供，归档示例另有专属入口并锁定参数。运行任务、上传数据和令牌只保存在忽略 Git 的 `../runtime/` 与本地 MongoDB 中。

修改输入合同或科学解释时同步更新 `../README.md` 和相关测试。不要在模块目录存放上传文件、归档数据或生成结果。

`literature.py::selection_path` 对 Cell24 正式示例选用相邻验证项目 `main/03-execution/result/cell24-thresholds-2026-11-06/pmn-pair/samples.tsv`，只含 pMN_Input/GSM7932316/SRR27034834 和 pMN_WGA/GSM7932317/SRR27034830。旧九库表仅用于用户设计角色及历史追溯；示例下载、两种示例模式和模板评估均遵守两库范围。其它十一套仍按各自正式样本表加载，技术 run 与生物学重复按源实验分别解释。

`cell24_bindings.py` 在任务本地策略中设置 `counts_per_library`（默认 30）、FDR 和 RPM fold；每物种根据实际独立文库数 N 过滤序列总 count>系数×N，技术文件和配对端不增加 N。候选模块使用各库全部 mapped 权重、同来源 Input、右尾 Fisher 和每比较独立 BH，默认 FDR<0.05、RPM fold≥4。`literature_results.py` 将原生 `glycorna-candidates.tsv` 转为候选／证据，保留代表 RNAtype，全部小 RNA 定量另作背景；Web 候选与证据统一排除 Genome 类别，原生统计与 BH 背景保留。`cell24_cache.py` 校验 PMN 两库验收、实际策略和 cohort 清单 SHA-256。Quick demo 从原生 3,244 条候选中展示 1,618 条已注释 RNA（11 个非零类型）；De novo／上传任务采用同一转换规则；其作者对照可随原生归档保留，De novo／上传参考任务的 `author_benchmark=None`，不读取作者 workbook。

统一 Surface 提交合同由 `sample_schema.py` 和 `workflow_selection.py` 维护。`parameter_contract.py` 提供 Analyze 与历史 Results 共用的参数标签。`replicate_bindings.py` 将 Test vs Control 的 FDR 与效应量阈值传给任务本地 DESeq2 适配器，De novo 保留原示例的模型和计数输入。原论文的较早单端分析仅由已保存的任务结果和归档读取。`cohort_bindings.py` 保留论文版复现绑定。

`reproducibility.py` 将 `native-deterministic-v1` 参数绑定到每任务的独立源码快照：SCOOPS/AMOUR 的 Kallisto 单线程定量、AMOUR 的固定 Clumpify 读取/处理线程与种子、ONT 的项目内固定种子 Salmon，以及 VEGF 依据读段身份的并列命中分配。`literature.py` 从 GEO 原记录纠正 VEGF 人示例的 HUVEC cohort。已通过两次完整入选数据验证的示例版本登记在 `runtime/reproducible-examples.json`；复用前核验回执和产物 SHA-256。`demo_refresh.py` 在持久示例版本过期时重新转换已验收结果，成功后替换显示目录并保留历史副本；失败时保留原示例且不重发通知。

`references.py` 定义七物种参考目录、归档默认组合、下载白名单与自定义参考的 FASTA／TSV 校验。`GET /api/references` 返回两条路线共十四个选项；`GET /api/references/<route>/<species>/<filename>` 只下载对应白名单文件。设计中的 `reference_source` 为 `archive`、`catalog` 或 `custom`，两条路线分别用 `protocol` 确定；`custom` 可使用 `species=custom`，物种名可选，组装标识仍需提供。Others 由界面自动使用 `user-uploaded` 组装标识；RNA-level 上传基因组与 spliced RNA FASTA，site-level 上传基因组与 RNA 注释 TSV。worker 将自定义参考复制至任务目录、校验注释坐标、构建 Bowtie2 索引，并在运行工作流前更新参考清单与配置校验和。

`uploads.py` 提供临时上传会话、文件名解析、内容预检和提交前复核。`POST /api/uploads` 创建会话；`POST /api/uploads/<id>/files` 逐文件上传，`GET /api/uploads/<id>` 查询状态，`DELETE /api/uploads/<id>/files/<file_id>` 或 `DELETE /api/uploads/<id>` 移除文件或会话。上述会话接口使用创建时返回的 Bearer 令牌。`POST /api/uploads/<id>/review` 接收 `design` 和 `file_map`（设计 `file_key` 到上传 `file_id`），返回检查项与 `review_id`。普通任务以 JSON 调用 `POST /api/jobs`，携带 `design`、`upload_id`、`file_map` 和 `review_id`，并使用同一 Bearer 令牌；旧 multipart 提交保持兼容。示例使用 `POST /api/design/review`，继续从服务器只读加载归档文件。会话文件保存在忽略 Git 的 `runtime/uploads/`，24 小时到期清理；上传会话不进入 MongoDB，任务仍写入 MongoDB。

`fastq_validation.py` 的上传预检至多读取前 2,000 条 reads，四行 FASTQ 的单行上限为 1 MiB；上传请求写入文件后由后台线程写回 `quick_validated` 或 `invalid`，浏览器通过会话状态接口轮询。上传时顺路计算原文件 SHA-256，记录 `upload_seconds`；预检记录 `quick_validation_seconds`。`worker.py` 在任何比对或预处理前并行逐文件做全量 gzip/FASTQ 校验及哈希复核，记录 `full_validation_seconds`、reads 和 `fully_verified`。若原件变化或内容损坏，任务停在 `failed` 并记录 `full_fastq_validation` 阶段。样本的 `file_key`、`file_id`、原文件名和设计关联不会因校验改变。

`worker.py` 将 Snakemake 启动前的配置读取、逐文件格式检查、FASTQ 全量校验、历史格式校验和、参考准备及 manifest 生成，按开始与完成事件写入任务的 `workflow.log`。每条事件带本地时区的 ISO 8601 时间戳；失败事件也记录阶段和文件标识。Snakemake 标准输出追加在预处理事件之后，Jobs 页 Current analysis 中可下载同一日志。

两条路线的普通新任务只允许 `input_format=fastq`，文件后缀为 `.fastq`／`.fastq.gz`。`/api/profile` 和 `/api/parameters` 只公布该格式；`/api/uploads`、暂存复核及旧 multipart `/api/jobs` 均拒绝普通任务提交其他格式。小鼠归档示例仍使用服务端只读的 `prepared_fastq`，历史格式的设计校验、任务读取和结果下载继续保留。

`review.py` 输出六类提交前检查（通过／警告／错误）及不含访问令牌的可移植配置。复核响应返回配置摘要，提交时 `launch` 将其写入任务记录和 `configuration.json`，任务状态与下载接口继续提供该配置。`notifications.py` 只在 SMTP、发件人及站点公开地址均配置时允许填写一个邮箱，并分别通知成功与失败终态；失败邮件只给出任务状态链接，不转发原始错误详情。通知发送失败仅更新 `notification_state`，不改变分析状态。通知令牌短暂保存在权限 0600 的任务目录隐藏文件，邮件发送后删除。

Jobs 邮箱查询采用邮箱验证码与限时会话：验证码 10 分钟过期、单次使用、最多 5 次验证尝试；每个邮箱每分钟最多申请一次、每日最多 10 次。MongoDB 仅保存验证码摘要与访问会话令牌摘要，并使用 TTL 索引清理过期记录。验证后会话最多 30 天；授权查询按不区分大小写的邮箱匹配任务，仅返回未过期且非永久任务，并按 `created_at` 降序排列。访问会话只能操作相同邮箱绑定的任务；已有逐任务 Bearer 令牌行为保持不变。

完成任务可通过 `/#/results?id=<job_id>` 直接查看服务器保存的结果；完成任务的 GET 状态、结果与下载接口允许以高熵任务 ID 作为只读链接能力，不允许通过直链执行删除或结构预测等写操作。新普通任务使用随机 ID；分配时排除 MongoDB 任务、任务目录、上传暂存目录、删除暂存目录、占用预留和过期 ID 账本。过期清理先将任务 ID 追加并 fsync 到 `runtime/expired-job-ids.txt`，之后才移除任务目录及 MongoDB 记录；账本用于对已清理任务返回 HTTP 410，与从未存在的 HTTP 404 区分。Quick demo 固定为 `<hyphenated-workflow-name>-demo`，缓存任务永久保留，重复提交复用现有记录；12 套示例结果不进入过期清理。

`DELETE /api/jobs/<id>` 需任务 Bearer 令牌，过期任务在清理前仍可由令牌持有者删除。接口先删除服务器任务目录，再删除 MongoDB 记录；文件清理失败返回 HTTP 500，保留任务记录供重试。运行中的任务先向 worker 进程组发送终止信号。

`structures.py` 验证 dot-bracket 配对并保存坐标 JSON 及来源，前端根据配对和坐标动态绘图。`reference_structures.py` 是参考准备阶段的离线构建器，可从 Rfam seed 或经核实的 RNAcentral／Rfam 文件导入精确匹配结构，并批量处理所选完整 RNA 来源。已发布结果页只通过共享目录读取结构；准备阶段产物和索引位于忽略 Git 的 `runtime/`，不进入参考原件目录。


`result_distributions.py` 是12套文献流程共用的结果图表合同。`literature_results.finish` 在新任务完成前保存 `rna-distribution.json`，API 对旧任务从自身已存产物派生并按输入签名缓存；表格损坏、候选与计数不匹配、缺少样本文件均显式返回 unavailable，真实零信号为 empty。每个被选择的文库仅计一次，保留原生权重和单位；类别沿用 Web 候选表，重复比较不重复加权。Cell21 保留原生重复交集，从源 site/cohort/condition 取计数；投射／注释多重性按类型集合去重，多个类型均分同一源权重。EV 直接用 count-conserving gene-count matrix，免去参考回查。其余流程按原生 feature ID 连接，Cell24 以精确序列连接且保持 Genome 排除。仅使用本任务的候选、样本计数及 cohort 表，无需额外 prepared／内部注释。导出包含每个输入表 SHA-256、逐样本 native/selected total、单位和范围；缓存签名不放入公开 API。


`result_annotations.py` 在完成文献流程时保存 `candidate-annotations.json`，并为旧任务按选定参考派生缓存；注释文件中的 Cell24 候选仍是精确序列单位，长度为候选片段长度。`rna-candidates` 将 Cell24 的片段按代表 RNA 汇总，展示全长 RNA 长度和准确来源坐标；`rna-detail` 的 RNA information 与序列使用同一代表 RNA，Screening evidence 单独列出片段。Cell21 沿用其原生投影。EV 的 BED8 链位于第七列，按原生 feature-to-gene 规则连接，不能套用 BED6 或以 author 当 RNA biotype。

RT-stop 详情弹窗按候选和 Group 请求 `/api/jobs/<id>/evidence?view=site`。Cell21 从任务保存的源位点表解析比对分支、原始链和位置，并按提交设计从本组文库的 `counts.tsv` 读取相同 MAPQ 设置下的观测值。条件汇总使用重复交集后的已保存 reads 和 RPM。完整计数表中未检出的位点显示为 0，缺失文库计数留空。历史位点任务读取既有逐文库证据，按实际可用字段显示。

统一版 Quick demo 跟随服务器显式启用的模板。启动时核对 12 个示例的模板、参考和已保存定量产物，匹配的结果直接复用。更新时从已验收的中间产物构建新一代结果，核验后更新公开示例指针。旧的永久结果根据发布记录验证候选和注释文件，再按当前公共字段读取，保留原有坐标和长度。普通任务需要重建注释时读取提交时绑定的参考来源。`candidates.tsv` 与候选表、RNA 详情和注释 JSON 共用基因组位置、RNA 参考坐标及长度口径。

Cell24 的来源 sidecar 由 `reference_contracts.cell24_metadata` 生成，位置标注自身组装、flank 范围和 genomic／rna_reference 类型。`optional_roles` 允许旧三 FASTA 包，同时新 Prepared manifest 声明的 sidecar 仍须上传；builder 不把 metadata 当序列或索引。注释失败与参考未提供某字段分别标记，缓存跟踪设计与来源文件状态，下载移除内部路径签名。

Cell24 uses `cell24_annotations.py` in both task-local template binding and Web annotations: exact sequences retain one representative record, ncRNA before genome, then manifest sample and alignment order. The saved `cohort/small-rna-annotations.tsv` is authoritative for existing results. The Candidates table groups passing fragments by that representative RNA; RNA information shows its full-length annotation and Screening evidence retains the exact fragment sequence, alignment interval and sample counts. Metadata may retain multiple occurrences of the selected RNA. RefSeq-only 45S uses its standard accession as the single display ID. Sequence counts, candidate statistics and Genome exclusion remain independent of this display rule.

`result_annotations` v9 separates one representative ID/name from aliases and source occurrence records. `reference_coordinates.py` adds a typed, exact-version `rna_coordinates` sidecar to AMOUR/SCOOPS/SPCgRNA/TnORNA prepared contracts; uploaded analysis reads only its own bundle. Verified genomic, RNA-reference and unverified source-sequence positions stay distinct. Pinned supplemental annotation sources are declared in `annotation-supplements.json`; workers never download them. See [12流程比对注释(1).md](<../../../docs/12流程比对注释(1).md>).


Direct source annotation uses `result_annotations` v9. Exact-version mature-miRNA GFF and verified precursor offsets come from `mirbase_coordinates`; `rfam_coordinates` interprets literal accession/start-end using reviewed direct source molecule types. No per-sequence genome alignment or Cell24 exact-block projection is used or distributed. Unresolved records retain specific `location_reason` and source notes; uploads read only their own sidecar. See [12流程比对注释](<../../../docs/12流程比对注释(1).md>).

Reference preparation now audits the complete selected library with `reference_integrity.py`, independently of candidates or sample hits. The same audit runs on extracted uploads before building any index. It checks exact FASTA/metadata identities, lengths, declared sequence hashes, coordinate types and complete mapping coverage; legitimate missing genomic annotations have per-record reasons. Reports are cached under `runtime/reference-annotations/<pipeline>/<species>/library-integrity.json`; uploaded reports stay inside `reference/built/`. Download manifests carry the annotation summary and source checksums, which uploads verify again.

Cell24 uploads declaring `reference_snapshot=unified-2026-11-07-v1` require ncRNA FASTA, adapter FASTA, genome FASTA, `ncrna_metadata` and matching GTF. The upload builder retains those sources and the snapshot in its local resolver, builds native Bowtie/Bowtie2 indexes and creates the genome FAI. Integrity audit v5 checks both-way FASTA/metadata coverage, complete unique ranks, required sequence SHA-256 and self-consistent full-sequence representative aliases; concrete non-genomic reasons are retained. In historical metadata, `sequence_sha256` describes the original RNA before flanks, so `reference_sha256` remains the checksum of its actual alignment target. Historical three-FASTA uploads remain supported. This upload compatibility change does not select unified templates, replace production references or refresh demo results.

rPAL uploads in that unified snapshot require `rna_metadata`, `rna_coordinates` and `rna_catalog` for every species in addition to transcript FASTA and family CSV. Native long-rRNA metadata is staged adjacent to the family table, including for human; all three annotation assets stay in the task-local resolver. Unified VEGF uploads require transcript FASTA, native metadata, coordinates and catalog. Audit v5 binds complete metadata/catalog coverage, sequence SHA/length and genomic status; `rnacentral`, mature and precursor source roles map by exact target ID within these single-transcript libraries. Result annotations v9 retain direct precursor coordinates for rPAL/VEGF and use metadata names with separate catalog aliases. miRDeep mature/precursor namespaces remain separate. Declared file checksums are verified before index construction. Historical contracts retain their previous roles. Production reference selection remains unchanged until the separate migration acceptance gates pass.

`reference_coordinates.py` distributes sequence-bound coordinates for every transcript, BLAST source, mature miRNA and precursor, including explicit unresolved records. The `reference_role` column prevents mature/precursor name collisions; `result_annotations` v10 reads the mature reference for miRDeep results. `rfam_coordinates.py` uses the complete official Rfam 14.0 source catalog during preparation, with independently reviewed corrections retained separately. `rnacentral_coordinates.py` joins each selected rPAL RNAcentral 28.0 ID to its own provenance-declared same-release BED12; original reference sequences and BED spliced lengths are checked before accepting coordinates. No sequence-to-genome alignment is performed. New Cell21 bundles include `reference_catalog.tsv`, with every RNAcentral source sequence's hash and projection eligibility/reason, and new Cell24 metadata includes each ncRNA sequence hash. Analysis workers never fetch source annotations or fall back from uploads to server reference files.

Unified EV source uploads use genome FASTA, native BED8 features and feature metadata; human also requires the same-release gene assignment map and GTF. Historical contracts remain separate. `reference_ev.py` audits the complete feature library, genome bounds and the native three-class, same-strand, maximum-overlap gene assignments, including unused features and stable reverse-scan ties. The builder publishes only task-local source assets and does not run the old assembly-report adapter for new direct-coordinate packages. Result annotations v9 join `gene:` candidates to GTF identities, full gene loci and merged exonic lengths; native candidate keys, counts and statistics are unchanged. The completed four-library Prepared run verifies all 626 candidates, including 300 gene candidates; full source-only Upload parity is a separate gate. See the adjacent Pipeline unified workspace's `docs/ev-source-upload-2026-11-07.md`.


统一参考上传：`reference_contracts.py` 按快照选择 Cell21 完整9／14个来源角色；公共 `reference_builders.py` 在建立通用输出目录前委托 `unified_cell21_uploads.py`，使用显式native Bowtie2 2.4.4 builder，保留完整RNA／别名／直接投影。`reference_integrity.py` 的完整Cell21审核仅在临时目录构建FAI，不修改Prepared源；不读取旧projection库。EV `source-sequences-v3` 要求完整 `rna_fasta`，`reference_ev.py` 对整库feature ID、长度、SHA双向校验，builder保留该资产供序列／结构接口使用。历史快照合同保留，生产参考选择尚未切换。

Cell21 统一来源注释以 native ID／annotation_locus 精确连接任务 metadata 和完整 RNA FASTA，验证序列 SHA／长度与外显子块总和，输出 `Full spliced RNA sequence`。同一身份多 occurrence 不产生不同序列长度；历史无全长来源合同保留 interval 口径。缺必需来源、错 occurrence 或序列冲突拒绝，不回退 Prepared。v10缓存固定实际来源；真实652,546候选行、10,056坐标实体、3,354 RNA身份验收见 `docs/cell21-rna-length-2026-11-08.md`。


`task_reference_sources.py`为带web_source_binding的新任务加载经SHA校验的任务内来源消费者。worker校验全部来源与上传ZIP／固定Prepared origin，保留提交配置，并按准确sources生成RNA及Cell21 site注释；无标记历史任务保留兼容分支。结果缓存已有不可搬移的显式统一代次入口；默认API调用、线上registry和永久demo仍待整体切换。相邻Pipeline统一工程 `docs/job-source-runtime-2026-11-08.md`及`docs/demo-generation-publication-2026-11-08.md`记录范围与验收。

绑定任务的上传解包由 `BoundSources.stage_upload` 调用该任务保存的 runtime，调用前再次核验全部运行时代码 SHA。缺少该方法的固定快照明确报错，不回退到全局设置或旧 Prepared reference；未绑定的历史任务继续使用原 `reference_uploads.stage_bundle`。解包只接收 manifest 中的源文件，验证完成后才进入既有完整注释审核和 workflow-specific 索引构建。相邻统一工程 `test-unified-upload-staging.py` 使用小型字节 fixture 覆盖十二流程的完整角色表、七物种及 Others 和归档／重试安全边界；真实 FASTQ 与生产统一默认切换保持独立验收范围。


## Species-specific RNA modification observations

`rna_modifications.py` loads the checksummed runtime catalog and resolves observations only by species and complete normalized RNA sequence. `rna-detail` attaches the bundle to each resolved sequence and exports the same bundle with `download=modifications`. A catalog error yields an unavailable modification bundle while preserving the RNA result. Each observation asserts source-reported presence; condition labels remain provenance metadata, not quantitative measurements. Source coordinates and provenance remain attached to their source records. See [data contract](../../../docs/tool-other-mods/specifications/webserver-data-contract.md).


## Standalone Motif analysis

`motif_api.py` registers `/api/tools/motif`: installed species, cached examples, multipart submissions, private status and result archives, plus selected-motif sequence-context profiles for FIMO and STREME. FIMO context comes from positive `fimo.tsv` matches; STREME context uses the positive sequence IDs in STREME's own `sites.tsv`, preserving its reported background model, threshold and strand behavior. `motif_analysis.py` validates FASTA/site identities, extracts oriented windows, clusters each group and runs real AME/FIMO/STREME with saved parameters and input hashes. `motif_worker.py` serializes heavy jobs outside the request process. Runtime resources and private jobs are under `runtime/motif-resources/` and `runtime/motif-jobs/`; no uploaded genome or identification reference is inferred. See [input and output contract](../../../docs/motif-tool-2026-11-21.md).


database_links.py 为单 RNA 详情追加数据库记录链接。优先标准 accession，其次任务自身精确匹配的来源行和经名称／序列双核对的 miRBase accession；绑定任务使用已校验的 task_reference_sources.consumer().annotations()，历史任务保留既有来源入口。链接区分 RNA、基因、来源序列和 Rfam 家族，未知或冲突映射保留纯文本，不改科学结果、不发运行时网络请求。规则与84组合检查见 ../../../docs/rna-database-link-strategy.md。

rna-candidates 的 table 视图支持 include_links=false，先返回当前页的候选数据。links 视图按相同筛选和分页参数返回逐 RNA 的数据库链接。链接解析与详情共享来源规则，使用文件版本复用已校验摘要和匹配的来源记录。源文件替换或修改后重新校验。

`secondary_analysis.py`, `secondary_api.py` and `secondary_worker.py` implement bounded RNAfold/RNAforester/RNAdistance comparisons with exact saved-target resolution, expiring capability jobs and downloadable artifacts. The manager cleans `runtime/secondary-jobs/` hourly. See [Secondary structure](../../../docs/secondary-structure-tool.md).


## Concise reference inputs

`compact_references.py` exports concise v4 tables for both reference releases and expands uploaded sources into the existing native contracts before task binding. `source_provenance.json` is optional; users supply biological identities, classification and direct coordinates. Surface/MERR retain their already minimal v3 sources. See `docs/concise-reference-inputs.md` at the project root.

## Single ZIP source references

`source_zip.py` accepts the twelve-workflow/seven-species original-source ZIP with simple role names. Upload checks filenames and container safety; worker compilation uses the existing minimal scientific source contract and cleans extracted temporary sources on success or failure. Invalid uploads are removed from the session and disk immediately. See [reference ZIP upload](../../../docs/reference-zip-upload.md).

Reference ZIP requirement descriptions state each file's use without inline example filenames. The separate example link opens the matching Download section.

## Combined Rfam family sources

`rfam_sources.py` streams existing family gzip files as a seekable `Rfam.fa.gz` and restores exact member bytes in worker temporary directories. It retains gzip filenames for family assignment and the unchanged scientific source compiler. Public download rows and new source ZIP requirements expose one combined file with family descriptions; historical ZIP v1 remains readable. See [contract](../../../docs/rfam-combined-reference.md).

## Combined RNAcentral annotations

`rnacentral_sources.py` combines rPAL response pages into one RNAcentral.json.gz, preserving complete records. Request-local temporary files support resumable downloads without persistent database copies. ZIP v3 expands one JSON for the unchanged compiler; v1/v2 remain readable. See [contract](../../../docs/rnacentral-combined-reference.md).

`source_archive.py` provides seekable upload-ready ZIPs over existing source files, using the current `source_zip` requirements. Only checksum metadata persists; the download controller exposes `upload_bundle` and `/reference.zip`. See [contract](../../../docs/upload-ready-reference-zips.md).

## Multi-group samples and public results

`sample_schema.py` is the executable contract for all twelve workflows. It defines the workflow-specific Sample, Group, Condition and Replicate fields, validates strict FASTQ filenames, rechecks parsed identifiers against manually editable sample metadata, and requires each imported group to contain every source-defined condition. N-SPCgRNA and O-TnORNA expose one fixed capture Condition (`N-glycoRNA` or `O-glycoRNA`); tissue or cohort identity is represented by Group. Technical runs and paired reads stay inside one biological library; library counts may differ between conditions.

Analyze starts each new workflow with one blank editable library row. Loading an example replaces it with that example's libraries. The first parsed FASTQ fills the blank row, later biological libraries add rows, and technical runs or mate reads attach to the same row. Restored drafts prune blank extra rows and keep one empty row when the draft is empty. Blank rows never enter Review, submission counts or comparison plans.

`group_runtime.py` runs each Group as an independent native model under `analysis/groups/<safe-group-id>/`. Native counts, normalization, comparisons and statistics do not cross groups. Public candidate rows are keyed by `(Group, candidate)`; evidence is accepted only when its sample and run belong to the current Group. The native result view and archive retain group context without exposing task paths or internal fingerprints.

`replicate_runtime.py`, `replicate_bindings.py` and the task-local R adapters execute the comparison plan. Cell24 uses 1-versus-1 Fisher or replicated edgeR quasi-likelihood. rPAL RNA analysis selects complete `Input/IP/Control` replicate sets while every library remains in the count matrix; its site analysis selects complete `Input/IP` pairs. Surface, MERR, ONT, EV and VEGF retain their native models and return descriptive normalized effects when the model cannot estimate biological variation. SCOOPS binds one transcript count matrix for all task samples. The shared result converter fits median-of-ratios factors on that matrix and selects csRNA by comparing SCOOPS with Input within each Group. The full transcriptome contributes before RNA type selection. Quick demos reuse the sealed count matrix. The result archive includes group contrasts, membership and factors under `cohort/csrna/`.

`result_sections.py` supplies the Results sections and `/download/samples.tsv`. `result_alignment.py` builds the Alignment section and `alignment.tsv` from per-library native counts. Analyze uses `comparison_plan` in Review to show the groups, conditions, included samples, library counts, method and status. The `result-sections` API retains its `comparisons` field for existing clients. The Results API and `samples.tsv` publish `replicate_number`, the sample row number within each Group and Condition in saved order. AMOUR shows Sample, Group and Replicate. The other workflows also show Condition when available. Analyze and native pipelines use `replicate_id` for submitted biological replicate labels and pairing. Run, species, assay, cohort, library structure, paths, hashes, source records and template roles remain internal. An optional analysis name remains blank when the user leaves it blank, and non-example templates expose no author samples.

The complete sample and replicate contract is documented in [`../../../docs/replicate-sample-design-2026-12-04.md`](../../../docs/replicate-sample-design-2026-12-04.md).


## Fold-change reporting

New task copies use `effect_size.py` for direct ratios. Positive abundances are compared on the log₂ scale. A positive comparison value over zero yields `unbounded_increase`, zero over a positive baseline yields `unbounded_decrease`, and zero over zero yields `undefined`. These cases carry a blank numeric log₂FC and a `fold_change_status` in the evidence projection. Missing inputs and invalid model effects are unavailable. Known zero states in saved evidence are recovered from the same comparison operands when available. Statistical models, adopted pseudocounts and each workflow's candidate gates retain their own definitions. RNA detail, evidence API, `evidence.tsv` and the Results guidance in Help share the reporting contract.


## Alignment counts

`result_alignment.py` builds the per-library rows in submission order. The API field `alignment` and `alignment.tsv` share the same projection. Processed is the input to the named stage. Matched counts each input unit once at that stage. Match rate is the percentage matched, calculated only when both counts use the same unit and denominator. Independent branches can process the same reads. Zero records a measured zero. A blank count indicates that the saved artifacts do not establish the value.

Cell21 uses sequence records from its cascade. Cell24 restores original read multiplicities at each transition. Surface uses genome alignment counts from STAR. MERR reconciles annotation accounting with retained read pairs, and EV separates mapping from feature assignment. ONT reports transcriptome and genome branches independently. SCOOPS and AMOUR use pseudoalignment counts for the actual paired or single read layout. N-SPCgRNA and O-TnORNA use complete input weights and count each matched query once per branch. rPAL and VEGF report read matching before retaining UMI groups or deduplicated molecules.

The worker writes `analysis/result/alignment-summary.json` after result conversion. `scripts/backfill-alignment.py --demos [JOB_ID ...]` prepares summaries from bound, saved artifacts in the runtime alignment cache. Legacy QC endpoints retain their response shapes and return approved counters. Compare designs and input validation use the existing sample metadata and FASTQ layout.

## Public result identifiers (2026-12-05)

Candidate annotation version 16 resolves Cell24 generated span references through the selected metadata source_id and canonical RNA name. Across all workflows, compiler-only FASTA markers and type/span wrappers are removed from public RNA IDs, names and reference coordinates while native candidate keys remain available for joins. Older Cell24 bundles that retain an RNAcentral or RefSeq accession in the representative name use it as the public RNA ID. EV RNAcentral locus keys project their embedded URS accession. miRBase accessions link directly; source-confirmed miRNA names without an accession link to their exact-name search. Candidate downloads use public aliases and native result files remain unchanged. Tests cover all 12 workflows and 7 supported species, including candidate, evidence, annotation and archive projections.

### Analysis email delivery

The Web service reads terminal outcomes from MongoDB and sends a notification for each subscribed analysis. The email identifies the job and its submission time. The same delivery path handles normal completion, workflow errors and scheduler-detected worker exits. Explicit temporary SMTP rejections are retried up to three total attempts. When a restart or connection failure leaves acceptance uncertain, the notification record reports that uncertainty. The analysis outcome is saved independently.

### Worker startup and rPAL dependencies

An Analyze worker reuses its queue connection and claims its task before analysis starts. Transient MongoDB connection failures retry with bounded delays. If the connection remains unavailable, the scheduler can dispatch the queued task again after a cooldown. The workflow log records connection retries and systemd exit details. An interrupted worker that has already started analysis follows the normal failure path.

The native rPAL site identification stage uses the cpup executable registered in the adjacent GlycoRNA_pipeline software manifest. Before loading or building references and validating FASTQ, the worker checks the registered executable digest and probes its output header. Tasks with their own runtime root get an atomic local copy. Workflow logs record the source path, task path and SHA-256.

Frozen example results use the same Group contract as uploaded analyses. `result_groups.py` reconstructs comparisons from saved samples, maps only source-backed native labels to submitted groups, and projects evidence consistently to Results and downloads. Per-group candidate counts deduplicate within each Group; the overall candidate list can deduplicate across Groups while retaining group-specific evidence. Comparison thresholds and denominators use the selected Group's actual libraries.

### Candidate groups and RNA screening evidence

`rna-candidates` lists the submitted groups for current workflows, including single-group jobs. For Site-level tasks, group values count distinct genomic RT-stop sites linked to the RNA. For RNA-level tasks, a group value is 1 when a saved candidate call exists in that group or 0 otherwise. The `group` filter selects rows while retaining all group columns. The Site-level detail selector starts on the group with the most distinct sites and drives the table, track and structure markers.

`rna-detail` exposes `screening` for RNA-level workflows. Surface, MERR, ONT and EV project the saved comparison's log₂FC, P-value and FDR. Cell24 uses the saved model log₂FC when available and the log₂ of the RPM ratio for the read-level comparison. An infinite ratio is represented by `Infinity`. rPAL and VEGF present each comparison against Input and the adjusted comparison against Control. rPAL uses the libraries in complete matched sets. SCOOPS reports the group-local log₂FC after shared normalization. The public count unit follows the native quantification. The adapter reads exact-sequence counts for Cell24, the count matrix used by VEGF, EV's aggregated feature counts and the other workflows' saved sample counts. An observed zero remains zero, while a missing observation remains null.

N-SPCgRNA and O-TnORNA show category-assigned counts. AMOUR shows per-library TPM from the saved TPM matrix. All three show the effective threshold and each group's saved candidate call. A group passes when at least one of its libraries exceeds the workflow threshold. New jobs and published examples use the same result projection and sample design. The existing `sample_evidence` response and scientific result files retain their original contracts.

### Probability reporting

Results reports P-values and FDR below `2.2e-16` as `< 2.2e-16`. The reporting floor applies to RNA details and RT-stop evidence, independent of each workflow's analysis thresholds. A zero denominator in the Cell24 RPM ratio is shown with the baseline condition and its observed zero count.

New statistical runs preserve small probabilities through tail calculation and Benjamini–Hochberg adjustment using log probabilities. The task-local Python and R adapters retain the native Fisher, binomial, edgeR, DESeq2, limma and empirical-null models and each model's tested family. The result files can write small probabilities as scientific-notation decimals. Frozen reports keep their saved values and use the common display convention.

### Cell21 RT-stop site statistics

Cell21 uses each submitted sample row as one replicate within its Group and Condition. The worker tests all observed source sites from pre-intersection integer RT-stop counts. Within each group, edgeR fits Enriched versus Input independently for repeat, tRNA and each genome strand where the replicated design supports a quasi-likelihood fit. Each stratum uses total source RT-stop counts as sequencing depth. A stratum with zero RT-stop depth in a sample uses the saved number of sequence records entering alignment, or the complete source RT-stop depth when historical alignment counts are unavailable. When a replicate-based estimate is unavailable, a two-sided exact rate test conditions on the total RT-stop count at the site and uses the relative library depths of Input and Enriched to calculate the null binomial probability. This test measures read-level evidence. Missing counts or no usable exposure on one side produce an explicit task error.

Benjamini–Hochberg correction uses the full observed source-site set in each group. Coordinates and RNA occurrences projected from a source site share the same P-value and FDR. The original intersection-based log₂FC continues to determine candidates. The API and evidence TSV use the published statistics and include the test method and depth basis. An existing task can be backfilled from its own saved counts while retaining its original files.


Analyze 的测序文件要求通过 `sample_schema.sequencing` 声明。新任务在上传、Review 和提交时校验文件端别，双端按技术 Run 匹配并按 R1 顺序写出 R2。示例的文件名和端别来自冻结的样本清单，De novo 仍从该任务绑定的 FASTQ 开始。历史 Results 继续读取保存的样本和分析产物。
