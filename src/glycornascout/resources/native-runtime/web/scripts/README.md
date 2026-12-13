# 本地运行脚本

`validate_reference_downloads.py --output <new-receipt.json>` 通过真实 Flask 路由检查统一与论文版本的全部流程／物种、manifest SHA、完整源角色及逐文件 Range；统一 ZIP 核对前16字节与构建 checksum，论文 ZIP 用 HEAD 核对下载入口，完整小型 ZIP 的字节合同由回归测试覆盖。加 `--base-url http://127.0.0.1:1327` 检查重启后的实际服务。收据说明此范围不替代完整 ZIP 字节 SHA 或 FASTQ 科学运行验收，实施文件变化使本次收据失效。

`run_local.sh` 使用现有 `glycorna` Conda 环境启动 Flask；在默认本机 MongoDB 未运行时启动独立的 `127.0.0.1:27026` 实例。服务默认监听 `127.0.0.1:1327`，任务输出位于 `../runtime/`。运行前先按 `../README.md` 构建前端。本目录只存放项目维护的运行脚本，不保存进程日志、数据库文件或凭证。

`start-configured-server.py` 是上述脚本的最后一个启动入口。它读取非执行型 JSON `../workflow/active-unified-reference.json`；文件未配置时维持当前入口。正式选择固定统一工程、registry 与 complete 收据的 SHA-256，核对12套完整原生示例、84份来源 manifest、12份分发模板和规范 demo ID后启动 Flask。显式 `GLYCO_WORKFLOW_SELECTION` 可指定另一绝对文件路径；与已有统一环境变量冲突、文件缺失、校验和变化或部分范围均拒绝启动，不回退历史参考。`--check`只读校验，不启动数据库、Web或写运行文件；实际启动原子写入 `../runtime/startup-selection.json` 后保留进程PID执行 `manage.py`。配置格式及正式切换门槛见 `../../../docs/startup-selection-2026-11-08.md`。

MongoDB 启动探测保留15秒服务选择窗口。探测失败但27026仍有监听时，明确报错并保留现有进程，不向同一数据目录启动重复实例；自定义 Mongo URI 不自动创建本机数据库。`tests/test_run_local.py` 用独立假可执行文件验证四种启动分支，不启动真实数据库。

启动脚本为服务及其子进程设置`SALMON_NO_VERSION_CHECK=1`，关闭Salmon启动时与科学计算无关的版本更新探测。软件、随机种子、定量线程和方法参数保持原值。独立pipeline的`validate-salmon-offline.py`已用当前ONT实际二进制、280条小型alignment验证定量表字节一致及零网络尝试；完整FASTQ／上传等价仍由各运行收据验收。使用其它启动方式时也需显式设置该环境变量。

`TZ`未设置或为空时默认使用本机`Asia/Shanghai`，已有非空值保留，避免R`sessionInfo()`通过`Sys.timezone()`调用`timedatectl`并连接系统D-Bus。十二项启动分支回归分别覆盖未设置、空值和显式UTC。独立pipeline的`validate-r-timezone-offline.py`使用同一ONT原生脚本与完整十二库计数，在两次均物理阻断通信的条件下验证56份统计／会话信息文件字节一致；显式时区后没有网络／D-Bus连接，两个已被物理拒绝的本机NSS探测单独保留。没有放宽上传trace审计。

`build_reference_structures.py` 为七物种两条路线生成预置线性 RNA 结构；默认同时处理 catalog 和可用的 archive 参考，逐批写入 `../runtime/structures/` 并同步 MongoDB。`build-all-structures.sh` 按物种顺序运行全部参考；默认分别使用 8 个独立 R2DT 工作进程和 8 个隔离的 RNAfold 进程处理各批序列，可用 `GLYCO_R2DT_WORKERS`、`GLYCO_FOLD_WORKERS` 在 1–16 范围内调整。R2DT 子批总长度超过 16,000 nt 时先拆分，减少长 rRNA 与其他序列同批反复超时。circRNA 不进入 R2DT 或 RNAfold；索引及 MongoDB 记录未建模原因。位点路线的预置 lncRNA 同样记录 `not_applicable` 与原因，RNA 路线的 lncRNA 继续建模；两种未建模记录采用独立数据库键，避免覆盖同序列可建模 RNA。含 IUPAC 模糊碱基的参考保留原序列并记录无法建模的符号，不中断该物种的后续 RNA；精确匹配的已有结构仍可采用。可用 `--species fruit-fly --route rna --reference-source catalog --limit 10 --no-mongo` 先做本地小规模验证，再移除 `--limit` 与 `--no-mongo` 执行正式构建。已有 RNAcentral／Rfam 结构导入文件通过 `--existing-tsv` 指定，四列为 `sequence`、`dot_bracket`、`source`、`accession`；序列必须与参考完全一致，登录号不能为空，同一序列的结构或来源记录冲突时停止导入并报告行号。重复执行会复用已核验的产物，新导入的精确匹配结构优先于旧 RNAfold 缓存。R2DT 批次出错时构建器逐级缩小批量；单条失败会保留明确的失败来源。R2DT 未报告模板时使用 RNAfold；报告模板却未提供有效 FASTA/JSON 时记录 R2DT 错误，不将其误记为无模板回退。筛查版本变化会让先前的 RNAfold 回退缓存重新接受 R2DT 检查。`r2dt_local.sh` 使用 `bin/software-manifest.tsv` 记录的本地 R2DT 镜像和 PRoot，可在不向外部 API 上传序列的条件下运行模板模型。

单条全长 R2DT 输入上限为 16,000 nt，RNAfold 上限为 10,000 nt。无精确已有结构或有效缓存的超长参考在索引及 MongoDB 中记录 `unavailable` 和实际长度；构建器继续处理同一参考包的后续 RNA。深度审计复核超长索引状态，避免旧版超时记录继续被当作可建模条目。自定义参考的按需结构接口在请求时校验长度。

10,001–16,000 nt 的预置 RNA 若没有有效 R2DT 模板，RNAfold 的长度限制记录为 `unavailable`，包含回退原因和筛查版本。真正的 R2DT 产物校验或 RNAfold 执行失败记录为 `failed`；深度审计将所有未解决的 `failed` 状态列为错误，不能以有错误文本作为通过条件。

深度审计也用源参考序列复核 `unavailable` 的原因：IUPAC 模糊碱基和超过 R2DT 上限的条目须与逐参考索引一致；较短 RNA 的 RNAfold 长度限制须对应 10,001–16,000 nt、已完成的 R2DT 筛查及数据库中的序列哈希和方法来源。

构建完成后运行 `python scripts/audit_reference_structures.py --deep --verify-reference-sequences`，逐一核对七物种 catalog 与适用归档参考的 16 个索引。`audit-after-build.sh` 等待串行全物种任务及拟南芥、人类、大鼠、果蝇、酵母独立构建任务全部退出后，用当前代码复查和续建全部参考，再自动运行同一深度审计；`--status` 显示正在等待的进程，最后一轮构建结果写入 `../runtime/build-final-structures.log`。内置 Rfam seed 若对同一精确序列给出冲突结构或不同登录号，该序列改由 R2DT 模板检查，旧的歧义 Rfam 缓存会在最后一轮重建。审计重新提取参考 RNA，逐条比较 ID、类型、区间及序列哈希；同时检查索引条数、未建模原因、MongoDB 状态和来源方法，对无歧义 Rfam 精确核对当前登录号和 dot-bracket；若精确匹配被记录为建模失败，也报告来源优先级错误。审计重新验证每个已完成结构的序列、dot-bracket、逐核苷酸坐标及碱基配对与布局 JSON 完全一致。缺少索引或发现不一致时返回非零退出码；输出为逐索引 JSON，最多保留每个索引前 20 条错误示例。

需要在多个 CPU 上并行复核时，可给同一命令加入 `--index <species>-<route>-<source>.tsv`，让每个进程只审计指定的完整索引。该参数只接受七物种目录中的 16 个正式索引文件名；每份审计仍执行源参考、MongoDB 和逐核苷酸 JSON 的全部检查。并行进程各写独立报告，汇总前检查 16 份报告均存在、索引名唯一且 `error_count=0`。

`../validation/browser_structure_on_demand.py` 使用模拟完成任务检查自定义参考的单 RNA 结构按钮、排队和等待状态、完成后的交互图、来源文字及移动端布局。真实 R2DT 后端可用 `tests/test_structures.py` 的结构测试及单 RNA API 集成检查核对。

`build-all-structures.sh` 默认按既定顺序构建全部七个物种。需要单独续建某个物种时设置 `GLYCO_BUILD_SPECIES=<species>`，其中 `<species>` 为 `human`、`mouse`、`rat`、`zebrafish`、`fruit-fly`、`yeast` 或 `arabidopsis`；脚本会拒绝其他值。此选项仍对该物种的 RNA 与 site 路线及适用的 archive 参考执行完整构建。

`fold-single-rna.py` 是自定义参考单 RNA 的 RNAfold 工作进程入口，从标准输入读取一条序列，将 dot-bracket 和坐标 JSON 写入指定任务目录。Web API 负责启动和超时控制，并在 MongoDB 来源记录写入后才返回完成状态。预置参考的批量 RNAfold 继续由独立进程池执行。

导入文件中的 RNAcentral 精确结构优先于内置 Rfam seed；结构须包含至少一组碱基配对。内置 Rfam seed 的全点号共识投影不作为已有结构。导入的 Rfam 记录若与内置 seed 冲突，或对应 seed 中有歧义结构，构建会报错并给出序列 SHA-256，不静默覆盖。单次构建和审计可分别传入 `--existing-tsv`；全物种构建脚本和完成后审计监控器使用 `GLYCO_EXISTING_STRUCTURE_TSV` 传入同一份非空文件，避免构建与审计采用不同的已有结构目录。未设置该变量时使用内置 Rfam seed。

并发结构写入按 RNAcentral 已有结构、Rfam 已有结构、R2DT 模板、RNAfold 预测的顺序保留较高优先级结果。若当前 Rfam seed 对某个序列给出冲突配对或登录号，构建器先在文件锁内失效该序列的旧 Rfam 缓存，再重新检查 R2DT 模板及 RNAfold 回退；已保存的 RNAcentral 结构不会被这一步删除。

R2DT 的完整 FASTA／JSON 产物只有在同一模板的序列、核苷酸及标准碱基配对与 dot-bracket 均一致时才写入结构缓存；缺少完整布局时按下文的配对恢复规则处理。运行中生成的 SVG 属于 R2DT 临时目录，提取 dot-bracket 和布局坐标后随目录清理，正式参考缓存不保存 SVG。

R2DT 有时报告模板却只输出 RNA 的局部序列、在未覆盖的位置输出 `X`，或输出没有碱基配对的全点号结构。内部一致但未给出可用全长配对结构的产物进入 RNAfold 全长预测；Rfam 或 RiboVision 原始目录中可核对模板编号、RNA 标识及 Traveler 失败记录的局部／含 `X` FASTA，也作为无有效全长模板进入该回退。RiboVision 元数据已列出模板，但运行日志明确指出该 RNA 与同一模板的 `cmalign` 失败，且最终及原始模板结构文件均不存在时，同样进入回退。自定义参考的单 RNA 请求提示选择 RNAfold。既有无配对 R2DT 缓存会在读取时失效，旧版 RNAfold 回退缓存随筛查版本 5 重新检查。文件缺失、配对冲突或同长度序列错配仍作为 R2DT 错误。若回退序列超过 RNAfold 长度上限，数据库记录长度错误、回退原因及 R2DT 筛查版本。已完成的果蝇部分模型可用独立 R2DT 运行目录中的 FASTA 与 JSON 复核这一分支。

Rfam 模板匹配成功后，最终 FASTA 若包含与输入全长一致、合法且有配对的 dot-bracket，但缺少完整布局 JSON，则保留 R2DT 配对，并用 ViennaRNA `get_xy_coordinates` 计算交互图坐标。若最终 FASTA 不存在，只在 `output/rfam/<id>-<RF accession>.fasta` 留下原始配对时，还须从对应日志核实 Traveler 绘图失败或崩溃。两种情形都核对模板登录号、RNA 序列和配对结构；已有但冲突的完整布局 JSON 不进入恢复分支。结构文件记录 `template_pairing_verified=true`、`template_artifacts_matched=false` 和 `layout_source=ViennaRNA <version>`；原始配对仍归属 R2DT。

RiboVision 运行已生成与输入全长完全一致、含配对的最终 FASTA，但 `enrich_json.py` 明确报错、只留下 `.colored.json` 而没有 `.enriched.json` 时，也保留经核对的 R2DT dot-bracket，并用 ViennaRNA 生成显示坐标。该分支记录 RiboVision 模板登录号、`template_pairing_verified=true` 和 `layout_source=ViennaRNA <version>`；已有 `.enriched.json` 即使内容无效，也不通过此分支绕过配对与布局一致性检查。

同一 RiboVision 富集错误若只留下短于输入序列或含 `X` 占位符的最终 FASTA，则在核对模板元数据、RNA 标识、合法配对格式及 `.colored.json` 后认定没有可用的全长模板，进入 RNAfold 回退。缺少明确富集错误、存在 `.enriched.json`，或最终 FASTA 与输入等长但序列错配时，仍报出 R2DT 产物错误。拟南芥一条 2,349 nt rRNA 的 `SL_LSU_3D` 输出仅覆盖 2,161 nt 且含四个 `X`，真实产物回放验证该规则会生成 2,349 nt 的 RNAfold 结构。

CRW 模板若只在 `output/crw/` 留下短于输入或含 `X` 的原始 FASTA，且对应 Traveler 日志明确记录绘图失败，同时最终 FASTA／JSON 均未生成，也判为无可用全长模板，转入 RNAfold。拟南芥 343 nt rRNA 的 `d.5.e.B.vulgaris` 模板属于此类；真实产物回放产生 343 nt 全长 RNAfold 结构。缺少失败日志、存在最终产物或原始序列与输入等长时仍按 R2DT 错误处理。

`fetch-annotation-supplements.py` explicitly retrieves the checksum-pinned public annotation files declared in `../glycoserver/annotation-supplements.json`. It writes only project runtime, verifies SHA256 before atomic installation, and supports `--no-proxy`. Prepared bundle construction consumes these local files; uploaded/De novo analyses consume the distributed TSV and never download supplemental references.


`fetch-mirbase-coordinates.py` explicitly downloads checksum-pinned miRBase22.1 coordinate sources; workers perform no HTTP. The manifest is `glycoserver/mirbase-supplements.json`.
# Whole-library annotation preparation

`fetch-rfam-source-catalog.py --download` retrieves the checksum-pinned official Rfam 14.0 `rfamseq` schema and dump, then builds the complete offline accession/source-molecule catalog. `rfam-supplements.json` records release, source URLs and checksums. This explicit preparation command is separate from analysis: workers use only the typed annotation TSV distributed in their reference bundle. Native unversioned Rfam contig IDs are retained as upstream identifiers, without fabricating accession versions.


`prepare-motif-tool.py` explicitly freezes the existing local CISBP-RNA 2.00 primary table into 675 species-specific matrix libraries and packages the completed unified Cell21 window analysis as a download-ready example. The example includes STREME's reported `sites.tsv`, which drives sequence-context selection using the engine's actual motif hits. It writes ignored runtime resources, records source checksums and refuses to overwrite a catalog. Use `--output` to prepare another snapshot. It does not rerun MEME, download references or modify the exploratory analysis.


`index-rna-modifications.py` reads the sealed expanded release manifest and TSV, validates the table in one pass and writes an atomic byte-range index to `../runtime/rna-modifications/`. Detail requests read the corresponding byte range from the original table. Run the command again after replacing or relocating the release. Use `--manifest` and `--output-directory` for a separately installed catalog.


prepare-rna-database-links.py --mirbase-directory <frozen-mirbase-directory> --release 23.1 从同版 mature.fa／hairpin.fa 生成忽略 Git 的 resource/rna-database-links/ 显示字典，并更新可跟踪的版本／校验 manifest。迁移时必须重建并核对 manifest；不将来源 FASTA 或生成字典放入 Git。audit-rna-database-links.py --startup-selection runtime/startup-selection.json --output runtime/rna-source-link-validation/reference-audit.json 独立于候选扫描全部84套来源注释，按组合去重并报告链接覆盖与未解析样例；不表示逐条外网可用性测试。详见 ../../../docs/rna-database-link-strategy.md。


## Reference input checks

`audit-compact-examples.py --output <receipt.json>` compares concise/expanded distributed reference sources for all twelve workflows without FASTQ analysis or alignment-index construction.

`audit-reference-inputs.py --output <inventory.json> --check-downloads` checks all 84 current minimal original-source contracts and resolves every required official download without building ZIPs, copying databases, processing FASTQ or building mapping indexes. The inventory includes before/after upload counts, removed roles, descriptions and official acquisition URLs.

`prepare-method-reference-sources.py --source-stage <official-source-stage>` installs the four pinned human Cell21 virus/Dfam files as links under `runtime/method-reference-sources/`; `--check` verifies them without writes. It reads existing official downloads, creates no database copies and never substitutes Prepared RNA references.
