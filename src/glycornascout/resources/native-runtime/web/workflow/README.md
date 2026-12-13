# 服务工作流

`reference-downloads.json` 只选择 Download 页统一参考的冻结 registry，不选择任务执行模板或生产默认。路径相对于相邻统一工程根目录。正式入口启用后下载默认跟随正式 registry；需要单独检视时使用 `GLYCO_DOWNLOAD_UNIFIED_REGISTRY` 显式覆盖。旧论文版本始终由单独归档命名空间下载。

`Snakefile` 与 `general.py` 保留人类原型的通用输入适配和 RT-stop 处理。FASTQ、折叠 FASTA 与 BAM 的候选主键结合单碱基 RT-stop 区间和 RNA ID；重叠的 RNA 注释区间另存为 `annotation_locus`。归档 569 行表的首列属于 RNA 注释区间，因此示例比较使用 `annotation_locus`，不能解释为 RT-stop 坐标比较。人类计数表只呈现 feature 层描述性富集。

`mouse-profile/` 以小鼠归档计算核心为基础，读取每个 RNA 任务的样本与比较配置，复用归档只读参考资源并把全部输出写入任务运行目录。两条流程使用不同的候选层级；RNA 路线的映射位点表只供追溯，不作为用户的 RT-stop 候选。

非归档位点任务从所选物种的基因组索引运行单级 Bowtie2，`generic_site.py` 汇总 RT-stop 信号并与所选注释 BED 相交，生成同一 Web 结果合同的候选、证据、质控和信号表。参考清单是映射与汇总规则的显式输入，参考更新会触发重跑。非归档 RNA 任务保持 ncRNA→genome 两级比对，使用目录中对应索引；自定义参考在任务目录构建索引后运行。两条路线的归档默认组合继续使用原计算与参考。

每任务配置由后端验证后的 `analysis_parameters` 生成；人类路线接收质量、MAPQ、掩蔽、富集阈值及白名单 Bowtie2 参数。参考资源、RT-stop 坐标规则、重复交集规则和工作线程仍由服务管理。旧任务缺少参数字段时按原默认配置解释。
