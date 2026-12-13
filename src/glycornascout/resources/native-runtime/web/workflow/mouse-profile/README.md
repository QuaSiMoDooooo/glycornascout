# 小鼠 RNA 富集服务配置

`Snakefile`、`workflow/scripts/` 来自 `GlycoRNA_pipeline/test/replication_26_09_24/archived/mouse/`。保留 ncRNA→genome 比对、合并位点计数、按任务比较分别计算 Fisher/BH 后按 RNA 身份汇总的规则。服务副本移除了归档默认 `configfile`，以便由 API 注入每个任务的 `config.yaml`；`statistics_core.py` 的摘要可记录任务本地统计配置的绝对路径。源归档、参考 FASTA 和 Bowtie2 索引保持只读。

任务参数的 `fastq` 顺序、`sample_prefix`、`statistics.config` 和绝对 `output_dir` 由 `glycoserver.workflow.make_mouse_config` 生成；最短长度、两级 Bowtie2 白名单参数与统计阈值也来自已校验的任务参数。统计配置中的样本与比较来自任务设计，不再限定九样本、六比较。`validation.enabled` 为 false，仅关闭与固定历史样本表的比较；默认值仍对应归档规则。生成结果和日志写入 `runtime/jobs/<job_id>/analysis/mouse/`，不进入 Git。候选为 RNA 身份，不是修饰位点。
