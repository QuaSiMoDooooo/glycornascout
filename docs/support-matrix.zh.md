# 支持物种与数据源

## 核心物种

| 公开值 | 科学名 | 登记组装 |
| --- | --- | --- |
| `human` | Homo sapiens | GRCh38 |
| `mouse` | Mus musculus | GRCm39 |
| `rat` | Rattus norvegicus | GRCr8 |
| `zebrafish` | Danio rerio | GRCz11 |
| `fruit-fly` | Drosophila melanogaster | BDGP6 |
| `yeast` | Saccharomyces cerevisiae | R64 |
| `arabidopsis` | Arabidopsis thaliana | TAIR10 |

13 套公开流程对 7 个核心物种都具有经过测试的规划路径，共 91 个流程/物种计划组合。
其中 12 套原生文献模板保留冻结的 84 个核心组合，General Pipeline 提供其余 7 个组合。
package 将选定 assembly 和来源角色写入 `auto-build.yml`。计划成功不代表上游服务
以后始终可用；`--download` 和 `--build` 仍会校验每次响应和 checksum。

## 按流程划分的来源族

| 流程 | 路线 | 必需公开来源角色 |
| --- | --- | --- |
| GlycoRNA RT-stop mapping | site | `repeat_fasta`、`trna_fasta`、`genome`、`annotation`、`metadata`、`compatible_annotation`、`reference_loci` |
| Surface-FISHseq | RNA | `genome`、`gtf`、`adapter` |
| MERR HRP-seq | RNA | `genome`、`gtf` |
| SPCgRNA (N-glycoRNA) | RNA | `blast_fasta`、`blast_metadata`、`mature`、`hairpin`、`rna_coordinates` |
| WGA glycoRNA profiling | RNA | `adapters_fasta`、`ncrna_fasta`、`genome` |
| GalNAz-ONT glycoRNA profiling | RNA | `transcripts`、`genome`、`tx2gene` |
| rPAL-seq | RNA | `transcripts`、`transcript_family` |
| General Pipeline | RNA | `transcripts`、`transcript_family`、`rna_metadata`、`rna_coordinates`、`rna_catalog` |
| TnORNA (Tn-type O-glycoRNA) | RNA | `blast_fasta`、`blast_metadata`、`mature`、`hairpin`、`rna_coordinates` |
| SCOOPS-seq | RNA | `transcripts`、`tx2gene`、`tx2type`、`rna_coordinates` |
| AMOUR | RNA | `transcripts`、`tx2gene`、`tx2type`、`rna_coordinates` |
| Large-EV glycoRNA profiling | RNA | `genome`、`features`、`feature_map`、`assembly_report` |
| VEGF-A165 RNA capture | RNA | `transcripts`、`transcripts_metadata` |

每个生成的 Auto Build 计划都会记录准确的 source ID、文件名、格式、数据库
release、assembly、URL 与预期 checksum。先使用
`glycornascout reference --write-template` 检查计划，再通过 `--build` 绑定和执行。
rPAL 计划中的循环 RNAcentral metadata 页面使用托管在 Pages 上、带版本号的
不可变归档。package 会核对归档 SHA-256、大小、schema、物种、页数与记录数、
ID 唯一性以及每页 canonical checksum；冷启动在线构建不直接查询可变 EBI 页面。

## 非核心物种

以下流程已实现官方 Ensembl 规划：

| 流程 | Ensembl 来源集 |
| --- | --- |
| Surface-FISHseq | genome、GTF、随包 adapter |
| MERR HRP-seq | genome、GTF |
| AMOUR | genome、GTF、cDNA、ncRNA |
| SCOOPS-seq | genome、GTF、cDNA、ncRNA |
| GalNAz-ONT glycoRNA profiling | genome、GTF、cDNA、ncRNA |

计划记录 Ensembl species slug、科学名、assembly、assembly accession、release
和 taxonomy ID。编译直接使用记录的身份，不解析文件名推断。

其他流程请使用完整显式来源 YAML。
[参考数据自动构建](reference-auto-build.md)列出 prepared-role 要求与示例。

## 版本与缓存规则

- 计划绑定 source ID、role、provider、URL、文件名和格式。
- 不同 origin 的同名文件属于不同缓存条目。
- checksum 不一致会停止构建。
- 部分下载使用 `.part` 文件，不会发布为完整来源。
- 禁用网络的模式要求已保存计划和验证过的本地缓存。
- 原始来源、原生编译输出和公开流程 ZIP 在回执中具有独立身份。
