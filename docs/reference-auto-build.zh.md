# 参考数据自动构建

Auto-build 解析原始数据库来源，并在原生编译前记录每次下载。

`reference` 可为非核心物种准备参考包。`identify` 执行时，原生运行环境还必须接受自定义物种；当前 WebServer 注册表接受七个核心物种。遇到不受支持的物种时，软件会报告原因，不会替换为某个核心物种的参考。

## Prepared 参考

```yaml
reference:
  mode: prepared
```

使用 7 个已登记核心物种之一。package 读取 Web server 选定的冻结注册表。

## 自定义参考 ZIP

```yaml
reference:
  mode: custom
  bundle: /data/references/workflow-species-reference.zip
  assembly: GRCh38-custom
```

ZIP 必须符合选定流程的 source-only 合同。

## Auto-build

```yaml
reference:
  mode: auto-build
  auto_build:
    output_dir: /data/references/my-species
    spec_file: /data/references/my-species-sources.yml
    allow_network: true
    execute: true
```

## 来源计划

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /data/references/human-merr \
  --write-template auto-build.yml
```

该命令列出已知角色、URL、文件名和缺失原因。

对于已登记核心物种，可直接执行原生来源编译器：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /data/references/human-merr \
  --build
```

该命令下载声明的原始来源，并写入可供任务使用的 `native-reference.zip`。Rfam 家族角色按完整 accession 文件集规划。RNAcentral 页面查询在编译前展开到全部页面。下载角色映射和来源回执保留在 auto-build 输出目录。

rPAL-seq 的自动 RNAcentral 查询使用与 WebServer 一致的注释字段。全部页面通过记录唯一性、总条数和校验值核对后才供编译使用。设置 `allow_network: false` 可复用同一查询的已验证缓存。

## 仅支持 Ensembl 的非核心流程

以下流程可以自动解析非核心物种的科学名或 Ensembl species slug：

| 流程 | Ensembl 来源 | 编译后角色 |
| --- | --- | --- |
| Surface-FISHseq | genome、GTF | genome、annotation、adapter |
| MERR HRP-seq | genome、GTF | genome、annotation |
| AMOUR | genome、GTF、cDNA、ncRNA | transcripts、tx2gene、tx2type |
| SCOOPS-seq | genome、GTF、cDNA、ncRNA | transcripts、tx2gene、tx2type |
| GalNAz-ONT glycoRNA profiling | genome、GTF、cDNA、ncRNA | genome、transcripts、tx2gene |

解析器在计划中记录官方科学名、assembly、assembly accession、Ensembl release 和 taxonomy ID。编译直接使用这些元数据，不从 FTP 文件名推断。

```bash
glycornascout reference \
  --workflow "AMOUR" \
  --species "Canis lupus familiaris" \
  --out /data/references/dog-amour \
  --build
```

未知物种或缺少 Ensembl 来源时返回可操作的错误。GlycoRNA RT-stop mapping、rPAL-seq、Large-EV glycoRNA profiling 和 VEGF-A165 RNA capture 等跨数据库流程使用显式来源 YAML。

## 物种解析

解析器识别：

- 常用名；
- 科学名；
- `GRCh38`、`GRCm39`、`GRCz11`、`R64` 和 `TAIR10` 等核心 assembly 别名；
- YAML 中的显式提供程序链接。

自动解析无法确定物种或流程专用数据库文件时，构建停止，并在错误中列出物种或来源角色。生成的 YAML 会记录需要 URL 的未解析角色。

原生编译桥使用 7 个已登记核心物种的冻结来源合同。非核心 Surface-FISHseq、MERR HRP-seq、AMOUR、SCOOPS-seq 和 GalNAz-ONT glycoRNA profiling 任务使用 Ensembl-only 编译器。其他非核心流程需要显式来源规格和完整流程专用编译器。

## 显式来源 YAML

核心物种使用原始数据库来源时，显式 YAML 的组装版本必须与该物种的来源合同一致。分析默认采用参考 ZIP 的组装版本；如填写 `reference.assembly`，它用于检查一致性，不会覆盖 ZIP 的版本。

显式来源列表可在 `source__rfam-family-fastas` 角色使用合并的 `Rfam.fa.gz`，在 `source__rnacentral-metadata-pages` 角色使用合并的 `RNAcentral.json.gz`。合并文件与对应角色的拆分原件二选一。单个本地文件或 URL 可填写 `sha256`，初次获取和复用缓存时均会核对。

显式规格必须重复选定流程，并声明每个来源角色。Ensembl-only 构建必须包含科学身份字段：

```yaml
schema_version: 1
workflow: MERR HRP-seq
species: Canis lupus familiaris
assembly: ROS_Cfam_1.0
assembly_accession: GCA_014441545.1
release: 116
taxonomy_id: 9615
provider: Ensembl
sources:
  - source_id: genome
    role: source__genome
    name: Canis_lupus_familiaris.ROS_Cfam_1.0.dna.toplevel.fa.gz
    format: FASTA.GZ
    urls:
      - https://ftp.ensembl.org/pub/release-116/fasta/canis_lupus_familiaris/dna/Canis_lupus_familiaris.ROS_Cfam_1.0.dna.toplevel.fa.gz
  - source_id: gtf
    role: source__gtf
    name: Canis_lupus_familiaris.ROS_Cfam_1.0.116.gtf.gz
    format: GTF.GZ
    urls:
      - https://ftp.ensembl.org/pub/release-116/gtf/canis_lupus_familiaris/Canis_lupus_familiaris.ROS_Cfam_1.0.116.gtf.gz
```

`glycornascout reference --write-template` 保留已解析 URL、角色和元数据供复核。`--spec` 在下载前校验显式链接。可运行的核心与非核心示例位于 `examples/auto-build.yml` 和 `examples/auto-build-ensembl-non-core.yml`。

## Prepared-role 显式链接

跨数据库流程无法自动解析非核心物种时，通过 `provider: prepared-role` YAML 提供完整最终来源角色。该路径支持全部 12 套流程，并使用与 custom ZIP 相同的 source-only manifest 和原生索引构建器。

```yaml
schema_version: 1
workflow: rPAL-seq
species: Canis lupus familiaris
assembly: ROS_Cfam_1.0
provider: prepared-role
sources:
  - source_id: transcripts
    role: source__transcripts
    name: transcripts.fa.gz
    format: FASTA
    urls:
      - https://example.org/transcripts.fa.gz
    destination: source/transcripts.fa.gz
  - source_id: transcript_family
    role: source__transcript_family
    name: transcript-family.csv
    format: CSV
    urls:
      - https://example.org/transcript-family.csv
    destination: source/transcript-family.csv
```

package 在下载前校验角色完整性，在生成的 manifest 中记录每个角色和 checksum，并写入 `<workflow>-custom-reference.zip`。`examples/auto-build-prepared-role.yml` 可作为起始模板。

| 流程 | 必需的 prepared 角色 |
| --- | --- |
| GlycoRNA RT-stop mapping | repeat_fasta、trna_fasta、genome、annotation、metadata、compatible_annotation、reference_loci |
| WGA glycoRNA profiling | adapters_fasta、ncrna_fasta、genome |
| Surface-FISHseq | genome、gtf、adapter |
| MERR HRP-seq | genome、gtf |
| AMOUR、SCOOPS-seq | transcripts、tx2gene、tx2type |
| GalNAz-ONT glycoRNA profiling | transcripts、genome、tx2gene |
| SPCgRNA (N-glycoRNA)、TnORNA (Tn-type O-glycoRNA) | blast_fasta、blast_metadata、mature、hairpin |
| rPAL-seq | transcripts、transcript_family |
| VEGF-A165 RNA capture | transcripts、transcripts_metadata |
| Large-EV glycoRNA profiling | genome、features、feature_map、assembly_report |

`glycornascout reference --write-template` 为选定流程生成准确的角色名、格式和文件名。

## 完整性

每次下载先写入临时文件，响应成功后才移动到目标位置。来源 ID、角色、文件名、URL、官方 release 元数据和 checksum 保留在 auto-build YAML 与结果溯源中。缺少角色、元数据格式错误、checksum 不匹配或下载失败都会在任务执行前停止构建。
