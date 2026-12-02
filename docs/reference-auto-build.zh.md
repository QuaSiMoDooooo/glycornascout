# 参考数据自动构建

Auto-build 解析原始数据库来源，并在原生编译前记录每次下载。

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
  --workflow merr \
  --species human \
  --out /data/references/human-merr \
  --write-template auto-build.yml
```

该命令列出已知角色、URL、文件名和缺失原因。

对于已登记核心物种，可直接执行原生来源编译器：

```bash
glycornascout reference \
  --workflow merr \
  --species human \
  --out /data/references/human-merr \
  --build
```

该命令下载声明的原始来源，并写入可供任务使用的 `native-reference.zip`。Rfam 家族角色按完整 accession 文件集规划。RNAcentral 页面查询在编译前展开到全部页面。下载角色映射和来源回执保留在 auto-build 输出目录。

## 仅支持 Ensembl 的非核心流程

以下流程可以自动解析非核心物种的科学名或 Ensembl species slug：

| 流程 | Ensembl 来源 | 编译后角色 |
| --- | --- | --- |
| `surface` | genome、GTF | genome、annotation、adapter |
| `merr` | genome、GTF | genome、annotation |
| `amour` | genome、GTF、cDNA、ncRNA | transcripts、tx2gene、tx2type |
| `scoops` | genome、GTF、cDNA、ncRNA | transcripts、tx2gene、tx2type |
| `ont` | genome、GTF、cDNA、ncRNA | genome、transcripts、tx2gene |

解析器在计划中记录官方科学名、assembly、assembly accession、Ensembl release 和 taxonomy ID。编译直接使用这些元数据，不从 FTP 文件名推断。

```bash
glycornascout reference \
  --workflow amour \
  --species "Canis lupus familiaris" \
  --out /data/references/dog-amour \
  --build
```

未知物种或缺少 Ensembl 来源时返回可操作的错误。Cell21、rPAL、EV 和 VEGF 等跨数据库流程使用显式来源 YAML。

## 物种解析

解析器识别：

- 常用名；
- 科学名；
- `GRCh38`、`GRCm39`、`GRCz11`、`R64` 和 `TAIR10` 等核心 assembly 别名；
- YAML 中的显式提供程序链接。

自动解析无法确定物种或流程专用数据库文件时，构建停止，并在错误中列出物种或来源角色。生成的 YAML 会记录需要 URL 的未解析角色。

原生编译桥使用 7 个已登记核心物种的冻结来源合同。非核心 `surface`、`merr`、`amour`、`scoops` 和 `ont` 任务使用 Ensembl-only 编译器。其他非核心流程需要显式来源规格和完整流程专用编译器。

## 显式来源 YAML

显式规格必须重复选定流程，并声明每个来源角色。Ensembl-only 构建必须包含科学身份字段：

```yaml
schema_version: 1
workflow: merr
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
workflow: rpal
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
| `cell21` | repeat_fasta、trna_fasta、genome、annotation、metadata、compatible_annotation、reference_loci |
| `cell24` | adapters_fasta、ncrna_fasta、genome |
| `surface` | genome、gtf、adapter |
| `merr` | genome、gtf |
| `amour`、`scoops` | transcripts、tx2gene、tx2type |
| `ont` | transcripts、genome、tx2gene |
| `spcgrna`、`tnorna` | blast_fasta、blast_metadata、mature、hairpin |
| `rpal` | transcripts、transcript_family |
| `vegf` | transcripts、transcripts_metadata |
| `ev` | genome、features、feature_map、assembly_report |

`glycornascout reference --write-template` 为选定流程生成准确的角色名、格式和文件名。

## 完整性

每次下载先写入临时文件，响应成功后才移动到目标位置。来源 ID、角色、文件名、URL、官方 release 元数据和 checksum 保留在 auto-build YAML 与结果溯源中。缺少角色、元数据格式错误、checksum 不匹配或下载失败都会在任务执行前停止构建。
