# 参考数据自动构建

Auto-build 用数据库文件为所选流程和物种准备参考。先查看下方支持的数据来源，
再选择生成可复用的参考 ZIP，或在运行 `identify` 时准备参考。

## 支持边界

`glycornascout catalog` 对外提供 13 个公开流程：12 套由原生模板支持的文献流程，以及
General Pipeline。12 套文献流程对 7 个登记核心物种均具有可执行规划路径，共 84 个
原生流程/物种参考组合：

| 物种 | 核心组装 |
| --- | --- |
| human | GRCh38 |
| mouse | GRCm39 |
| rat | GRCr8 |
| zebrafish | GRCz11 |
| fruit-fly | BDGP6 |
| yeast | R64 |
| Arabidopsis | TAIR10 |

General Pipeline 另外支持非核心物种的 custom 与 auto-build 参考；其 prepared 模式
支持 7 个登记核心物种。实际执行还需要成功下载来源、准备好参考数据，并通过 `doctor`
检查所需原生工具。

对于 `GlycoRNA RT-stop mapping` 的 `human` 任务，核心来源构建会采用固定
人类 RT-stop 方法来源。公开参考 ZIP 会记录这些来源并包含
`repeat-segments.tsv` 与 `trna-sequences.tsv`，保留 19 类 Repeat 代表及其
393 nt spacer 排列，以及 354 条成熟 tRNA 成员和 post-CCA 身份规则。
其他流程及非人类物种保留各自的参考 schema。

非核心物种：

- General Pipeline、Surface-FISHseq、MERR HRP-seq、AMOUR、SCOOPS-seq 和
  GalNAz-ONT glycoRNA profiling 可解析官方 Ensembl 元数据和来源 URL；
- 其他流程需要完整显式来源 YAML，或声明所选流程全部来源角色的 prepared-role YAML。

## 已验证的参考路径

按所选流程和物种查找适用的数据来源。

| 流程 | 物种 | 官方来源 | 参考与注释文件 |
| --- | --- | --- | --- |
| GlycoRNA RT-stop mapping | `Homo sapiens` | Ensembl 基因组与 GTF；RNAcentral 序列、BED 与映射；NCBI assembly report；miRBase；GtRNAdb；RefSeq；Rfam | 基因组、注释、固定 Repeat 面板、393 nt spacer 排列、成熟 tRNA 面板与直接投射窗口 |
| General Pipeline | `Canis lupus familiaris`、`Gallus gallus` | Ensembl release 116 基因组、GTF、cDNA 与 ncRNA | transcripts、transcript_family、RNA metadata、整库 `rna_coordinates` 与 `rna_catalog` |
| MERR HRP-seq | `Eptesicus fuscus` | NCBI RefSeq `GCF_027574615.1` 基因组 FASTA 与 GTF | 序列 ID 一致的基因组与注释 |

人类 RT-stop mapping 支持内置下载器，也支持同版数据库的已校验本地文件。
两种操作见下方人类 RT-stop mapping 示例。

## Web 已准备的 Prepared 参考

```yaml
reference:
  mode: prepared
```

使用 7 个已登记核心物种之一。流程列表随安装包固定，该模式读取原 Web 应用
已经准备好并暂存的匹配参考。在单独安装的环境中，命令会返回可操作的错误，并提示
改用 `auto-build` 或本地 `custom` root/bundle。

## 自定义参考来源

目录仍只保留选定流程的 source-only 角色文件和 `web-reference.json` 时，使用 `root`。
这类 source-only 目录存放参考输入和注释，不包含预建索引。

```yaml
reference:
  mode: custom
  root: /path/to/ready-reference
  assembly: GRCh38-custom
```

需要在运行时解包到任务目录的参考或源码 ZIP 使用 `bundle`；
`zip` 是 `bundle` 的输入别名：

```yaml
reference:
  mode: custom
  bundle: /path/to/reference.zip
  assembly: GRCh38-custom
```

`root` 与 `bundle`/`zip` 必须且只能提供一个。运行前请把文档中的
占位路径替换为实际存在的本地路径；目录或 ZIP 必须包含选定流程要求的来源文件，
且不含预建索引。包含 `built/` 索引、`validated-reference.json`、下载中间文件或
其他额外内容的构建结果应使用 `bundle`：把生成的 `public-reference.zip` 作为
`bundle` 传入，或只把流程要求的角色文件重新整理为 source-only root。

## 规划与执行阶段

默认情况下，`glycornascout reference` 只生成计划：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq
```

它只在 `<out>/plan` 或 `--plan-dir` 指定目录写入 `config.json` 和
`effective.json`。运行时发现、网络访问、来源模板输出、下载、ZIP 解包和索引构建
都在正式执行阶段进行。

`--write-template`、`--download` 和 `--build` 会进入执行阶段。
`--write-template` 将已解析来源模板写入指定路径；相对路径按当前工作目录解析。
`--dry-run` 保持规划行为；与动作参数组合时会被拒绝。
`--download` 与 `--build` 互斥，`--build` 已包含所需来源下载。

### 离线规划与构建

使用 `--offline` 在断网环境重建：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --build \
  --offline
```

离线模式会：

- 禁止远程物种解析；
- 要求 `--spec` 或常规文件 `<out>/auto-build.yml`；
- 只接受原始 URL、版本和实测 checksum 仍与计划一致的来源缓存；
- 只使用经过校验的完整缓存条目；缓存缺失时会在任何网络请求前停止。

如果尚未写入来源计划，请先在有网络时准备：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --write-template auto-build.yml
```

等价的显式来源配置：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --spec /path/to/reference-sources.yml \
  --build \
  --offline
```

`analysis.yml` 中的 `allow_network: false` 与
`GlycoRNAScout.reference_build()` 的 `allow_network=False` 作用相同。

对于人类 `GlycoRNA RT-stop mapping`，构建参考还需要固定方法来源。三个小型病毒过滤
FASTA 已随包携带。Dfam 4.0 的 `Dfam-curated_only-1.embl.gz`
（`30,902,108` B，SHA-256
`d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54`）由
`--download` 或 `--build` 按需获取并缓存，不计入可编辑的 13 来源计划。
`--offline` 只在所有固定方法源已随包提供或已进入该缓存时成功；缺项会在构建参考前、
任何网络请求之前直接抛出 `ReferenceError`。持久方法源缓存依次使用
`GLYCORNASCOUT_METHOD_SOURCE_CACHE`、
`$GLYCORNASCOUT_HOME/runtime/method-reference-sources`、
`$XDG_CACHE_HOME/glycornascout/runtime/method-reference-sources` 或
`~/.cache/glycornascout/runtime/method-reference-sources`。

### 可恢复 HTTP 下载

下载中断后，使用同一来源计划和缓存重新运行。Auto-build 会复用已经校验的文件。
如果服务器能确认文件身份和字节范围，下载会从断点继续。

如需指定共享缓存，请设置 `GLYCORNASCOUT_DOWNLOAD_CACHE`。默认按顺序使用
`$GLYCORNASCOUT_HOME/source-download-cache`、
`$XDG_CACHE_HOME/glycornascout/source-download-cache` 或
`~/.cache/glycornascout/source-download-cache`。

### 安装态 HTTP 恢复实测

人类参考验证从空缓存开始，经两个进程完成固定版本来源的下载。连接超时后，第二个
进程复用同一缓存。离线构建随后使用已校验文件生成 GRCh38.p14 参考。
H9 FASTQ 示例另行运行，使用的是本地来源文件。

离线构建人类参考前，请在联网主机用 `--download` 缓存所需的 Dfam 4.0 文件，
或提供已经校验的方法来源缓存。缺少该文件时，请先准备文件，再运行
`--build --offline`。

### 跨目录复用来源缓存

首次下载成功后，Auto Build 会写入：

- `auto-build.yml`：可编辑的来源计划；
- `auto-build.lock.yml`：每个已下载文件的实测 SHA-256；
- `source/`：下载文件及其 `.source.json` 来源记录；
- `source-download.json`：下载文件、来源角色和校验结果的记录。

在新任务目录复用缓存时，必须保留相对布局并复制这四项：

```bash
mkdir -p /path/to/reused-reference
cp /path/to/first/auto-build.yml /path/to/reused-reference/
cp /path/to/first/auto-build.lock.yml /path/to/reused-reference/
cp /path/to/first/source-download.json /path/to/reused-reference/
cp -a /path/to/first/source /path/to/reused-reference/

glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/reused-reference \
  --spec /path/to/reused-reference/auto-build.yml \
  --build \
  --offline
```

来源锁会核对 workflow、规范化物种 slug、assembly 和完整来源 ID 集合。
每个缓存文件必须同时匹配 provenance 与锁定 SHA-256。锁文件缺失、provenance
缺失、多出来源或任意字节变化都会在联网或构建参考前停止。新构建目录会生成
自己的 `source-download.json`、`reference-build.json` 和
`public-reference.zip`，待复用的来源目录保持不变。

对于 rPAL-seq，这是跨主机迁移已验证 RNAcentral 页面归档的受支持方式。七份公开
快照继续位于 Pages 的
`assets/reference-snapshots/` 资产路径；复制后仍会逐成员、
逐页面校验归档。

## Auto-build

Auto-build 是自包含的第三方参考路线：

```yaml
reference:
  mode: auto-build
  auto_build:
    output_dir: /path/to/generated-reference
    spec_file: /path/to/reference-sources.yml
    allow_network: true
    execute: true
```

首次在线构建需要下载大量文件并占用临时磁盘，比使用缓存耗时更长。当 workflow、species、provider
release 和来源角色完全相同的缓存已经完整时，`allow_network: false` 可复用该缓存；
缓存缺失会在任何物种解析或来源下载 HTTP 请求之前停止。

## 来源计划

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --write-template auto-build.yml
```

该命令列出已知角色、URL、文件名和缺失原因。

对于已登记核心物种，可直接从官方来源构建参考：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --build
```

该命令下载声明的原始来源，并写入可供分析使用的 `public-reference.zip`。Rfam 家族角色按完整 accession 文件集规划。RNAcentral 页面查询在构建参考前展开到全部页面。下载角色映射和下载记录保留在 auto-build 输出目录。

rPAL-seq 的自动 RNAcentral 查询使用与 WebServer 一致的注释字段。冷启动时，
GlycoRNAScout 从项目 GitHub Pages 下载带版本的不可变 gzip 快照。GlycoRNAScout 在解压前核对
归档大小与 SHA-256，随后校验 schema、物种类别、页数、记录数、ID 唯一性以及每页
canonical checksum。坏归档、物种不符、页数或记录数不一致、任一校验值不符都会在
构建参考前被拒绝。设置 `allow_network: false` 时只使用通过同一套校验流程的缓存；
缓存缺失或损坏会在任何 HTTP 请求前停止。

首次完成非核心 Ensembl 下载时也会写入 `auto-build.lock.yml`。请将该锁与
`auto-build.yml`、`source/` 一并保留。空缓存随后可依据 release 固定的 Ensembl
URL 与首次实测 SHA-256 重建；同一 URL、同一 release 下若上游替换文件，会在构建参考前
被摘要校验拒绝。重新载入计划时会恢复 provider 返回的物种名、规范物种键和
`builder: ensembl` 元数据；若 `species`、`scientific_name` 与 `ensembl_slug`
互相矛盾，会在下载或构建参考前失败。

## 仅支持 Ensembl 的非核心流程

`reference` 可为非核心物种准备参考包。参考准备和科学流程接受是两个独立检查：
选定流程必须使用参考构建产出的角色，并明确指定 assembly 版本。构建时会把每个角色
与解析得到的自定义 assembly 核对，冲突时报告错误。

以下流程可以自动解析非核心物种名（如 `Canis lupus familiaris`）或 Ensembl species slug：

| 流程 | Ensembl 来源 | 参考角色 |
| --- | --- | --- |
| Surface-FISHseq | genome、GTF | genome、annotation、adapter |
| MERR HRP-seq | genome、GTF | genome、annotation |
| General Pipeline | genome、GTF、cDNA、ncRNA | transcripts、transcript_family、rna_metadata、rna_coordinates、rna_catalog |
| AMOUR | genome、GTF、cDNA、ncRNA | transcripts、tx2gene、tx2type、rna_coordinates |
| SCOOPS-seq | genome、GTF、cDNA、ncRNA | transcripts、tx2gene、tx2type、rna_coordinates |
| GalNAz-ONT glycoRNA profiling | genome、GTF、cDNA、ncRNA | genome、transcripts、tx2gene |

物种查询在计划中记录官方物种名、assembly、assembly accession、Ensembl release 和
taxonomy ID。构建参考直接使用这些元数据。General Pipeline 从同一 release 与 assembly
构建全部五个来源角色，其中包括供结果注释和导出使用的整库 `rna_coordinates` 侧表。

```bash
glycornascout reference \
  --workflow "AMOUR" \
  --species "Canis lupus familiaris" \
  --out /path/to/dog-amour \
  --build
```

未知物种或缺少 Ensembl 来源时返回可操作的错误。GlycoRNA RT-stop mapping、rPAL-seq、Large-EV glycoRNA profiling 和 VEGF-A165 RNA capture 等跨数据库流程使用显式来源 YAML。

离线复用时，请传入 `--spec <out>/auto-build.yml`。保存的计划保留
Ensembl 解析得到的规范 assembly、accession、release、来源文件名和 provider 元数据。
请同时保留 `auto-build.lock.yml`。重新载入会恢复物种名、规范物种键和
`builder: ensembl` 元数据；若 `species`、`scientific_name` 与 `ensembl_slug`
互相矛盾，会在下载或构建参考前失败。

## 物种解析

解析器识别：

- 常用名；
- 拉丁物种名；
- `GRCh38`、`GRCm39`、`GRCz11`、`R64` 和 `TAIR10` 等核心 assembly 别名；
- YAML 中的显式提供程序链接。

自动解析找不到物种或流程专用数据库文件时，构建停止，并在错误中列出选定流程、
物种和缺失角色。对于可执行的 General Pipeline 或 MERR HRP-seq `identify` 任务，
GlycoRNAScout 会在建索引或 FASTQ 分析前，在 auto-build 输出目录写入可编辑的
`auto-build.yml`。

7 个已登记核心物种各自使用一套固定的官方来源构建参考。非核心 Surface-FISHseq、MERR
HRP-seq、AMOUR、SCOOPS-seq、GalNAz-ONT glycoRNA profiling 和 General Pipeline
从 Ensembl 构建。其他非核心流程需要显式来源 YAML 和该流程所需的全部来源文件。

## 显式来源 YAML

核心物种使用原始数据库来源时，显式 YAML 的组装版本必须与该物种要求的来源文件一致，
并且与来源 ZIP 记录的组装版本一致。填写 `reference.assembly` 时，其值必须与 ZIP
中的组装版本相同。

显式来源列表可在 `source__rfam-family-fastas` 角色使用合并的 `Rfam.fa.gz`，在 `source__rnacentral-metadata-pages` 角色使用合并的 `RNAcentral.json.gz`。合并文件与对应角色的拆分原件二选一。单个本地文件或 URL 可填写 `sha256`，初次获取和复用缓存时均会核对。

显式来源 YAML 必须重复选定流程，并声明每个来源角色。Ensembl-only 构建必须包含物种和组装字段：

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

`glycornascout reference --write-template` 保留已解析 URL、角色和元数据供复核。
`--spec` 在下载前校验显式链接。仓库示例包括：

- [`examples/auto-build.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/auto-build.yml)：核心物种；
- [`examples/auto-build-ensembl-non-core.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/auto-build-ensembl-non-core.yml)：非核心 Ensembl 物种；
- [`examples/auto-build-prepared-role.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/auto-build-prepared-role.yml)：按标准角色提供流程专用文件；
- [`examples/source-only-reference-zip.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/source-only-reference-zip.yml)：复用 Auto Build source-only ZIP。

## Prepared-role 显式链接

跨数据库流程找不到非核心物种的自动匹配时，通过 `provider: prepared-role` YAML 提供完整
最终来源角色。该路径支持全部 13 个公开流程，并使用与 custom ZIP 相同的 source-only
manifest 和索引构建方式。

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

GlycoRNAScout 在下载前校验角色完整性，在生成的 manifest 中记录每个角色和 checksum，并写入 `<workflow>-custom-reference.zip`。`examples/auto-build-prepared-role.yml` 可作为起始模板。

| 流程 | 必需的 prepared 角色 |
| --- | --- |
| GlycoRNA RT-stop mapping | repeat_fasta、trna_fasta、genome、annotation、metadata、compatible_annotation、reference_loci |
| WGA glycoRNA profiling | adapters_fasta、ncrna_fasta、genome |
| Surface-FISHseq | genome、gtf、adapter |
| MERR HRP-seq | genome、gtf |
| General Pipeline | transcripts、transcript_family、rna_metadata、rna_coordinates、rna_catalog |
| AMOUR、SCOOPS-seq | transcripts、tx2gene、tx2type、rna_coordinates |
| GalNAz-ONT glycoRNA profiling | transcripts、genome、tx2gene |
| SPCgRNA (N-glycoRNA)、TnORNA (Tn-type O-glycoRNA) | blast_fasta、blast_metadata、mature、hairpin、rna_coordinates |
| rPAL-seq | transcripts、transcript_family |
| VEGF-A165 RNA capture | transcripts、transcripts_metadata |
| Large-EV glycoRNA profiling | genome、features、feature_map、assembly_report |

`glycornascout reference --write-template` 为选定流程生成准确的角色名、格式和文件名。

需要 `rna_coordinates` 的流程须提供覆盖所选参考整库的侧表，并保留参考角色和坐标系。
没有直接基因组映射时，记录其坐标体系和具体的缺失位置原因。

## 流程角色、文件与坐标

组装手工文件前，先查看一个流程要求哪些角色：

```bash
glycornascout reference \
  --workflow "General Pipeline" \
  --species "Canis lupus familiaris" \
  --out references/dog-general-auto \
  --write-template auto-build.yml
```

生成的 `auto-build.yml` 会列出该流程全部必需的 `source_id`、`role`、标准文件名、
格式、provider、release 与 assembly 字段。保持 `source_id` 稳定，并匹配声明的
`role` 与 `format`。缺少角色或多出来源都会在构建参考前被拒绝。

来源 YAML、基因组 FASTA、GTF 或 RNA 注释以及坐标侧表中的 assembly 身份必须一致；
冲突会被拒绝。FASTA 记录 ID 必须能够连接对应注释与坐标行。General Pipeline 的整库
必须在 `transcripts`、`transcript_family`、`rna_metadata`、`rna_coordinates` 和
`rna_catalog` 之间一致；MERR HRP-seq 的 genome FASTA 序列 ID 必须与 GTF 序列 ID
一致。

基因组坐标使用 0-based half-open `[start, end)` 区间，并保留序列 ID 与链方向。RNA
参考坐标与基因组坐标分开保留。`rna_coordinates` 覆盖所选参考的完整整库，包括样本中
未出现的记录。没有直接来源映射的记录保留明确的坐标体系和缺失位置原因。

缺少物种元数据或来源角色时，会抛出 `SpeciesResolutionError`、
`MissingReferenceRolesError`、`ReferenceProviderUnavailableError` 或
`ReferenceAssemblyConflictError`，错误中包含选定流程、物种、已知 assembly、缺失角色
和恢复操作。这些错误会在建索引或 FASTQ 分析前停止任务。

## 复用 source-only ZIP

Auto Build 生成的 source-only ZIP 会在 manifest 中绑定 workflow、species、assembly、
角色和 checksum。通过 `reference.mode: custom` 与 `reference.bundle` 传入该 ZIP：

```yaml
schema_version: 1
workflow: General Pipeline
species: Canis lupus familiaris
reference:
  mode: custom
  bundle: "references/dog-general-auto/General Pipeline-custom-reference.zip"
  assembly: ROS_Cfam_1.0
quantification_mode: abundance_detection
read_layout: single_end
preprocessing_preset: none
execution_version: cutadapt-em-v2
samples:
  - sample_id: SRR3659971
    condition: input
    group: dog
    replicate: "1"
    fastq1: /data/SRR3659971.fastq.gz
output_dir: results/dog-general
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

通过公开命令执行，并重新打开注释与候选表：

```bash
glycornascout identify --config dog-general.yml
glycornascout export --result results/dog-general --kind annotations --out dog-annotations.json
glycornascout export --result results/dog-general --kind candidates --out dog-candidates.tsv
```

完整分析示例见
[`examples/source-only-reference-zip.yml`](https://github.com/QuaSiMoDooooo/glycornascout/blob/main/examples/source-only-reference-zip.yml)。
在 Python 中同样可通过 `GlycoRNAScout().results(...)`、`annotations()`、
`distribution()` 与 `export_table()` 读取结果。

## 安装版可复现示例

以下示例均从已安装 wheel 运行，并使用公开入口。请将 `/data/...` 替换为本地 FASTQ 路径。

### Human RT-stop mapping：官方来源自动构建

```yaml
schema_version: 1
workflow: GlycoRNA RT-stop mapping
species: human
reference:
  mode: auto-build
  auto_build:
    output_dir: references/human-rt-stop-auto
    allow_network: true
    execute: true
samples:
  - sample_id: SRR10075168
    condition: Input
    group: H9
    replicate: "1"
    template_role: SRR10075168
    fastq1: /data/GSE136967/SRR10075168.fastq.gz
  - sample_id: SRR10075169
    condition: Input
    group: H9
    replicate: "2"
    template_role: SRR10075169
    fastq1: /data/GSE136967/SRR10075169.fastq.gz
  - sample_id: SRR10075170
    condition: Enriched
    group: H9
    replicate: "1"
    template_role: SRR10075170
    fastq1: /data/GSE136967/SRR10075170.fastq.gz
  - sample_id: SRR10075171
    condition: Enriched
    group: H9
    replicate: "2"
    template_role: SRR10075171
    fastq1: /data/GSE136967/SRR10075171.fastq.gz
parameters:
  log2fc_strict_threshold: 1
  mapq: 30
output_dir: results/human-h9
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

```bash
glycornascout identify --config human-rt-stop.yml
```

任务会把固定 release 的 Ensembl、RNAcentral、NCBI、miRBase、GtRNAdb、RefSeq 和
Rfam 来源下载到 auto-build 目录，构建人类 RT-stop 参考，然后开始 FASTQ 分析。
公开参考包含固定 Repeat 面板、393 nt spacer 排列、`repeat_segments.tsv`、成熟
tRNA 序列和 post-CCA 身份规则。

如果手头已有 13 个已校验的官方文件，请在来源 YAML 的 `sources` 列表中，
为每一项设置 `provider: local` 和 `local_source: /path/to/downloaded/file`。
保留固定版本的 `sha256` 和原始 `urls`，将 `reference.auto_build.spec_file` 指向
该 YAML，并设置 `allow_network: false`。Dfam 4.0 方法来源的准备方式见上方
“离线规划与构建”。

运行同一条 `identify` 命令，即可校验本地文件、构建参考并分析 FASTQ。
H9 示例通过这一路径分析了四个 run，得到覆盖 10 个 RNA 类型的 11,927 条 RT-stop
候选位点。

### Dog General Pipeline：Ensembl 自动构建

```yaml
schema_version: 1
workflow: General Pipeline
species: Canis lupus familiaris
reference:
  mode: auto-build
  auto_build:
    output_dir: references/dog-general-auto
    allow_network: true
    execute: true
quantification_mode: abundance_detection
read_layout: single_end
preprocessing_preset: custom
preprocessing:
  version: 1
  cutadapt:
    umi:
      source: none
    passes:
      - name: Trim Illumina small RNA 3 prime adapter
        adapters:
          - read: read1
            end: three_prime
            sequence: TGGAATTCTCGGGTGCCAAGG
            anchored: false
        error_rate: 0.1
        minimum_overlap: 8
        minimum_length:
          read1: 15
execution_version: cutadapt-em-v2
samples:
  - sample_id: SRR3659971
    condition: input
    group: dog
    replicate: "1"
    fastq1: /data/SRR3659971.fastq.gz
parameters:
  alignment_mode: end_to_end
  alignment_sensitivity: custom
  score_min: L,0,-0.6
  align_d: 15
  align_r: 2
  seed_mismatches: 0
  seed_length: 22
  seed_interval: S,1,1.15
  align_strand: forward
  max_alignments: 10
  alignment_seed: 0
  mapq: 0
  em_max_iterations: 30
  em_tolerance: 0.001
  em_weight_mode: AS
  em_beta: 0.1
  em_per_read_delta_as: 2
  em_per_read_top_k: 0
output_dir: results/dog-general
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

```bash
glycornascout identify --config dog-general.yml
glycornascout export --result results/dog-general --kind annotations --out dog-annotations.json
glycornascout export --result results/dog-general --kind candidates --out dog-candidates.tsv
```

任务通过 Ensembl 解析 `Canis lupus familiaris`，构建 General 的五个来源角色并运行
丰度检出。将物种替换为 `Gallus gallus` 即可用于鸡；解析器会自动记录匹配的 assembly、
accession 与 release。上述显式 `end_to_end` 与 `score_min` 用于短小 RNA 文库，General
默认参数保持不变。普通 General 任务默认 `preprocessing_preset: none`；只有文库元数据
支持裁剪或 UMI 处理时，才显式选择 `rpal-compatible` 或 `custom`。

### 大棕蝠 MERR HRP-seq：缺件后的手工恢复

首先用 `Eptesicus fuscus` 执行普通 Auto-build。Ensembl 未列出该物种时，任务会在建索引
前停止，并在 auto-build 输出目录生成包含 `genome` 与 `gtf` 角色的可编辑
`auto-build.yml`。使用同一 assembly 的 NCBI RefSeq 基因组 FASTA 与 GTF 补齐：

```yaml
schema_version: 1
workflow: MERR HRP-seq
species: Eptesicus fuscus
assembly: GCF_027574615.1
assembly_accession: GCF_027574615.1
release: GCF_027574615.1-RS_2023_03
taxonomy_id: 29078
builder: prepared-role
provider: prepared-role
scientific_name: Eptesicus fuscus
species_label: Eptesicus fuscus
sources:
  - source_id: genome
    role: source__genome
    name: GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    format: FASTA.GZ
    urls:
      - https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/574/615/GCF_027574615.1_DD_ASM_mEF_20220401/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    destination: source/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    filenames:
      - GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz
    provider: NCBI RefSeq
    database: NCBI RefSeq
    release: GCF_027574615.1-RS_2023_03
    assembly: DD_ASM_mEF_20220401
    accession: GCF_027574615.1
  - source_id: gtf
    role: source__gtf
    name: GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    format: GTF.GZ
    urls:
      - https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/027/574/615/GCF_027574615.1_DD_ASM_mEF_20220401/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    destination: source/GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    filenames:
      - GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz
    provider: NCBI RefSeq
    database: NCBI RefSeq
    release: GCF_027574615.1-RS_2023_03
    assembly: DD_ASM_mEF_20220401
    accession: GCF_027574615.1
```

将该规格保存为 `/path/to/reference-sources.yml`，让普通 `identify` 任务指向它并运行：

```yaml
schema_version: 1
workflow: MERR HRP-seq
species: Eptesicus fuscus
reference:
  mode: auto-build
  auto_build:
    output_dir: references/bat-merr-auto
    spec_file: /path/to/reference-sources.yml
    allow_network: true
    execute: true
samples:
  - sample_id: SRR36489423
    condition: control_enriched
    group: bat_technical
    replicate: "1"
    template_role: SRR23851077
    fastq1: /data/SRR36489423_1.fastq.gz
    fastq2: /data/SRR36489423_2.fastq.gz
  - sample_id: SRR36489430
    condition: label_enriched
    group: bat_technical
    replicate: "1"
    template_role: SRR23851074
    fastq1: /data/SRR36489430_1.fastq.gz
    fastq2: /data/SRR36489430_2.fastq.gz
output_dir: results/bat-merr
threads: 8
validate_fastq: true
execute: true
generate_report: true
```

```bash
glycornascout identify --config bat-merr.yml
glycornascout export --result results/bat-merr --kind annotations --out bat-annotations.json
```

GlycoRNAScout 会在构建参考前校验 assembly、FASTA/GTF 序列 ID 连接与来源 checksum。同一
`prepared-role` 格式也可通过将 URL 替换为本地路径来提供本地文件。需要把已校验的标准
角色文件迁移到另一台机器时，使用 source-only ZIP。

## 完整性

每次下载先写入持久化来源缓存；中断时使用经过校验的有限范围续传，最终核对锁定字节数
与 SHA-256 后才原子发布到目标位置。来源 ID、角色、文件名、URL、官方 release 元数据、
checksum 与逐次下载诊断保留在 auto-build YAML 与结果溯源中。缺少角色、元数据格式错误、
checksum 不匹配或下载失败都会在任务执行前停止构建。
