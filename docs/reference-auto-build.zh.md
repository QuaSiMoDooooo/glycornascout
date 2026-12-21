# 参考数据自动构建

Auto-build 解析原始数据库来源、校验来源身份，并在原生编译前记录每次下载。
流程注册表、来源合同和编译器随 wheel 交付，不需要 Web 或 pipeline 源码。

## 支持边界

12 套流程对 7 个登记核心物种都具有可执行规划路径：

| 物种 | 核心组装 |
| --- | --- |
| human | GRCh38 |
| mouse | GRCm39 |
| rat | GRCr8 |
| zebrafish | GRCz11 |
| fruit-fly | BDGP6 |
| yeast | R64 |
| Arabidopsis | TAIR10 |

即 84 个流程/物种计划组合。计划可生成不等于上游服务永久可用。实际执行还需要成功下载
来源、完成编译，并通过 `doctor` 检查所需原生工具。

对于 `GlycoRNA RT-stop mapping` 的 `human` 任务，核心来源构建会采用固定
人类 RT-stop 方法合同。公开参考 ZIP 会记录该合同并包含
`repeat-segments.tsv` 与 `trna-sequences.tsv`，保留 19 类 Repeat 代表及其
393 nt spacer 排列，以及 354 条成熟 tRNA 成员和 post-CCA 身份规则。
其他流程及非人类物种不会选择该人类专用 schema。

非核心物种：

- Surface-FISHseq、MERR HRP-seq、AMOUR、SCOOPS-seq 和 GalNAz-ONT
  glycoRNA profiling 可解析官方 Ensembl 元数据和来源 URL；
- 其他流程需要完整显式来源 YAML，或声明全部工作流来源角色的 prepared-role YAML。

## Web 已准备的 Prepared 参考

```yaml
reference:
  mode: prepared
```

使用 7 个已登记核心物种之一。package 会读取 wheel 内的冻结流程注册表，但不
携带外部参考载荷本身。该模式只适用于原 Web 应用已经准备好匹配参考的部署环境。
在干净第三方环境中，随包运行时会以可操作的错误拒绝，并提示改用 `auto-build`
或本地 `custom` root/bundle。

## 自定义参考来源

仍严格保留选定流程 source-only 角色文件和 `web-reference.json` 的目录使用 `root`：

```yaml
reference:
  mode: custom
  root: /path/to/ready-reference
  assembly: GRCh38-custom
```

需要在实际执行阶段解包和构建的参考或源码 ZIP 使用 `bundle`；
`zip` 是 `bundle` 的输入别名：

```yaml
reference:
  mode: custom
  bundle: /path/to/reference.zip
  assembly: GRCh38-custom
```

`root` 与 `bundle`/`zip` 必须且只能提供一个。运行前请把文档中的
占位路径替换为实际存在的本地路径；目录或 ZIP 必须符合选定流程的
source-only 合同。不能把包含 `built/` 索引、`validated-reference.json`、
下载中间文件或其他额外内容的构建结果目录用作 `root`。Auto Build 生成的
`public-reference.zip` 应通过 `bundle` 使用，或只把合同要求的角色文件重新整理为
source-only root。

## 规划与执行阶段

`glycornascout reference` 默认是纯规划命令：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq
```

它只在 `<out>/plan` 或 `--plan-dir` 指定目录写入 `config.json` 和
`effective.json`。规划阶段不发现原生运行时、不访问网络、不写来源模板、
不下载文件、不解包 ZIP，也不构建索引。

`--write-template`、`--download` 和 `--build` 会进入执行阶段。
`--write-template` 将已解析来源模板写入指定路径；相对路径按当前工作目录解析。
`--dry-run` 保持纯规划行为，不能与任何动作参数组合。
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
- 只接受来源身份和实测 checksum 仍与计划一致的来源缓存；
- 缓存缺失时直接失败，不会回退为在线请求。

如果尚未写入来源计划，请先在有网络时准备：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --write-template auto-build.yml
```

等价的显式合同：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --spec /path/to/reference-sources.yml \
  --build \
  --offline
```

typed analysis model 中的 `allow_network: false` 与
`GlycoRNAScout.reference_build()` 的 `allow_network=False` 是同一合同。

### 跨目录复用来源缓存

首次下载成功后，Auto Build 会写入：

- `auto-build.yml`：可编辑的来源计划；
- `auto-build.lock.yml`：每个已下载文件的实测 SHA-256；
- `source/`：下载文件及其 `.source.json` 来源记录；
- `source-download.json`：角色到文件的下载回执。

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
缺失、多出来源或任意字节变化都会在网络访问及原生编译前停止。新构建目录会生成
自己的 `source-download.json`、`reference-build.json` 和
`public-reference.zip`，不会改写待复用的来源目录。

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

首次在线构建的下载、临时磁盘和编译成本较高。当 workflow、species、provider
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

对于已登记核心物种，可直接执行原生来源编译器：

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/human-merr-hrp-seq \
  --build
```

该命令下载声明的原始来源，并写入可供任务使用的 `public-reference.zip`。Rfam 家族角色按完整 accession 文件集规划。RNAcentral 页面查询在编译前展开到全部页面。下载角色映射和来源回执保留在 auto-build 输出目录。

rPAL-seq 的自动 RNAcentral 查询使用与 WebServer 一致的注释字段。冷启动时，
package 从项目 GitHub Pages 下载带版本的不可变 gzip 快照，不直接请求可变的
EBI 页面。package 在解压前核对归档大小与 SHA-256，随后校验 schema、物种类别、
页数、记录数、ID 唯一性以及每页 canonical checksum。坏归档、物种不符、页数或
记录数不一致、任一校验值不符都会在编译前 fail-closed。设置
`allow_network: false` 时只复用通过同一套验签流程的缓存；缓存缺失或损坏会直接
失败，且不会发起 HTTP 请求。

首次完成非核心 Ensembl 下载时也会写入 `auto-build.lock.yml`。请将该锁与
`auto-build.yml`、`source/` 一并保留。空缓存随后可依据 release 固定的 Ensembl
URL 与首次实测 SHA-256 重建；同一 URL、同一 release 下若上游替换文件，会在编译前
被摘要校验拒绝。重新载入计划时会恢复 provider 返回的科学名、规范物种键和
`builder: ensembl` 元数据；若 `species`、`scientific_name` 与 `ensembl_slug`
互相矛盾，会在下载或编译前失败。

## 仅支持 Ensembl 的非核心流程

`reference` 可为非核心物种准备参考包。参考准备和科学流程接受是两个独立检查：
选定流程必须消费编译器产出的角色，绑定 assembly 必须保持显式。package 不会在
自定义 profile 被拒绝时替换成核心组装。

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
  --out /path/to/dog-amour \
  --build
```

未知物种或缺少 Ensembl 来源时返回可操作的错误。GlycoRNA RT-stop mapping、rPAL-seq、Large-EV glycoRNA profiling 和 VEGF-A165 RNA capture 等跨数据库流程使用显式来源 YAML。

离线复用时，请传入 `--spec <out>/auto-build.yml`。没有保存该元数据时，
非核心 Ensembl 计划无法离线重建，因为规范 assembly、accession、release 和来源文件名
均来自 Ensembl。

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
| AMOUR、SCOOPS-seq | transcripts、tx2gene、tx2type、rna_coordinates |
| GalNAz-ONT glycoRNA profiling | transcripts、genome、tx2gene |
| SPCgRNA (N-glycoRNA)、TnORNA (Tn-type O-glycoRNA) | blast_fasta、blast_metadata、mature、hairpin、rna_coordinates |
| rPAL-seq | transcripts、transcript_family |
| VEGF-A165 RNA capture | transcripts、transcripts_metadata |
| Large-EV glycoRNA profiling | genome、features、feature_map、assembly_report |

`glycornascout reference --write-template` 为选定流程生成准确的角色名、格式和文件名。

需要 `rna_coordinates` 的流程须提供覆盖所选参考整库的侧表，并保留参考角色和坐标系。没有直接基因组映射时，记录具体原因，不补造基因组位置。

## 完整性

每次下载先写入临时文件，响应成功后才移动到目标位置。来源 ID、角色、文件名、URL、官方 release 元数据和 checksum 保留在 auto-build YAML 与结果溯源中。缺少角色、元数据格式错误、checksum 不匹配或下载失败都会在任务执行前停止构建。
