# 安装

安装 `v0.1.1` wheel 后，即可使用 GlycoRNAScout 命令行或 Python API。随包示例、
`export`、`catalog` 和试运行规划可以立即使用。正式运行 FASTQ 分析或调用原生程序的
下游工具前，请执行 `bootstrap`，再运行 `doctor`。

<a id="_2"></a>

## 环境要求 {: #requirements }

- Linux x86-64，glibc 2.39 或更新版本。
- Python 3.11 至 3.13。
- 可写的缓存目录和分析输出目录。
- 首次准备原生工具需要 `micromamba`、`mamba` 或 `conda`。
- 首次准备工具和下载参考需要联网。

wheel 标签为 `py3-none-manylinux_2_39_x86_64`，包元数据要求 Python
`>=3.11,<3.14`。请将 wheel 安装在虚拟环境或其他隔离的 Python 环境中。

<a id="_3"></a>

## 安装正式版本 {: #install-release }

GlycoRNAScout 通过 GitHub Releases 分发。请从
[v0.1.1 Release](https://github.com/QuaSiMoDooooo/glycornascout/releases/tag/v0.1.1)
下载 wheel。

### 最短安装 {: #shortest-install }

下载 `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` 后安装，并检查命令行：

```bash
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
glycornascout --help
glycornascout catalog --json
```

catalog 包含 13 个公开流程，其中包括 `General Pipeline`。

### 校验下载文件（可选） {: #verify-downloads }

如需用脚本下载并校验，可一次获取 wheel、源码包、校验文件和发布记录：

```bash
gh release download v0.1.1 \
  --repo QuaSiMoDooooo/glycornascout \
  --pattern glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl \
  --pattern glycornascout-0.1.1.tar.gz \
  --pattern glycornascout-0.1.1-SHA256SUMS \
  --pattern glycornascout-0.1.1-release-receipt.json
sha256sum -c glycornascout-0.1.1-SHA256SUMS
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
```

发布校验文件记录 wheel 与源码包的校验值、源码提交、版本和 Python 要求。

<a id="_4"></a>

## 准备原生工具 {: #prepare-native-tools }

首次运行 FASTQ 分析或原生下游工具前，先执行以下命令：

```bash
glycornascout bootstrap --execute
glycornascout doctor --json
```

工具默认安装到 `~/.local/share/glycornascout`。

??? note "工具环境组成"

    Bootstrap 会准备主环境、独立的 Salmon 1.10.0 环境，以及供 GlycoRNA
    RT-stop mapping 使用的 Bowtie2 2.4.4 环境。主环境按包内显式依赖锁安装，
    包括序列处理程序、MEME suite、ViennaRNA、Snakemake、STAR、HISAT2、
    Kallisto、RSEM、DESeq2、edgeR 和 limma。各工具使用独立的版本化安装目录
    （prefix），避免原生库依赖冲突。

只查看计划而不修改环境：

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
```

`--write-script` 只写入脚本。复核命令后再运行 `bash bootstrap.sh`。

`doctor` 检查 Python imports、随包运行时、工具安装目录和 bootstrap 安装记录、
参考选择清单，以及每个必需原生程序的权限和版本。必需项检查失败时返回状态 1，
并在对应行给出修复建议。

可选 `motif_resources` 行单独报告 CISBP-RNA motif 库的准备状态，与必需的
环境检查分开。本地准备方法见[下游工具](tools.zh.md#motif-library-preparation)。
AME 和 FIMO 使用已准备的库；仅运行 STREME 时可直接运行。

<a id="_5"></a>

## 重复执行与恢复 {: #reuse-recover }

下载中断后再次执行：

```bash
glycornascout bootstrap --execute
```

命令会原地更新已有工具安装目录。全部必需环境完整时，可离线复用：

```bash
glycornascout bootstrap --offline --execute
glycornascout doctor --json
```

离线 bootstrap 复用已有且已校验的环境，不调用 conda、mamba 或 micromamba，
也不访问网络。若缺少必需包，请先联网重新执行 bootstrap，再使用离线模式。

<a id="_6"></a>

## 运行时缓存 {: #runtime-cache }

随包流程运行时会写入以下第一个可写位置：

1. `GLYCORNASCOUT_HOME`
2. `$XDG_CACHE_HOME/glycornascout`
3. `~/.cache/glycornascout`

缓存会按 wheel 内的清单校验。未完成的缓存可以删除，下一次命令会重新生成。完成后
请保持缓存文件不变。

<a id="_7"></a>

## 环境变量 {: #environment-variables }

| 变量 | 用途 |
| --- | --- |
| `GLYCORNASCOUT_TOOL_PREFIX` | bootstrap、分析和 `doctor` 使用的原生工具安装目录（prefix） |
| `GLYCORNASCOUT_HOME` | 随包运行时缓存根目录 |
| `GLYCORNASCOUT_PYTHON` | 原生 Python 解释器的显式覆盖 |

如需自定义工具安装目录，请在 bootstrap、分析和 `doctor` 中一致设置
`GLYCORNASCOUT_TOOL_PREFIX`。当安装目录中存在 `bin/python` 时，运行时默认使用
同一解释器；`GLYCORNASCOUT_PYTHON` 可以显式覆盖。`doctor` 会检查该解释器和
`RNA` 模块。

## 容器 {: #container }

已发布的 Linux x86-64 容器包含 GlycoRNAScout、流程运行时和原生分析工具：

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
```

挂载输入数据、工作目录和持久缓存，用于保存参考数据与 motif 库。运行命令、挂载方式、
Auto-build、资源限制及 CISBP-RNA 库准备见 [Docker](docker.zh.md)。

<a id="_8"></a>
<a id="_9"></a>

## 更多帮助 {: #more-help }

检查失败、下载恢复和输出目录冲突见[故障排查](troubleshooting.zh.md)。
