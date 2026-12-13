# 安装

## 环境要求

- Linux x86-64，glibc 2.39 或更新版本。
- Python 3.11 至 3.13。捆绑的科学运行时代码使用 Python 3.11 才提供的
  `hashlib.file_digest` API，因此 Python 3.10 会在安装阶段被明确拒绝。
- 可写的用户缓存目录和分析输出目录。
- 首次准备原生工具时，需要 Conda 兼容求解器（`micromamba`、`mamba` 或
  `conda`）。
- 首次依赖安装和参考来源下载需要网络访问。

发布 wheel 的平台标签为 `py3-none-manylinux_2_39_x86_64`，因此 `pip` 会在
执行原生工具前拒绝不受支持的主机。

package 不依赖 GlycoRNA_webserver、GlycoRNA_pipeline、MongoDB 或 Web
应用运行时。wheel 内含固定版本的原生流程运行时、Python 源码、12 套流程注册表和
随包辅助二进制。

## 安装已审核候选包

```bash
python -m pip install --upgrade pip
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout --help
```

`pip` 会按 package 元数据安装 Python 依赖。请将 package 安装在 virtual
environment 或其他隔离 Python 环境中。

PyPI 上传属于后续正式发布动作。在该动作完成前，部署后的 `0.1.0` 与 `latest`
页面是已审核 `0.1.0` 的安装通道。Pages 导出步骤会把上面的版本级 URL 改写为绑定本次
源码提交的不可变候选目录，因此复制得到的命令始终指向一组明确的 wheel 与 sdist，
不会因同版本重建而改变。同一候选目录也发布与 wheel 配套的 source distribution：

```text
https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0.tar.gz
```

版本级路径继续作为兼容回执保留；公开 release 页面统一使用
`assets/dist/0.1.0/<source-commit>/` 作为安装地址。

## 准备原生工具

首次准备会创建默认 prefix，并在安装完成后运行 `doctor`：

```bash
glycornascout bootstrap --execute
glycornascout doctor --json
```

默认 prefix：

```text
~/.local/share/glycornascout
```

在受支持的 Linux x86-64 平台上，wheel 默认从
`environment-linux-64.lock` 这一显式包锁安装主工具环境，避免现场求解大型
依赖图，并固定每个 Conda package URL。包内 `environment.yml` 保留为可编辑
模板；`--environment-file` 可改用自定义 YAML 或显式锁定文件。

bootstrap 生命周期元数据保存在与安装 prefix 同级的隐藏目录中，不写入 Conda
环境根目录。这样新 prefix 可被所有受支持的 solver 创建，`conda-meta` 始终由
Conda 管理。

如需使用其他位置，请在 bootstrap、分析和 doctor 中一致设置
`GLYCORNASCOUT_TOOL_PREFIX`：

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-production"
glycornascout bootstrap --execute
```

bootstrap recipe 包含序列处理程序、MEME suite、ViennaRNA、Snakemake、
STAR/HISAT2/Kallisto/RSEM、DESeq2、edgeR 和 limma，并安装用于位点级 motif
聚类的 CD-HIT 4.8.1。Salmon 1.10.0 与 GlycoRNA RT-stop mapping 使用的
Bowtie2 2.4.4 分别安装到独立且有版本标识的 prefix，因为其固定原生库依赖与主工具
环境冲突。bootstrap receipt 会记录全部三个 prefix、recipe 和可执行文件校验和。

只查看计划而不修改环境：

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
```

`--write-script` 不会执行计划。复核命令后，可运行 `bash bootstrap.sh`。

## 重复执行与恢复

下载中断后再次执行：

```bash
glycornascout bootstrap --execute
```

已有环境会原地更新。成功重复执行不会创建第二套环境。

当全部必需环境已经完整时，可离线复用：

```bash
glycornascout bootstrap --offline --execute
glycornascout doctor --json
```

prefix 完整时，离线 bootstrap 不调用求解器。缺少 package 时 fail-closed，
不会把不完整 prefix 与当前 Python 环境静默混用。

`doctor` 可区分 Python import 缺失、随包运行时问题、原生工具缺失和
bootstrap receipt 不完整。每个失败项都包含修复指引。

当 `GLYCORNASCOUT_TOOL_PREFIX` 内存在 `bin/python` 时，运行时发现会默认把原生
Python 解释器绑定到同一 prefix；只有显式设置 `GLYCORNASCOUT_PYTHON` 才会覆盖。
`doctor` 会实际运行该解释器并检查 `RNA` module，避免 wheel 进程与另一版本的
原生 module 静默混用。

## 运行时缓存

随包流程运行时会按以下优先顺序放到第一个可写位置：

1. `GLYCORNASCOUT_HOME`
2. `$XDG_CACHE_HOME/glycornascout`
3. `~/.cache/glycornascout`

运行时缓存以 wheel 内 manifest 为内容寻址依据。删除未完成缓存是安全的；下一次操作
会重新物化并校验。不要手工修改已完成缓存中的文件。

## 可选环境变量

| 变量 | 用途 |
| --- | --- |
| `GLYCORNASCOUT_TOOL_PREFIX` | bootstrap 与分析使用的原生工具 prefix |
| `GLYCORNASCOUT_HOME` | 随包运行时缓存根目录 |
| `GLYCORNASCOUT_PYTHON` | 原生 Python 解释器的显式覆盖 |
| `GLYCORNASCOUT_RUNTIME` | 仅供开发对照的显式 Web 运行时根目录 |
| `GLYCO_PIPELINE_ROOT` | 仅供开发对照的相邻 pipeline 根目录 |

第三方安装不应设置 `GLYCORNASCOUT_RUNTIME` 或 `GLYCO_PIPELINE_ROOT`。这两个
变量只用于与 Web 实现做开发对照。显式运行时无效时，package 会直接报错，不会静默
回退到 bundled 或缓存来源。

## Conda package

Bioconda recipe 计划在后续版本提交。正式 recipe 通过审核前，请在 Python
环境中安装 wheel，再由 `bootstrap` 准备原生工具：

```bash
conda create -n glycornascout python=3.11
conda activate glycornascout
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout bootstrap --execute
```

## 容器

源码分发包包含用于开发检查的 Dockerfile：

```bash
docker build -t glycornascout .
docker run --rm glycornascout doctor
```

容器仍需可写工具 prefix，并需要网络完成首次 bootstrap。复用环境时，将
`GLYCORNASCOUT_TOOL_PREFIX` 和 `GLYCORNASCOUT_HOME` 挂载为持久卷。

## 开发安装

```bash
cd /path/to/glycornascout
python -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev,docs,workflows]"
pytest
```

完整发布检查见[测试](testing.md)和[发布流程](release.md)。
