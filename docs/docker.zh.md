# Docker

GlycoRNAScout 容器在 Linux x86-64 镜像中预装 Python 应用、流程运行时和原生分析
工具。它提供 13 个流程、Python API、参考准备、结果导出和下游工具。

## 拉取与固定镜像

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
```

镜像发布三个标签：

- `0.1.1`：对应发布版本。
- `latest`：当前稳定版本。
- `sha-<commit>`：对应镜像构建。

查看镜像仓库中的 digest 并固定镜像：

```bash
docker buildx imagetools inspect ghcr.io/quasimodooooo/glycornascout:0.1.1
docker pull ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
IMAGE=ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
```

镜像基于 Ubuntu 24.04，glibc 为 2.39；GlycoRNAScout 使用 Python 3.12，原生工具
环境使用 Python 3.11。

## 运行分析

镜像以用户 `10001` 运行。传入 `--user "$(id -u):$(id -g)"` 可以以宿主机用户运行，
并保持绑定目录可写。将输入数据只读挂载到 `/data`，将可写工作目录挂载到 `/work`，
将持久缓存挂载到 `/cache`。

创建如下项目目录：

```text
mouse-general/
  fastq/input-1_R1.fastq.gz
  references/mouse-general/public-reference.zip
  work/analysis.yml
  cache/
```

配置中的路径均为容器内挂载路径。`/data` 保存输入，`/work` 保存配置和结果，
`/cache` 保存可复用数据。

```yaml
# mouse-general/work/analysis.yml
schema_version: 1
workflow: General Pipeline
quantification_mode: abundance_detection
species: mouse
reference:
  mode: custom
  bundle: /data/references/mouse-general/public-reference.zip
samples:
  - sample_id: input-1
    condition: input
    group: culture
    replicate: "1"
    fastq1: /data/fastq/input-1_R1.fastq.gz
output_dir: /work/results/mouse-general
threads: 4
execute: true
```

在 `mouse-general/` 目录中依次拉取并运行：

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
IMAGE=ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm --cpus 4 --memory 16g \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/fastq:/data/fastq:ro" \
  -v "$PWD/references:/data/references:ro" \
  -v "$PWD/work:/work" \
  -v "$PWD/cache:/cache" \
  "$IMAGE" identify --config /work/analysis.yml
```

结果写入容器内的 `/work/results/mouse-general`，对应宿主机的
`mouse-general/work/results/mouse-general`。将自己的参考 ZIP 和 FASTQ 挂载到 `/data`，
并把配置中的路径改为相应的容器路径。`custom` bundle 可以来自 `reference --build`，
也可以是由你从来源文件准备的参考包。

小型规划、catalog、导出和 motif 检查可从 8 GB 内存起步。基因组索引和完整转录组
分析可能需要 64 GB 或更多内存。可使用 `docker stats` 查看容器资源用量。

## 参考数据与 Auto-build

参考数据库和 Auto-build 来源保存在挂载的 `/cache`。下载官方来源并从已验证缓存离线构建：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/work:/work" \
  -v "$PWD/cache:/cache" \
  "$IMAGE" reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out /work/human-rt-stop \
  --download

docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/work:/work" \
  -v "$PWD/cache:/cache" \
  "$IMAGE" reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out /work/human-rt-stop \
  --build \
  --offline
```

构建会生成 `/work/human-rt-stop/public-reference.zip`。将该文件挂载到 `/data`，并按上方
General Pipeline 示例使用 `reference.mode: custom` 和 `reference.bundle`。

## CISBP-RNA motif 库

从官方[批量下载页面](https://cisbp-rna.ccbr.utoronto.ca/bulk.php)获取
CISBP-RNA 2.00 的 RBP 信息和 PWMs。将官方 ZIP 以只读方式挂载，并在 `/cache` 中
准备 human 库：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/cisbp:/data/cisbp:ro" \
  -v "$PWD/cache:/cache" \
  "$IMAGE" motif-library prepare \
  --species human \
  --source-dir /data/cisbp/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

AME 和 FIMO 从同一 `/cache` 读取已准备的库，并对已完成的结果目录运行：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/work:/work" \
  -v "$PWD/cache:/cache" \
  "$IMAGE" tool \
  --motif \
  --motif-mode site \
  --site-result /work/results/mouse-general \
  --motif-methods ame,fimo \
  --out /work/motif-ame-fimo
```

仅运行 STREME 时使用新的 `/cache`，无需 motif 库：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/work:/work" \
  -v "$PWD/empty-cache:/cache" \
  "$IMAGE" tool \
  --motif \
  --motif-mode site \
  --site-result /work/results/mouse-general \
  --motif-methods streme \
  --out /work/motif-streme
```

## 镜像检查

```bash
docker run --rm "$IMAGE" doctor --json
docker run --rm "$IMAGE" catalog --json
docker run --rm "$IMAGE" identify --help
```

`doctor --json` 报告 Python 运行时、已安装的原生工具、bootstrap 安装记录和可选的
motif 库状态。`catalog --json` 列出全部 13 个流程。
