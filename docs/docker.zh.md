# Docker

GlycoRNAScout 容器将 Python 应用、原生流程运行时和命令行分析工具打包在一个
Linux x86-64 镜像中。它支持与 wheel 相同的 13 个流程、Python API、参考准备、
结果导出和下游工具。

使用容器可以在宿主机上免去 `glycornascout bootstrap` 步骤，直接获得可复现的
分析环境。

## 拉取并验证

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
```

镜像发布三个标签：

- `0.1.1`：对应发布版本。
- `latest`：当前稳定版本。
- `sha-<commit>`：对应镜像构建提交。

生产环境请固定 digest：

```bash
docker pull ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
```

镜像基于 Ubuntu 24.04、glibc 2.39，工具环境使用 Python 3.11，安装的
`glycornascout` package 使用 Python 3.12。package 内容由 v0.1.1 源码构建，并在
镜像验收中与 GitHub Release 的正式 wheel 逐文件核对。

## 挂载数据运行

镜像默认以用户 `10001` 运行。挂载可写的工作目录保存配置、输入和结果，挂载
缓存目录保存下载来源和已准备的 motif 库。使用宿主机用户运行可保持挂载文件可写：

```bash
mkdir -p data results cache
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/results:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
```

原生工具和流程运行时已安装在镜像中，无需挂载工具 prefix，也无需在容器内运行
`bootstrap`。将 `/cache` 放在持久存储中，已校验下载和已准备的 motif 库可继续用于
后续命令。

使用 `/work` 中的配置运行分析：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/results:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  identify --config /work/analysis.yml
```

典型小型任务可在分析配置中使用 `threads: 4`。在 `docker run` 上设置 `--cpus`
和 `--memory`，使容器符合宿主机资源预算。例如：

```bash
docker run --rm --cpus 4 --memory 64g \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/results:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  identify --config /work/analysis.yml
```

小型规划、catalog、导出和 motif 检查可在 8 GB 内存内运行。基因组索引和完整
转录组分析需要 64 GB 或更多内存；可随时用 `docker stats` 查看容器资源。

## 参考数据与 Auto-build

参考数据库和 Auto-build 来源文件不放入镜像。挂载缓存即可持久保存已校验的下载：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/results:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out /work/human-rt-stop \
  --download
```

从已验证缓存离线构建参考：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/results:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out /work/human-rt-stop \
  --build \
  --offline
```

构建会生成 `/work/human-rt-stop/public-reference.zip`。在分析配置的
`reference.mode: custom` 和 `reference.bundle` 中引用该文件。

## CISBP-RNA motif 库

CISBP-RNA 库在 `/cache` 中按需准备。从
[官方批量下载页面](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) 下载
CISBP-RNA 2.00 的 RBP 信息和 PWMs，然后准备库：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/cisbp:/data:ro" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  motif-library prepare \
  --species human \
  --source-dir /data/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

AME 和 FIMO 使用已准备的缓存。仅运行 STREME 时不需要 motif 库：

```bash
glycornascout tool ... --motif --motif-methods streme
```

## 容器与 wheel

两种分发方式提供相同的 CLI、Python API、13 个流程 catalog、原生运行时和结果
格式。wheel 用于直接安装到 Python 环境；容器包含同一 package，并在固定的
Linux x86-64 环境中预装原生工具和运行时。

正式 v0.1.1 wheel 是镜像的 parity 基线。镜像验收会逐文件比较已安装 package 与
该 wheel 中的内容。

## 镜像检查

```bash
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 identify --help
```

`doctor --json` 报告 Python 运行时、已安装的原生工具、bootstrap 回执和可选的
motif 库状态。`catalog --json` 列出全部 13 个流程。

## 软件清单

镜像在以下路径保存软件清单：

```text
/home/glycornascout/.local/share/glycornascout-container-manifest.json
```

清单记录 package 来源、Python 发行包、Conda package 的版本与许可证、系统
package 版本、原生工具的版本与校验值，以及镜像中不含参考数据库或 CISBP-RNA
资产的状态。

## 从源码构建

从干净的 v0.1.1 发布源码构建 package wheel，再叠加当前工作树的 Docker 构建文件：

```bash
SOURCE_COMMIT=19bd7e24d3d215db6e266361413a5a1da710d702
CONTEXT_DIR="$(mktemp -d)"
git archive "$SOURCE_COMMIT" | tar -x -C "$CONTEXT_DIR"
cp Dockerfile .dockerignore "$CONTEXT_DIR/"
rm -rf "$CONTEXT_DIR/docker"
cp -R docker "$CONTEXT_DIR/docker"

docker build \
  --build-arg PACKAGE_VERSION=0.1.1 \
  --build-arg PACKAGE_COMMIT="$SOURCE_COMMIT" \
  --build-arg EXPECTED_WHEEL_SHA256=2913629bca8755ac2c3c18450bacd32d14bac90599260107ea779b675df02475 \
  --build-arg IMAGE_REVISION="$(git rev-parse HEAD)" \
  -t glycornascout:local "$CONTEXT_DIR"
```

builder 会校验生成的 wheel SHA-256 与 GitHub Release 的 v0.1.1 正式 wheel 一致，再把
它安装到 `/opt/glycornascout-venv`。镜像仅针对 Linux x86-64 构建。
