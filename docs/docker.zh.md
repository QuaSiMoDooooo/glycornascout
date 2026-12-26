# Docker

GlycoRNAScout 容器在 Linux x86-64 镜像中预装 Python 应用、流程运行时和原生分析
工具。它提供与 wheel 相同的 13 个流程、Python API、参考准备、结果导出和下游工具。

## 拉取与检查

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
```

镜像发布三个标签：

- `0.1.1`：对应发布版本。
- `latest`：当前稳定版本。
- `sha-<image-commit>`：对应镜像构建。

如需固定镜像 digest，请从 GHCR 获取 digest 后拉取：

```bash
docker pull ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
```

镜像基于 Ubuntu 24.04，glibc 为 2.39；安装的 package 使用 Python 3.12，原生工具
环境使用 Python 3.11。

## 挂载目录运行

镜像以用户 `10001` 运行。传入 `--user "$(id -u):$(id -g)"` 可以以宿主机用户运行，
并保持绑定目录可写。将输入数据只读挂载到 `/data`，将可写工作目录挂载到 `/work`，
将持久缓存挂载到 `/cache`：

```bash
mkdir -p data work cache
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/work:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  identify --config /work/analysis.yml
```

镜像已预装原生工具和流程运行时。将 `/cache` 放在持久存储中，后续命令可以继续使用
已校验的下载、参考来源和已准备的 motif 库。

典型小型任务可在分析配置中使用 `threads: 4`。通过 `docker run` 的 `--cpus` 和
`--memory` 限制容器资源，使其符合宿主机预算。例如：

```bash
docker run --rm --cpus 4 --memory 64g \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/data:/data:ro" \
  -v "$PWD/work:/work" \
  -v "$PWD/cache:/cache" \
  ghcr.io/quasimodooooo/glycornascout:0.1.1 \
  identify --config /work/analysis.yml
```

小型规划、catalog、导出和 motif 检查可从 8 GB 内存起步。基因组索引和完整转录组
分析可能需要 64 GB 或更多内存。可使用 `docker stats` 查看容器资源用量。

## 参考数据与 Auto-build

参考数据库和 Auto-build 来源保存在挂载的缓存中。下载官方来源：

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -e GLYCORNASCOUT_HOME=/cache \
  -v "$PWD/work:/work" \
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
  -v "$PWD/work:/work" \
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

从官方[批量下载页面](https://cisbp-rna.ccbr.utoronto.ca/bulk.php)获取
CISBP-RNA 2.00 的 RBP 信息和 PWMs，然后从下载的 ZIP 或解压目录在 `/cache` 中
准备 human 库：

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

AME 和 FIMO 使用已准备的库。STREME 分析使用 `--motif-methods streme`，在空缓存中
即可运行。

## 容器与 wheel

两种分发方式提供相同的 CLI、Python API、13 个流程的 catalog、原生运行时和结果
格式。wheel 将 package 安装到 Python 环境，并通过 `bootstrap` 准备原生工具；
容器在固定的 Linux x86-64 环境中提供同一 package、流程运行时和原生工具。

## 镜像检查

```bash
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 identify --help
```

`doctor --json` 报告 Python 运行时、已安装的原生工具、bootstrap 记录和可选的
motif 库状态。`catalog --json` 列出全部 13 个流程。
