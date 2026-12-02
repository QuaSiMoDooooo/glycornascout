# 安装

## PyPI

```bash
python -m pip install glycornascout
```

## Conda

首版 recipe 通过审核后，package 将通过 Bioconda 分发。在此之前，请在包含原生工具的 Conda 环境中安装 Python package：

```bash
mamba create -n glycornascout -c conda-forge -c bioconda \
  python=3.11 blast bowtie bowtie2 samtools snakemake-minimal viennarna meme
mamba activate glycornascout
pip install glycornascout
```

## 容器

```bash
docker build -t glycornascout .
docker run --rm glycornascout doctor
```

## 原生运行时

package 需要访问位于已知路径的已验收 GlycoRNA 运行时：

```bash
export GLYCORNASCOUT_RUNTIME=/mnt/raid/wutian/project/GlycoRNA_webserver
export GLYCO_PIPELINE_ROOT=/mnt/raid/wutian/project/GlycoRNA_pipeline
glycornascout doctor
```

运行环境检查覆盖 Web server package、统一流程注册表和可用的外部程序。

## 开发安装

```bash
cd /path/to/glycornascout
python -m venv .venv
. .venv/bin/activate
pip install -e ".[dev,docs,workflows]"
pre-commit install
```
