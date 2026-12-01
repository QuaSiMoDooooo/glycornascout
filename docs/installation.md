# Installation

## PyPI

```bash
python -m pip install glycornascout
```

## Conda

The package is distributed through Bioconda after the first accepted recipe.
Until then, install the Python package in a Conda environment that contains the
native tools:

```bash
mamba create -n glycornascout -c conda-forge -c bioconda \
  python=3.11 blast bowtie bowtie2 samtools snakemake-minimal viennarna meme
mamba activate glycornascout
pip install glycornascout
```

## Container

```bash
docker build -t glycornascout .
docker run --rm glycornascout doctor
```

## Native runtime

The package expects the validated GlycoRNA runtime at a known location:

```bash
export GLYCORNASCOUT_RUNTIME=/mnt/raid/wutian/project/GlycoRNA_webserver
export GLYCO_PIPELINE_ROOT=/mnt/raid/wutian/project/GlycoRNA_pipeline
glycornascout doctor
```

The runtime check covers the Web server package, unified workflow registry and
available external programs.

## Development install

```bash
git clone https://github.com/example/glycornascout
cd glycornascout
python -m venv .venv
. .venv/bin/activate
pip install -e ".[dev,docs,workflows]"
pre-commit install
```
