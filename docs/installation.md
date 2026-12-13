# Installation

## Requirements

- Linux on x86-64 with glibc 2.39 or newer.
- Python 3.11 through 3.13. Python 3.10 is rejected during installation because
  the bundled scientific runtime uses the Python 3.11 `hashlib.file_digest` API.
- A writable user cache and analysis output directory.
- A Conda-compatible solver (`micromamba`, `mamba` or `conda`) for the first
  native-tool bootstrap.
- Network access during the first dependency bootstrap and while downloading
  reference sources.

The release artifact is tagged `py3-none-manylinux_2_39_x86_64`. `pip` therefore
rejects unsupported platforms before native tool execution.

The package does not require GlycoRNA_webserver, GlycoRNA_pipeline, MongoDB or
the Web application runtime. The wheel contains the pinned native workflow
runtime, its Python sources, the twelve-workflow registry and packaged helper
binaries.

## Install the reviewed candidate

```bash
python -m pip install --upgrade pip
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout --help
```

The Python dependencies declared by the package are installed by `pip`. Keep
the package inside a virtual environment or another isolated Python
environment.

PyPI publication is a later release action. Until that action completes, the
deployed `0.1.0` and `latest` pages are the reviewed installation channel. The
Pages exporter rewrites the version-level URL shown above to the immutable
commit-scoped candidate directory for the exact artifact set, so the copied
command identifies one source revision even when `0.1.0` is rebuilt. The same
candidate directory also publishes the matching source distribution:

```text
https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0.tar.gz
```

The version-level path remains available as a compatibility receipt. Public
release pages use `assets/dist/0.1.0/<source-commit>/` for installation.

## Prepare native tools

The first environment preparation creates the default prefix and runs `doctor`
after installation:

```bash
glycornascout bootstrap --execute
glycornascout doctor --json
```

The default prefix is:

```text
~/.local/share/glycornascout
```

On the supported Linux x86-64 platform, the wheel installs its primary tools
from `environment-linux-64.lock`, an explicit package lock. This avoids a large
runtime dependency solve and pins every Conda package URL. The packaged
`environment.yml` remains an editable template; `--environment-file` selects a
custom YAML or explicit lock.

Bootstrap lifecycle metadata is kept in a hidden sibling directory named after
the prefix, rather than inside the Conda environment root. This keeps a new
prefix acceptable to every supported solver and leaves `conda-meta` under the
ownership of Conda.

To choose another location, set `GLYCORNASCOUT_TOOL_PREFIX` consistently for
bootstrap, analysis and doctor checks:

```bash
export GLYCORNASCOUT_TOOL_PREFIX="$HOME/.local/share/glycornascout-production"
glycornascout bootstrap --execute
```

The bootstrap recipe includes the external sequence-processing programs, MEME
suite, ViennaRNA, Snakemake, STAR/HISAT2/Kallisto/RSEM, DESeq2, edgeR and
limma. It also installs CD-HIT 4.8.1 for site-level motif clustering. Salmon
1.10.0 and the Bowtie2 2.4.4 environment used by GlycoRNA RT-stop
mapping are installed into separate, versioned prefixes because their pinned
native library requirements conflict with the primary tool environment. The
bootstrap receipt records all three prefixes, recipes and executable hashes.

Review the commands without changing the environment:

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
```

`--write-script` does not execute the plan. Run `bash bootstrap.sh` when the
reviewed commands are acceptable.

## Reuse or recover

Repeat the bootstrap after an interrupted download:

```bash
glycornascout bootstrap --execute
```

An existing environment is updated in place. A successful repeat does not
create a second environment.

When every required environment is already complete, use offline reuse:

```bash
glycornascout bootstrap --offline --execute
glycornascout doctor --json
```

Offline bootstrap does not invoke a solver when the prefix is complete. If a
package is missing, it fails closed rather than silently mixing an incomplete
prefix with the active Python environment.

Use `doctor` to distinguish missing Python imports, bundled-runtime problems,
missing native tools and incomplete bootstrap receipts. Each failed row includes
a remediation string.

When `GLYCORNASCOUT_TOOL_PREFIX` contains `bin/python`, runtime discovery binds
the native Python executable to that same prefix unless
`GLYCORNASCOUT_PYTHON` explicitly overrides it. `doctor` runs that interpreter
and verifies the `RNA` module, so a wheel process running under another Python
version cannot silently mix incompatible native modules.

## Runtime cache

The packaged workflow runtime is materialized below the first writable setting:

1. `GLYCORNASCOUT_HOME`
2. `$XDG_CACHE_HOME/glycornascout`
3. `~/.cache/glycornascout`

The runtime cache is content-addressed by the manifest shipped in the wheel.
Deleting an incomplete cache is safe; the next operation materializes and
verifies it again. Do not edit files inside a completed cache.

## Optional environment variables

| Variable | Purpose |
| --- | --- |
| `GLYCORNASCOUT_TOOL_PREFIX` | Native-tool prefix used by bootstrap and analysis |
| `GLYCORNASCOUT_HOME` | Root of the packaged-runtime cache |
| `GLYCORNASCOUT_PYTHON` | Explicit override for the native Python interpreter |
| `GLYCORNASCOUT_RUNTIME` | Development-only explicit Web runtime root |
| `GLYCO_PIPELINE_ROOT` | Development-only adjacent pipeline root |

Third-party installations should not set `GLYCORNASCOUT_RUNTIME` or
`GLYCO_PIPELINE_ROOT`. Those variables exist for development comparisons
against the Web implementation. If an explicit runtime is requested but is
invalid, the package reports an error; it never falls back silently to bundled
or cached sources.

## Conda package

A Bioconda recipe is intended for a later release. Until that package is
accepted, install the wheel inside the Python environment and let `bootstrap`
prepare native tools:

```bash
conda create -n glycornascout python=3.11
conda activate glycornascout
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout bootstrap --execute
```

## Container

The source distribution includes a Dockerfile for development checks:

```bash
docker build -t glycornascout .
docker run --rm glycornascout doctor
```

The container must still have a writable tool prefix and network access for the
first bootstrap. Mount `GLYCORNASCOUT_TOOL_PREFIX` and
`GLYCORNASCOUT_HOME` as persistent volumes when reusing an environment.

## Development installation

```bash
cd /path/to/glycornascout
python -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev,docs,workflows]"
pytest
```

For the complete release checks, see [Testing](testing.md) and
[Release process](release.md).
