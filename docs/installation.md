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
runtime, its Python sources, the public catalog of twelve literature workflows
plus General Pipeline, and packaged helper binaries.

## Install the release candidate

GitHub Releases is the official installation channel. It provides the versioned
wheel, source distribution, `SHA256SUMS`, and source-bound release receipt.
PyPI and TestPyPI are not publication targets.

The current release candidate is `v0.1.1`, and its GitHub Release has not been
published yet. Use the current source checkout to build a preview wheel:

```bash
git clone https://github.com/QuaSiMoDooooo/glycornascout.git
cd glycornascout
python -m pip install --upgrade pip build
python -m build --wheel
python -m pip install dist/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
glycornascout --help
```

The wheel tag is `py3-none-manylinux_2_39_x86_64`, and package metadata requires
Python `>=3.11,<3.14`. Keep the package inside a virtual environment or another
isolated Python environment.

After the `v0.1.1` Release is published, download its assets from
[GitHub Releases](https://github.com/QuaSiMoDooooo/glycornascout/releases) and
install the downloaded wheel:

```bash
gh release download v0.1.1 \
  --repo QuaSiMoDooooo/glycornascout \
  --pattern glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
```

The release receipt binds the wheel, sdist, version, Python requirement, and
source commit. `glycornascout-0.1.1-SHA256SUMS` lets users verify the downloaded
files before installation:

```bash
sha256sum -c glycornascout-0.1.1-SHA256SUMS
```

Earlier `0.1.0` preview wheels hosted under Pages were built from an older
12-workflow source revision and included old bundled motif resources. They are
not the current 13-workflow candidate. If such a wheel is installed, replace
it with the wheel from the `v0.1.1` GitHub Release, or with the source preview
above before publication. Check the public catalog after upgrading:

```bash
glycornascout catalog --json
```

The current catalog contains 13 public workflows, including `General Pipeline`.

CISBP-RNA 2.00 motif libraries are optional external resources and are not
shipped in the wheel or sdist. To use AME or FIMO, download Build 2.00 RBP info
and PWMs from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page
and prepare the library locally:

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

The source can be the official merged ZIP or its extracted directory. The
prepared cache is content-addressed and failures do not replace a valid
existing library. STREME-only motif analysis runs without a library by passing
`--motif-methods streme`. See [Tools](tools.md) for precedence, API use, and
offline handling.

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
missing native tools and incomplete bootstrap receipts. Each failed required
row includes a remediation string. The optional `motif_resources` row reports
whether CISBP-RNA libraries are prepared and does not make the core doctor
check fail when absent.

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

A Bioconda recipe is an independent pending item and is not a GitHub Release installation channel. Until a recipe is accepted, create the Python environment and install the downloaded release wheel:

```bash
conda create -n glycornascout python=3.11
conda activate glycornascout
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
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
