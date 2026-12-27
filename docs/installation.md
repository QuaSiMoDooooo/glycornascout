# Installation

Install the `v0.1.1` wheel to use the GlycoRNAScout CLI or Python API. The
packaged example, `export`, `catalog`, and dry-run planning work immediately.
Run `bootstrap`, then `doctor`, when you are ready for FASTQ analysis or a
downstream tool that invokes native programs.

## Requirements

- Linux x86-64 with glibc 2.39 or newer.
- Python 3.11 through 3.13.
- A writable cache directory and analysis output directory.
- `micromamba`, `mamba`, or `conda` for the first native-tool setup.
- Network access for the first tool setup and for reference downloads.

The wheel tag is `py3-none-manylinux_2_39_x86_64`, and package metadata
requires Python `>=3.11,<3.14`. Install the wheel in a virtual environment or
another isolated Python environment.

<a id="install-release"></a>
<a id="install-the-current-release"></a>

## Install the release

GitHub Releases is the installation channel for GlycoRNAScout. Download the
wheel from the
[v0.1.1 release](https://github.com/QuaSiMoDooooo/glycornascout/releases/tag/v0.1.1).

### Shortest install

Download `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`, then install
it and check the CLI:

```bash
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
glycornascout --help
glycornascout catalog --json
```

The catalog contains 13 public workflows, including `General Pipeline`.

<a id="verify-downloads"></a>

### Verify downloads (optional)

For a scripted download with checksum verification, fetch the wheel, source
distribution, checksum file, and release verification record together:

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

The release verification record lists the checksums and source commit for the wheel and
source distribution, together with the version and Python requirement.

## Prepare native tools

Run these commands before the first FASTQ analysis or native downstream tool:

```bash
glycornascout bootstrap --execute
glycornascout doctor --json
```

By default, native tools are installed in `~/.local/share/glycornascout`.

??? note "What bootstrap installs"

    Bootstrap prepares a primary environment, a separate Salmon 1.10.0
    environment, and a Bowtie2 2.4.4 environment for GlycoRNA RT-stop mapping.
    The primary environment is installed from a packaged explicit package lock
    and includes sequence-processing programs, MEME suite, ViennaRNA,
    Snakemake, STAR, HISAT2, Kallisto, RSEM, DESeq2, edgeR, and limma. The
    tools use separate versioned install directories to avoid conflicting
    native library requirements.

To review the commands without changing the environment:

```bash
glycornascout bootstrap --json
glycornascout bootstrap --write-script bootstrap.sh
```

`--write-script` only writes the script. Run `bash bootstrap.sh` after reviewing
the commands.

`doctor` checks Python imports, the bundled runtime, the tool install directory
and bootstrap install record, reference selection, and each required native
executable and version. It exits with status 1 when a required check fails.
Each failed row includes a suggested fix.

The optional `motif_resources` row reports CISBP-RNA motif-library readiness
separately from the required environment checks. See
[Tools](tools.md#motif-library-preparation) for local motif-library
preparation. AME and FIMO use a prepared library; STREME-only analysis runs
without one.

<a id="reuse-recover"></a>

## Reuse or recover

Repeat the bootstrap after an interrupted download:

```bash
glycornascout bootstrap --execute
```

The command updates the existing tool install directory in place. When all
required environments are complete, reuse them offline:

```bash
glycornascout bootstrap --offline --execute
glycornascout doctor --json
```

Offline bootstrap reuses the existing verified environments without invoking
conda, mamba, or micromamba or accessing the network. If a required package is
missing, reconnect and run the online bootstrap before offline reuse.

## Runtime cache

The packaged workflow runtime is written below the first writable setting:

1. `GLYCORNASCOUT_HOME`
2. `$XDG_CACHE_HOME/glycornascout`
3. `~/.cache/glycornascout`

The cache is checked against the manifest shipped in the wheel. An incomplete
cache can be removed and recreated by the next command. Keep completed cache
files unchanged.

<a id="optional-environment-variables"></a>

## Environment variables

| Variable | Purpose |
| --- | --- |
| `GLYCORNASCOUT_TOOL_PREFIX` | Native-tool install directory (`prefix`) used by bootstrap, analysis, and `doctor` |
| `GLYCORNASCOUT_HOME` | Root of the packaged-runtime cache |
| `GLYCORNASCOUT_PYTHON` | Explicit override for the native Python interpreter |

Set `GLYCORNASCOUT_TOOL_PREFIX` consistently for bootstrap, analysis, and
`doctor`. When that install directory contains `bin/python`, runtime discovery
uses the same interpreter unless `GLYCORNASCOUT_PYTHON` overrides it. `doctor`
checks that interpreter and the `RNA` module.

## Container

The published Linux x86-64 container includes GlycoRNAScout, the workflow
runtime, and the native analysis tools:

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
```

Mount input data, a work directory, and a persistent cache for references and
motif libraries. See [Docker](docker.md) for run commands, mounts, Auto-build,
resource limits, and CISBP-RNA library preparation.

<a id="development-installation"></a>

## More help

For failed checks, download recovery, and output-directory conflicts, see
[Troubleshooting](troubleshooting.md).
