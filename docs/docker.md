# Docker

The GlycoRNAScout container packages the Python application, workflow runtime,
and native analysis tools in one Linux x86-64 image. It provides the same 13
workflows, Python API, reference preparation, result export, and downstream
tools as the wheel.

## Pull and check

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
```

The image is published with three tags:

- `0.1.1` for the release version.
- `latest` for the current stable release.
- `sha-<image-commit>` for the image build.

To pin an image digest, copy the digest reported on GHCR:

```bash
docker pull ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
```

The image uses Ubuntu 24.04 with glibc 2.39, Python 3.12 for the installed
package, and Python 3.11 for the native tool environment.

## Run with mounted directories

The image runs as user `10001`. Pass `--user "$(id -u):$(id -g)"` to run as
your host user and keep bind-mounted files writable. Mount input data read-only
at `/data`, a writable work directory at `/work`, and a persistent cache at
`/cache`:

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

The native tools and workflow runtime are preinstalled in the image. Keep
`/cache` on persistent storage so later commands reuse verified downloads,
reference sources, and prepared motif libraries.

Set `threads: 4` in the analysis configuration for a typical small job. Limit
the container with `--cpus` and `--memory` to fit the host budget. For example:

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

Small planning, catalog, export, and motif checks can start with 8 GB of
memory. Genome indexing and full transcriptome analyses can require 64 GB or
more. Monitor the container with `docker stats`.

## Reference data and Auto-build

Reference databases and Auto-build sources are stored in the mounted cache.
Download the official sources:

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

Build the reference offline from the verified cache:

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

The build writes `/work/human-rt-stop/public-reference.zip`. Use that file in
an analysis configuration under `reference.mode: custom` and
`reference.bundle`.

## CISBP-RNA motif library

Download the CISBP-RNA 2.00 RBP information and PWMs from the official
[bulk downloads page](https://cisbp-rna.ccbr.utoronto.ca/bulk.php). Prepare the
human library in `/cache` from the downloaded ZIP or extracted directory:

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

AME and FIMO use the prepared library. STREME analysis uses
`--motif-methods streme` and runs with an empty cache.

## Container and wheel

Both distributions provide the same CLI, Python API, 13-workflow catalog,
native runtime, and result formats. The wheel installs the package into a
Python environment and prepares native tools with `bootstrap`. The container
provides the package, workflow runtime, and native tools in a fixed Linux
x86-64 environment.

## Image checks

```bash
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 identify --help
```

`doctor --json` reports the Python runtime, installed native tools, bootstrap
receipt, and optional motif-library status. `catalog --json` lists all 13
workflows.
