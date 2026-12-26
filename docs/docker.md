# Docker

The GlycoRNAScout container packages the Python application, the native
workflow runtime, and the command-line analysis tools in one Linux x86-64
image. It supports the same 13 workflows, Python API, reference preparation,
result export, and downstream tools as the wheel.

Use the container when you want a reproducible runtime without running
`glycornascout bootstrap` on the host.

## Pull and verify

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
```

The image is published with three tags:

- `0.1.1` for the release version.
- `latest` for the current stable release.
- `sha-<commit>` for the image build commit.

Pin a digest in production:

```bash
docker pull ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
```

The image uses Ubuntu 24.04, glibc 2.39, Python 3.11 in the tool environment,
and Python 3.12 for the installed `glycornascout` package. The package payload
is built from the v0.1.1 source and verified against the official GitHub
Release wheel during image validation.

## Run with mounted data

The image runs as user `10001`. Mount a writable work directory for configs,
inputs, and results, and a cache directory for downloaded sources and prepared
motif libraries. Run as your host user to keep bind-mounted files writable:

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

The native tools and workflow runtime are already installed in the image. You
do not need to mount the tool prefix or run `bootstrap` inside the container.
Keep `/cache` on persistent storage so verified downloads and prepared motif
libraries remain available to later commands.

Run an analysis from a configuration in `/work`:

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

Use `threads: 4` in the analysis configuration for a typical small job. Set
`--cpus` and `--memory` on `docker run` so the container fits the host budget.
For example:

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

Small planning, catalog, export, and motif checks fit in 8 GB. Genome indexing
and full transcriptome analyses need 64 GB or more; monitor the container with
`docker stats`.

## Reference data and Auto-build

Reference databases and Auto-build source files stay outside the image. Mount
the cache to persist verified downloads:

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

Build the reference offline from the verified cache:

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

The build writes `/work/human-rt-stop/public-reference.zip`. Pass that file to
an analysis configuration under `reference.mode: custom` and
`reference.bundle`.

## CISBP-RNA motif libraries

CISBP-RNA libraries are prepared on demand in `/cache`. Download the official
CISBP-RNA 2.00 RBP information and PWMs from the
[bulk downloads page](https://cisbp-rna.ccbr.utoronto.ca/bulk.php), then prepare
the library:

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

AME and FIMO use the prepared cache. STREME-only analysis runs without a
motif library:

```bash
glycornascout tool ... --motif --motif-methods streme
```

## Container and wheel

Both distribution paths expose the same CLI, Python API, 13 workflow catalog,
native runtime, and result formats. The wheel is the direct installation path
for Python environments. The container includes the same package and adds the
installed native tools and runtime in a fixed Linux x86-64 environment.

The official v0.1.1 wheel is the parity baseline. During image validation,
every installed package file is compared with the files in that wheel.

## Image checks

Run these commands to check an image:

```bash
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 identify --help
```

`doctor --json` reports the Python runtime, installed native tools, bootstrap
receipt, and optional motif library status. `catalog --json` lists all 13
workflows.

## Software inventory

Each image contains a software inventory at:

```text
/home/glycornascout/.local/share/glycornascout-container-manifest.json
```

The inventory records package provenance, Python distributions, Conda package
versions and licenses, system package versions, native tool versions and
checksums, and the absence of reference databases or CISBP-RNA assets in the
image.

## Build from source

Build the package wheel from the clean v0.1.1 release source, then overlay the
Docker build files from the current checkout:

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

The builder verifies that the wheel SHA-256 matches the official v0.1.1 GitHub
Release wheel, then installs it into `/opt/glycornascout-venv`. The image is
built for Linux x86-64.
