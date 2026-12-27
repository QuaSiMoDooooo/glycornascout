# Docker

The GlycoRNAScout container packages the Python application, workflow runtime,
and native analysis tools in one Linux x86-64 image. It provides the 13
workflows, Python API, reference preparation, result export, and downstream
tools.

## Pull and pin

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 --help
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 catalog --json
```

The image is published with three tags:

- `0.1.1` for the release version.
- `latest` for the current stable release.
- `sha-<commit>` for the image build.

Inspect the registry digest and pin it for reproducible runs:

```bash
docker buildx imagetools inspect ghcr.io/quasimodooooo/glycornascout:0.1.1
docker pull ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
IMAGE=ghcr.io/quasimodooooo/glycornascout@sha256:<digest>
```

The image uses Ubuntu 24.04 with glibc 2.39, Python 3.12 for the installed
package, and Python 3.11 for the native tool environment.

## Run an analysis

The image runs as user `10001`. Pass `--user "$(id -u):$(id -g)"` to run as
your host user and keep bind-mounted files writable. Mount input data read-only
at `/data`, a writable work directory at `/work`, and a persistent cache at
`/cache`.

Create a project directory with this layout:

```text
mouse-general/
  fastq/input-1_R1.fastq.gz
  references/mouse-general/public-reference.zip
  work/analysis.yml
  cache/
```

The configuration refers to the mounted container paths. `/data` holds inputs,
`/work` holds the configuration and results, and `/cache` holds reusable data.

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

Run from `mouse-general/`. Pull, inspect, and execute in one sequence:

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

Results are written to `/work/results/mouse-general` inside the container,
which is `mouse-general/work/results/mouse-general` on the host. Replace the
reference ZIP and FASTQ paths with your own files mounted under `/data`; keep
the configuration pointed at those container paths. The `custom` bundle can
come from `reference --build` or a reference package you prepared from source
files.

Small planning, catalog, export, and motif checks can start with 8 GB of
memory. Genome indexing and full transcriptome analyses can require 64 GB or
more. Monitor the container with `docker stats`.

## Reference data and Auto-build

Reference databases and Auto-build sources are stored in the mounted `/cache`.
Download the official sources and build offline from the verified cache:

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

The build writes `/work/human-rt-stop/public-reference.zip`. Mount that file
under `/data` and use it with `reference.mode: custom` and
`reference.bundle`, as in the General Pipeline example above.

## CISBP-RNA motif library

Download the CISBP-RNA 2.00 RBP information and PWMs from the official
[bulk downloads page](https://cisbp-rna.ccbr.utoronto.ca/bulk.php). Mount the
official ZIP read-only and prepare the human library in `/cache`:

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

AME and FIMO read the prepared library from the same `/cache`. Run them on a
completed result directory:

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

STREME-only analysis runs in a fresh `/cache` and needs no motif library:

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

## Image checks

```bash
docker run --rm "$IMAGE" doctor --json
docker run --rm "$IMAGE" catalog --json
docker run --rm "$IMAGE" identify --help
```

`doctor --json` reports the Python runtime, installed native tools, bootstrap
install record, and optional motif-library status. `catalog --json` lists all 13
workflows.
