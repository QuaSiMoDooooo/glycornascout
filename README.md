# GlycoRNAScout

GlycoRNAScout is an independently installable Python package for reproducible
glycoRNA, cell-surface RNA and ER-RNA analysis. It provides a command-line
interface and Python API for twelve literature workflows and General Pipeline
(13 public workflows), reference auto-build, result export, BLAST, RNA
secondary-structure comparison, and site-level or RNA-level motif analysis.

The package does not require the GlycoRNA Web application, MongoDB, a Web
runtime checkout, or an adjacent pipeline working tree. A pinned native
workflow runtime is included in the wheel. Native programs and R analysis
dependencies are prepared in an isolated prefix by the `bootstrap` command.

## Install

GitHub Releases is the official distribution channel for versioned wheels,
source distributions, checksum manifests, and source-bound release receipts.
PyPI and TestPyPI are not publication targets for this package.

The current official release is `v0.1.1`. Download its assets from
[Releases](https://github.com/QuaSiMoDooooo/glycornascout/releases), verify the
checksums, and install the downloaded wheel:

```bash
gh release download v0.1.1 \
  --repo QuaSiMoDooooo/glycornascout \
  --pattern glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl \
  --pattern glycornascout-0.1.1.tar.gz \
  --pattern glycornascout-0.1.1-SHA256SUMS \
  --pattern glycornascout-0.1.1-release-receipt.json
sha256sum -c glycornascout-0.1.1-SHA256SUMS
python -m pip install ./glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl
glycornascout bootstrap --execute
glycornascout doctor
```

The release artifact is tagged `py3-none-manylinux_2_39_x86_64` and requires
Linux x86-64, glibc 2.39 or newer, and Python 3.11 through 3.13. `pip` rejects
unsupported platforms and Python versions outside `>=3.11,<3.14` before native
execution.

The first bootstrap requires network access to configured Conda channels. Its
default prefix is `~/.local/share/glycornascout`. Set
`GLYCORNASCOUT_TOOL_PREFIX` before installing or bootstrapping to use another
prefix. On Linux x86-64 the primary environment is installed from a packaged
explicit package lock, so bootstrap does not solve the large dependency graph
again. A completed prefix can be reused without network access:

```bash
glycornascout bootstrap --offline --execute
glycornascout doctor --json
```

The wheel uses a bounded cache for its packaged runtime:
`GLYCORNASCOUT_HOME`, then `$XDG_CACHE_HOME/glycornascout`, then
`~/.cache/glycornascout`. The runtime is materialized once and checked against
the inventory shipped in the package.

The Linux x86-64 container includes the package and native tools:

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
```

See the [Docker guide](https://quasimodooooo.github.io/glycornascout/latest/docker/)
for mounts, Auto-build caches, motif libraries, and image verification.

## Quick start

Verify the wheel immediately with the packaged real WGA public result:

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

This needs no native tools, Web checkout, MongoDB, reference download or network
access and must export 39 candidates. The full FASTQ path follows.

Build a source-only reference for the selected workflow and scientific species.
The first build downloads the original database files and compiles a reusable
reference package; its bandwidth, disk and runtime cost is substantially
larger than later analyses:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

The build writes `references/mouse-wga/public-reference.zip` and
`source-download.json`. Create `analysis.yml` using that generated bundle:

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
samples:
  - sample_id: pMN_Input
    condition: Input
    group: pMN
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: /data/results/pmn
threads: 32
execute: true
```

Plan first, then run in the same output directory:

```bash
glycornascout identify --config analysis.yml --dry-run
glycornascout identify --config analysis.yml
```

The same analysis from Python:

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout()
result = client.identify(load_analysis_config("analysis.yml"))
print(result.candidates)
print(result.report)
```

`GlycoRNAScout()` discovers the bundled runtime. Passing an external path is a
development-only override and is not required by third-party users.

`reference.mode: prepared` is reserved for references already staged by the
original Web application. The wheel does not contain those external reference
payloads, so clean third-party installations must use a generated
`custom` bundle, an existing local `custom root`, or `auto-build`.

## References

The twelve literature workflows have a tested planning path for the seven
registered core species: human, mouse, rat, zebrafish, fruit-fly, yeast and
Arabidopsis, giving 84 native workflow/species reference combinations.
General Pipeline also accepts custom and auto-build references for non-core
species; its prepared mode remains limited to the seven core species.

```bash
glycornascout reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out references/human-rt-stop \
  --build
```

`reference` is a pure planning command by default. `--write-template`,
`--download` and `--build` enter execution. `--spec` accepts an explicit source
YAML. `--offline` forbids species-resolution and source-network access and
requires either `--spec` or a previously written
`<out>/auto-build.yml` plus a verified local cache.

Custom and auto-build reference modes are the supported third-party routes.
`prepared` is a Web-integration compatibility mode and requires references
that the Web deployment has already staged. Surface-FISHseq, MERR HRP-seq,
AMOUR, SCOOPS-seq, GalNAz-ONT glycoRNA profiling and General Pipeline can plan
non-core Ensembl references directly. Cross-database workflows use a complete
explicit source specification for non-core species. The
[bilingual reference guide](https://quasimodooooo.github.io/glycornascout/latest/reference-auto-build/)
documents validated species, workflow roles, coordinate contracts and
recoverable missing-source cases.

## Tools

```bash
glycornascout tool \
  --result results/wga-glycorna \
  --rna-id URS000062D1CA_10090 \
  --blast \
  --query query.fa \
  --out blast-result
```

```bash
glycornascout tool \
  --result results/wga-glycorna \
  --rna-id URS000062D1CA_10090 \
  --secondary-structure \
  --sequence-scope reference \
  --query query.fa \
  --out structure-result
```

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --out rna-motif-result
```

The default secondary-structure scope is `candidate`, which uses the exact
candidate sequence. Use `--sequence-scope reference` when the intended target
is the complete representative RNA from the bound task reference.

### Motif libraries

CISBP-RNA 2.00 motif data are external resources and are not bundled in the
wheel or sdist. Download RBP info and PFMs for Build 2.00 from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page,
then prepare a species library locally from the merged ZIP or its extracted
directory:

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

The default cache follows `GLYCORNASCOUT_HOME`, `$XDG_CACHE_HOME/glycornascout`,
or `~/.cache/glycornascout`; `--cache-root` overrides the base. AME and FIMO
require a prepared library or an explicit `--motif-resource-dir`, which takes
priority over the cache. STREME-only analysis needs no library:

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-methods streme \
  --out rna-motif-streme
```

Missing or invalid libraries fail before the Motif output directory is
created. `glycornascout doctor` reports the optional library cache separately;
an absent or invalid optional library does not fail the core environment
checks. Analysis and bootstrap never download CISBP-RNA automatically.

## Documentation

```bash
python -m pip install -e ".[docs]"
mkdocs serve
```

The public site provides:

- English pages at `https://quasimodooooo.github.io/glycornascout/`;
- the current release at `/latest/`;
- immutable release pages at `/<version>/`;
- Chinese pages under `/zh/`, with language switching on every page.

Main-branch builds update the development version only. A version tag runs
the release gate, publishes the source-bound GitHub Release, and only then
updates the matching stable documentation and `latest`. Existing tags are
checked before any release action; never push tags with `git push --tags`.

## Development

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -e ".[dev,docs,workflows]"
pytest
```

See `docs/testing.md` for the complete verification commands and
`docs/architecture.md` for execution boundaries and provenance.

## License

MIT. See `LICENSE`.
