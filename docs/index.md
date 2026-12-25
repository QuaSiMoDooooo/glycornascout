# GlycoRNAScout

Analyze glycoRNA, cell-surface RNA, and ER-RNA from FASTQ files with the CLI
or Python API. Choose one of 12 published workflows or use General Pipeline
for RNA-level enrichment or abundance.

Build a reference for your species or use a compatible local reference.
Explore candidate and evidence tables, RNA annotations, and reports.
Use BLAST, RNA secondary structure, or motif analysis to examine selected
sequences. For your first analysis, follow the [quick start](quickstart.md).

## Install and verify

Download the `v0.1.1` files from GitHub Releases. Verify the downloads,
install the wheel, and prepare the analysis tools.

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
glycornascout doctor --json
```

See [Installation](installation.md) for platform requirements, optional Motif
resources, and runtime preparation.

The first bootstrap prepares native programs and R libraries in an isolated
prefix. Later runs can reuse a complete prefix with
`glycornascout bootstrap --offline --execute`.

## Explore the package

```bash
glycornascout catalog --route site
glycornascout catalog --route rna --json
glycornascout --help
```

Start with [Installation](installation.md) and [Quick start](quickstart.md).
Use the [workflow selection guide](workflows/index.md) to match the workflow to
the capture chemistry and native evidence unit.

## Main capabilities

| Capability | Entry point |
| --- | --- |
| Full FASTQ identification | `glycornascout identify` / `GlycoRNAScout.identify()` |
| Reference planning and auto-build | `glycornascout reference` / `reference_build()` |
| Result export | `glycornascout export` / `export()` |
| BLAST | `glycornascout tool --blast` / `blast()` |
| RNA secondary structure | `glycornascout tool --secondary-structure` / `secondary_structure()` |
| Site-level and RNA-level motif analysis | `glycornascout tool --motif` / `motif()` |
| Optional CISBP-RNA motif library preparation | `glycornascout motif-library prepare` / `prepare_motif_library()` |
| Runtime diagnosis | `glycornascout doctor` / `doctor()` |

The native workflow registry is pinned in the wheel. Planning is separated from
execution: dry-run writes only `config.json` and `effective.json`, while an
executing command verifies inputs and runtime dependencies before creating or
publishing the declared output.

## Data and reproducibility

Reference plans bind workflow, species, assembly, database release, source
identity, file role and checksum. Downloaded originals, compiled references and
the public ZIP have separate identities. Source caches are reused only when
their origin and observed checksum still match.

Auto-build planning covers all twelve workflows for human, mouse, rat,
zebrafish, fruit-fly, yeast and Arabidopsis. Non-core species are supported
through official Ensembl planning for the five Ensembl-only workflows, or
through a complete explicit source YAML for cross-database workflows.

## Troubleshooting

Use [Troubleshooting](troubleshooting.md) for:

- a missing bootstrap solver;
- failed or interrupted downloads;
- native-tool version mismatches;
- invalid explicit runtimes;
- offline planning and cache errors;
- output directories left by failed or interrupted runs.

## Documentation channels

The public documentation keeps three distinct channels:

- [latest](https://quasimodooooo.github.io/glycornascout/latest/) follows the
  latest published GitHub Release;
- [dev](https://quasimodooooo.github.io/glycornascout/dev/) is the preview
  built from the `main` branch;
- `/<version>/` is the immutable page set for its matching published release.

The root site redirects to `latest`. Chinese pages use the same channel under
`/zh/`, so the release and preview URLs have matching bilingual routes.
