# GlycoRNAScout

Analyze glycoRNA, cell-surface RNA, and ER-RNA sequencing data from FASTQ files
through the GlycoRNAScout CLI or Python API. Use General Pipeline for RNA-level
enrichment or abundance studies, or choose one of 12 published workflows for
its original experimental design and statistical evidence.

GlycoRNAScout runs on Linux x86-64 with glibc 2.39 or newer and Python 3.11
through 3.13. Install the `v0.1.1` wheel from
[GitHub Releases](https://github.com/QuaSiMoDooooo/glycornascout/releases), then
follow the [installation guide](docs/installation.md) for the download,
optional checksum verification, bootstrap, and `doctor` checks.

## Start here

After installation, verify the wheel and read a result without FASTQ files,
reference downloads, or native tools:

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

The export contains 39 candidates from the packaged WGA public result. Continue
with the [quick start](docs/quickstart.md) for the installed-wheel check and the
FASTQ analysis path.

## Container

A Linux x86-64 container includes GlycoRNAScout, the workflow runtime, and the
native tools:

```bash
docker pull ghcr.io/quasimodooooo/glycornascout:0.1.1
docker run --rm ghcr.io/quasimodooooo/glycornascout:0.1.1 doctor --json
```

See the [Docker guide](docs/docker.md) for mounted data and cache directories,
resource limits, Auto-build, and CISBP-RNA library preparation.

## Choose a workflow

- Use [General Pipeline](docs/workflows/general-pipeline.md) for new RNA-level
  enrichment comparisons (`input` versus `enriched`) or Input-only abundance
  detection. Its default preprocessing performs no trimming or UMI capture.
- Use one of the 12 literature workflows when your experiment matches its
  capture or enrichment method, sample design, and original statistical
  evidence. The
  [selection guide](docs/workflows/index.md) lists each workflow.

`glycornascout catalog --json` reports each workflow's stable `public_id` and
human-readable `display_name`. The CLI `--workflow` option and the YAML
`workflow` field accept either exact value. Run records use the public ID.

## Run a FASTQ analysis

1. Select the workflow and species name.
2. Let GlycoRNAScout obtain and process the required official source files with
   `glycornascout reference --build`, or point `analysis.yml` to a compatible
   local `custom` root or bundle.
3. Write `analysis.yml` with the reference, samples, and parameters.
4. Plan and run with `glycornascout identify`.
5. Inspect and export the result, then run BLAST, RNA secondary-structure, or
   motif analysis from the result.

The following example uses the verified two-library mouse WGA dataset. Replace
the FASTQ and reference paths with your files:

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
    replicate: "1"
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: results/pmn-wga
threads: 8
execute: true
```

Plan first, then run in the same output directory:

```bash
glycornascout identify --config analysis.yml --dry-run
glycornascout identify --config analysis.yml
```

Completed runs provide candidate and evidence tables, QC, RNA annotations, an
RNA distribution, an HTML report, and native results. Use
`glycornascout export` to create stable TSV or JSON downloads.

The same analysis from Python:

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout()
result = client.identify(load_analysis_config("analysis.yml"))
print(result.candidates)
print(result.report)
repository = client.results(result.job_directory)
print(repository.candidates()[0]["candidate_id"])
```

`result.candidates` and `result.report` are file paths. Use
`client.results(...)` to read candidate rows, annotations, distributions, and
exported files.

## References

The 12 literature workflows cover the seven registered core species: human,
mouse, rat, zebrafish, fruit-fly, yeast, and Arabidopsis. General Pipeline adds
the same seven core species. Other species can use `custom` references or the
[Auto-build](docs/reference-auto-build.md) routes that support official Ensembl
sources.

Let GlycoRNAScout obtain and process the required official source files before
the first analysis:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

The build writes `public-reference.zip`. Use it in `analysis.yml` with
`reference.mode: custom` and `bundle:`. The ZIP is a source-only reference
package containing reference inputs and annotations; each analysis prepares
the tool indices it needs. Later analyses can reuse the bundle.
Reference builds and full FASTQ analyses vary widely in CPU, memory, disk, and
runtime with the workflow, species, reference, and libraries. The
[quick start](docs/quickstart.md) includes one recorded WGA resource case to
show the scale.

`reference.mode: prepared` is available only when a compatible reference has
already been staged by the GlycoRNA Web application. In a clean installation,
use `custom` or `auto-build`.

## Tools

Use the [Tools guide](docs/tools.md) for result-linked BLAST, RNA
secondary-structure comparison, and site- or RNA-level motif analysis. The
[result-linked tools tutorial](docs/tutorials/tools.md) shows how to select a
candidate sequence or the complete representative RNA from a completed task.

CISBP-RNA 2.00 motif data are optional external resources. AME and FIMO use a
locally prepared species library:

```bash
glycornascout motif-library prepare \
  --species human \
  --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

Download Build 2.00 RBP info and PWMs from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page.
STREME-only analysis (`--motif-methods streme`) needs no motif library.

## Documentation

Stable documentation is published at `latest` with each GitHub Release:

- [English](https://quasimodooooo.github.io/glycornascout/latest/)
- [中文](https://quasimodooooo.github.io/glycornascout/latest/zh/)

The newest documentation revisions are available in the `dev` channel:

- [English](https://quasimodooooo.github.io/glycornascout/dev/)
- [中文](https://quasimodooooo.github.io/glycornascout/dev/zh/)

## Development

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -e ".[dev,docs,workflows]"
pytest
```

See [Testing](docs/testing.md), [Architecture](docs/architecture.md), and
[Contributing](docs/contributing.md).

## License

MIT. See [LICENSE](LICENSE).
