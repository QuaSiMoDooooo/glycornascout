# Quick start

Run WGA glycoRNA profiling on two matched pMN libraries. For the FASTQ
walkthrough, have SRR27034834 (Input) and SRR27034830 (WGA) available locally.
You can also inspect the packaged example before running the analysis.

## 1. Install dependencies and native tools

GitHub Releases is the official installation channel. Download the `v0.1.1`
release assets, verify the checksums, and install the wheel:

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

`doctor` returns status 1 when any required component is missing. Resolve every
required `missing` or `invalid` row before starting a full FASTQ analysis.
The optional `motif_resources` row reports CISBP-RNA library availability
without failing the core environment check.

## 2. Verify the wheel with the packaged public result

The wheel includes the real 250,000-record WGA result described in
[the public example](examples/wga-pmn-real-subset.md). This smoke path needs no
Web checkout, MongoDB, native workflow, reference download or external tool:

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

The first command creates a new directory containing
`analysis/result/candidates.tsv`, `evidence.tsv` and
`candidate-annotations.json`. The export must contain 39 candidates. This
exactly exercises the installed wheel's CLI and result reader. The Python API
uses the same packaged files:

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
client.example("quickstart-result-api")
assert len(client.results("quickstart-result-api").candidates()) == 39
```

Continue below for full FASTQ analysis. That path requires the native tools and
a task-ready reference; it is intentionally separate from the fast package
verification.

## 3. Select the workflow

```bash
glycornascout catalog --route rna
glycornascout catalog --route site
```

Use the [workflow selection guide](workflows/index.md) for biological context
and the [parameter reference](parameters.md) for sample-design constraints.

## 4. Build a reference by scientific name

Build the source-only reference before the first analysis:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

The first build downloads the original Ensembl, RNAcentral and NCBI files and
can require several gigabytes of temporary disk space plus a sustained network
connection. It writes `references/mouse-wga/public-reference.zip` and
`source-download.json`. Later analyses reuse the public ZIP. When the verified
source cache is complete, rebuild or verify it without network access:

Reusing the ZIP avoids another source download, but each new task still
materializes the reference and builds its RNA and genome indexes before
quantification. The published mouse WGA reference contains a 5.65 GB RNA FASTA
with 432,359 records. A clean end-to-end run on 32 threads took about 2 hours
55 minutes and produced a 26 GB task directory. Plan for substantial CPU, memory
and disk use even when the public ZIP is already available.

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build \
  --offline
```

## 5. Create an analysis contract

Save this file as `analysis.yml` and replace the FASTQ placeholder paths:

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
    fastq1: /path/to/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    fastq1: /path/to/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: /path/to/results/pmn
threads: 8
execute: true
```

The two libraries remain one matched Input/WGA pair. The total-count minimum is
calculated dynamically from the number of independent libraries; technical
runs do not increase `N`.

`prepared` is not a wheel-bundled reference. It is reserved for payloads
already staged by the original Web application. A clean installation should
use the generated `custom` bundle above or an existing local `custom root`.

## 6. Materialize a dry-run plan

```bash
glycornascout identify --config analysis.yml --dry-run
```

The command validates the YAML contract and writes:

```text
/path/to/results/pmn/
  config.json
  effective.json
```

It does not read FASTQ content, discover the native runtime or download a
reference. The effective file records `execute: false`, the public workflow ID,
the public species value and the resolved analysis parameters.

## 7. Execute in the same directory

```bash
glycornascout identify --config analysis.yml
```

The same directory can be upgraded from `planned` to executable only when the
request is otherwise identical. Any changed input, reference, workflow,
parameter or sample design fails closed and reports the differing JSON fields.
Use a new output directory for a different analysis.

The execution phase:

1. validates all required inputs and reference resources;
2. materializes the task-private native template;
3. runs the native workflow with the packaged runtime;
4. validates expected result files;
5. writes the run receipt and report before marking the task complete.

## 8. Inspect the result

```text
analysis/result/
  candidates.tsv
  evidence.tsv
  qc.tsv
  candidate-annotations.json
  rna-distribution.json
  native-results.tar.gz
config.json
effective.json
config.yaml
task-binding.json
glycornascout-run.json
report.html
```

Open `report.html` for the result summary. Use
`glycornascout export --result ... --kind ... --out ...` to obtain a stable
tabular or JSON export.

## 9. Run a downstream tool

Exact candidate sequence, BLAST:

```bash
glycornascout tool \
  --result /path/to/results/pmn \
  --rna-id URS000062D1CA_10090 \
  --blast \
  --query query.fa \
  --out /path/to/results/blast
```

Complete representative RNA, secondary structure:

```bash
glycornascout tool \
  --result /path/to/results/pmn \
  --rna-id URS000062D1CA_10090 \
  --secondary-structure \
  --sequence-scope reference \
  --query query.fa \
  --out /path/to/results/structure
```

OMIT `--sequence-scope reference` to analyze the exact candidate sequence. The
default is `candidate`.

AME and FIMO require a locally prepared CISBP-RNA 2.00 library. Download the
official Build 2.00 RBP info and PWMs from the
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page
and prepare the Human library:

```bash
glycornascout motif-library prepare --species human --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip
```

The command accepts the official merged ZIP or its extracted directory. For
STREME-only analysis, pass `--motif-methods streme`; no motif library is
needed. RNA-level motif analysis:

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species human \
  --positive-fasta positive.fa \
  --control-fasta control.fa \
  --motif-annotations annotations.tsv \
  --out /path/to/results/rna-motif
```

Site-level motif and BLAST commands are documented in [Tools](tools.md) and
[Result-linked tools](tutorials/tools.md).

## 10. Reuse references offline

When a reference plan has already been written and its verified source cache is
present:

```bash
glycornascout reference \
  --workflow "MERR HRP-seq" \
  --species human \
  --out /path/to/references/human-merr \
  --build \
  --offline
```

Offline mode never resolves a species through a remote service, downloads a
source or checks a remote URL. It requires `--spec` or the existing
`<out>/auto-build.yml`, and verifies the local source cache before compilation.
Analysis with `reference.mode: auto-build` and `allow_network: false` follows
the same fail-closed rule: a complete matching cache may be reused, while a
cache miss stops before any HTTP request.

For reference mode details, see [Reference auto-build](reference-auto-build.md).
For failure recovery, see [Troubleshooting](troubleshooting.md).
