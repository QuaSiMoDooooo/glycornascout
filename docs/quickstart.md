# Quick start

This guide starts with an installed GlycoRNAScout wheel. If you have not
installed the `v0.1.1` wheel from GitHub Releases, follow
[Installation](installation.md) first. The packaged example in section 1 works
immediately after installation and needs no `bootstrap`, reference download,
FASTQ files, or native tools.

<a id="1-install-dependencies-and-native-tools"></a>

Before a full FASTQ analysis, run `bootstrap` and `doctor` as described in
[Installation](installation.md).

<a id="verify-installed-wheel"></a>
<a id="2-verify-the-wheel-with-the-packaged-public-result"></a>

## 1. Verify the wheel with the packaged example

The wheel includes the real 250,000-record WGA result described in
[the public example](examples/wga-pmn-real-subset.md). This check exercises the
installed CLI and result reader without FASTQ files, a reference download,
native tools, or network access:

```bash
glycornascout example --out quickstart-result
glycornascout export \
  --result quickstart-result \
  --kind candidates \
  --out quickstart-candidates.tsv
```

The first command creates a new result directory containing
`analysis/result/candidates.tsv`, `evidence.tsv`, and
`candidate-annotations.json`. The exported candidates file contains 39 rows.
The Python API reads the same packaged files:

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
client.example("quickstart-result-api")
assert len(client.results("quickstart-result-api").candidates()) == 39
```

If these commands succeed, the installed CLI, result reader, and exporter are
working. Continue below when you have your own FASTQ files and a reference ready
for analysis.

<a id="choose-workflow"></a>
<a id="3-select-the-workflow"></a>

## 2. Choose a workflow

```bash
glycornascout catalog --route rna
glycornascout catalog --route site
glycornascout catalog --json
```

Use [General Pipeline](workflows/general-pipeline.md) for RNA-level enrichment
between `input` and `enriched` libraries or for Input-only abundance detection.
Use one of the 12 literature workflows when the experiment matches its capture
method and native statistical design. See the
[workflow selection guide](workflows/index.md).

`catalog --json` reports each workflow's stable `public_id` and display name.
The CLI `--workflow` option and the YAML `workflow` field accept either exact
value. Run records use the public ID.

<a id="prepare-reference"></a>
<a id="4-build-a-reference-by-scientific-name"></a>

## 3. Prepare a reference

For the mouse WGA example, let GlycoRNAScout obtain and process the required
official source files by workflow and species name:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

The command writes `references/mouse-wga/public-reference.zip`. Use that file
in `analysis.yml` with `reference.mode: custom` and `bundle:`. The ZIP contains
the reference inputs and annotations defined for the selected workflow; each
analysis prepares the tool indices it needs. Later analyses can reuse the
bundle without another source download.

You can also supply a compatible local `custom` root or bundle. A `prepared`
reference is available only when the GlycoRNA Web application has already
staged that reference. See [Reference auto-build](reference-auto-build.md) and
[Input schema](input-schema.md#reference-fields).

<a id="10-reuse-references-offline"></a>

When a reference plan and its verified source cache already exist, rebuild or
verify without network access:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build \
  --offline
```

Resource use varies with workflow, species, reference, libraries, and threads.
In one recorded mouse WGA run with the two pMN libraries (`SRR27034834` Input
and `SRR27034830` WGA), the WGA glycoRNA profiling reference package contained
432,359 annotation units. With `threads: 8` and sample Bowtie2 at 4 threads,
the run took 3 h 21 min, used 598% CPU and up to 16,088,024 KiB RSS.
Use this observed case as a scale reference when estimating disk and runtime
for similar mouse WGA runs.

<a id="write-analysis-config"></a>
<a id="5-create-an-analysis-contract"></a>

## 4. Write `analysis.yml`

Save this configuration as `analysis.yml` and replace the FASTQ placeholder
paths with your files:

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
    fastq1: /path/to/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    fastq1: /path/to/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: /path/to/results/pmn
threads: 8
execute: true
```

Each sample row is one independent library. The two pMN libraries form one
matched Input/WGA comparison. Technical runs belong in the same row as lists
of FASTQ paths. The total-count minimum uses `N`, the number of independent
libraries; technical runs in the same row keep the same `N`.

See [Input schema](input-schema.md) for all fields and
[Parameters and sample roles](parameters.md) for workflow designs and
defaults.

<a id="run-analysis"></a>

<a id="5-plan-run-and-inspect-the-result"></a>

## 5. Check the configuration, then run and inspect the result

<a id="6-materialize-a-dry-run-plan"></a>

Validate the configuration without running the analysis:

```bash
glycornascout identify --config analysis.yml --dry-run
```

The dry run validates the configuration and writes `config.json` and
`effective.json` to the output directory. FASTQ inspection, reference
extraction, and native tools begin during execution.

<a id="7-execute-in-the-same-directory"></a>

Run the analysis in the same directory:

```bash
glycornascout identify --config analysis.yml
```

The same directory can move from planned to executed only when every other
field is unchanged. If an input, reference, workflow, parameter, or sample
design differs, the command reports the differing fields and leaves the
existing directory unchanged. Use a new output directory for a different
analysis.

<a id="8-inspect-the-result"></a>

Completed runs provide:

```text
analysis/result/
  candidates.tsv
  evidence.tsv
  qc.tsv
  candidate-annotations.json
  rna-distribution.json
  native-results.tar.gz
report.html
```

Open `report.html` for the summary. Export tables or JSON with:

```bash
glycornascout export \
  --result /path/to/results/pmn \
  --kind candidates \
  --out /path/to/candidates.tsv
```

<a id="downstream-tools"></a>
<a id="9-run-a-downstream-tool"></a>

## 6. Continue with downstream tools

Use [Tools](tools.md) and the
[result-linked tools tutorial](tutorials/tools.md) for BLAST, RNA
secondary-structure comparison, and site- or RNA-level motif analysis. A tool
can take its target sequence from the completed result and the task-bound
reference.

## Full FASTQ tutorials

- [WGA glycoRNA profiling](tutorials/wga-glycorna-profiling.md)
- [GlycoRNA RT-stop mapping](tutorials/glycorna-rt-stop-mapping.md)
- [Result-linked tools](tutorials/tools.md)
