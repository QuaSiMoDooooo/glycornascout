# Python API

Use the Python API to integrate GlycoRNAScout into scripts, notebooks, and
automation. The [CLI](cli.md) calls the same operations from a shell. Use
[Tools](tools.md) for result-linked BLAST, RNA secondary structure, and motif
analysis.

## Create a client

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
```

The default client uses the runtime bundled in the wheel.

## Common tasks

### Read a packaged result

`example()` writes the packaged WGA public result into a new or empty
directory from files shipped in the wheel, using no network, native tools, or
subprocesses:

```python
root = client.example("quickstart-result")
repository = client.results(root)
candidates = repository.candidates()
print(len(candidates), candidates[0]["candidate_id"])
```

### Run or plan an analysis

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout()
config = load_analysis_config("analysis.yml")
result = client.identify(config)
print(result.candidates)
```

`AnalysisResult` stores file locations. `result.candidates`,
`result.evidence`, `result.annotations`, and `result.report` are `Path` values
or `None`. `print(result.candidates)` prints a file path. Open the result to
read records:

```python
repository = client.results(result.job_directory)
rows = repository.candidates()
print(rows[0]["candidate_id"])
```

To plan without executing, set `execute: false` in `analysis.yml` or create a
copy with `model_copy`:

```python
planned = config.model_copy(update={"execute": False})
plan = client.identify(planned)
```

A planned directory can later run in place only when every non-execution field
is unchanged.

### Prepare a reference

`reference_plan()` writes `config.json` and `effective.json` without accessing
the network or discovering a runtime. `reference_build()` performs the
download or build action. Its default action is `"download"`, so pass
`action="build"` when you want a reference ZIP:

```python
plan = client.reference_plan(
    "WGA glycoRNA profiling",
    "mouse",
    "/path/to/reference-output",
)
receipt = client.reference_build(
    "WGA glycoRNA profiling",
    "mouse",
    "/path/to/reference-output",
    action="build",
)
```

The build writes `/path/to/reference-output/public-reference.zip`. Use that
file in `analysis.yml` with `reference.mode: custom` and `bundle:`. The ZIP is
a source-only reference package containing reference inputs and annotations;
analysis preparation builds the indices each workflow needs.

For an offline rebuild, provide a source specification or reuse the saved
`auto-build.yml`:

```python
receipt = client.reference_build(
    "WGA glycoRNA profiling",
    "mouse",
    "/path/to/reference-output",
    action="build",
    spec_file="/path/to/reference-output/auto-build.yml",
    allow_network=False,
)
```

Offline mode checks the local source files and their checksums. A missing source
raises `ReferenceError` before the reference build starts, with no network request. Keep
`auto-build.yml`, `auto-build.lock.yml`, `source-download.json`, and the
complete `source/` directory to reuse or recover the reference build.

### Export results

```python
output = client.export(
    result="/path/to/result",
    kind="candidates",
    output="/path/to/candidates.tsv",
)
```

The result repository can also export one table or artifact directly:

```python
repository = client.results("/path/to/result")
repository.export_table("evidence", "/path/to/evidence.tsv")
repository.export_artifact("annotations", "/path/to/annotations.json")
```

TSV kinds are `candidates`, `evidence`, `samples`, and `alignment`. JSON kinds
are `annotations`, `distribution`, and `reproduction`. `native` writes the
native result archive. The repository also provides `candidates()`,
`annotations()`, `distribution()`, and `reproduction()`.

### Run downstream tools

```python
blast = client.blast(
    query="query.fa",
    target="target.fa",
    output_dir="/path/to/blast",
)
structure = client.secondary_structure(
    query="query.fa",
    target="representative-rna.fa",
    output_dir="/path/to/structure",
)
motif = client.motif(
    workflow="GlycoRNA RT-stop mapping",
    species="human",
    sequences="sequences.fa",
    sites="sites.tsv",
    output_dir="/path/to/motif-site",
)
```

The Python API accepts explicit query, target, site, and RNA files. The CLI can
select a query from a completed result with `--result`, `--rna-id` or
`--rna-name`, and `--sequence-scope`. Site-level motif analysis can read a
completed task with `--site-result`. `client.blast()`,
`client.secondary_structure()`, and `client.motif()` accept `execute=False` and
`plan_dir=...` for planning only.

For RNA-level motif analysis, set `motif_mode="rna"` and provide
`positive_fasta`, `control_fasta`, and optional `motif_annotations`. Site and
RNA input forms are mutually exclusive. The RNA executor deduplicates exact
sequences within each group and requires at least five distinct sequences per
group.

## CLI and Python API equivalents

Use the CLI section for option names and command behavior. The methods below
call the same operations from Python.

| Task | CLI | Python API |
| --- | --- | --- |
| Unpack the packaged example | [`glycornascout example`](cli.md#example) | `client.example(...)` |
| Inspect workflows | [`glycornascout catalog`](cli.md#catalog) | `client.workflows()` or `client.workflow(...)` |
| Plan or run an analysis | [`glycornascout identify`](cli.md#identify) | `client.identify(...)`; set `execute: false` for a dry run |
| Plan a reference | [`glycornascout reference`](cli.md#reference) | `client.reference_plan(...)` |
| Download or build a reference | [`reference --download` or `--build`](cli.md#reference) | `client.reference_build(..., action="download")` or `action="build"` |
| Export a result | [`glycornascout export`](cli.md#export) | `client.export(...)`, `repository.export_table(...)`, or `repository.export_artifact(...)` |
| Migrate a moved result | [`glycornascout results migrate`](cli.md#results) | `client.migrate_results(...)` |
| Check tools and runtime | [`glycornascout doctor`](cli.md#doctor) | `client.doctor()` |
| Prepare native tools | [`glycornascout bootstrap`](cli.md#bootstrap) | `client.bootstrap_plan(...)`, `client.bootstrap(..., execute=True)`, or `client.validate_bootstrap(...)` |
| Run BLAST, structure, or motif | [`glycornascout tool`](cli.md#tool) | `client.blast(...)`, `client.secondary_structure(...)`, or `client.motif(...)` |
| Prepare a motif library | `glycornascout motif-library prepare` | `client.prepare_motif_library(...)` |

## Motif library preparation

AME and FIMO use an optional CISBP-RNA 2.00 motif library. Prepare it locally
from Build 2.00 RBP info and PFMs obtained from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page,
using the merged ZIP or its extracted directory:

```python
receipt = client.prepare_motif_library(
    "human",
    "/path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip",
)
```

Pass `cache_root="/path/to/motif-cache"` to override the default cache base for
one call. Supported species are `human`, `mouse`, `rat`, `zebrafish`,
`fruit-fly`, `yeast`, and `arabidopsis`. Preparation checks the source contents
and writes to a temporary location before replacing the library, so invalid
input or a failed write leaves an existing valid library intact.

`client.motif()` resolves a library from an explicit `resource_directory`
first, then the prepared species cache. An invalid explicit directory raises
an error and is used exclusively. AME and FIMO raise `ToolError` with a
suggested `motif-library prepare` command in the `remediation` field when the required library is missing,
before creating the Motif output directory. STREME-only analysis runs without
a library:

```python
streme_plan = client.motif(
    motif_mode="rna",
    species="human",
    positive_fasta="positive.fa",
    control_fasta="control.fa",
    methods=("streme",),
    output_dir="motif-streme",
    execute=False,
)
```

## Environment checks and bootstrap

```python
checks = client.doctor()
failed = [row for row in checks if row["status"] != "ok"]

plan = client.bootstrap_plan("~/.local/share/glycornascout")
result = client.bootstrap("~/.local/share/glycornascout", execute=True)
receipt = client.validate_bootstrap("~/.local/share/glycornascout")
```

Each `doctor()` row contains `name`, `status`, `detail`, and `remediation`, a
suggested fix. `bootstrap_plan()` resolves the tool environments without
writing files. `bootstrap(..., execute=True)` installs the same tool
environments as the CLI and records the result.

Set `offline=True` only when all required environments have `conda-meta`
records and the bootstrap install record passes validation. Offline mode uses only those
verified environments and installed packages; a missing package requires the
online bootstrap.

## Move and migrate a completed result

Schema-3 run records store task-relative paths, so a complete task directory
can move without rewriting its public artifacts. A legacy schema-2 record can be
validated and migrated:

```python
dry_run = client.migrate_results("/path/to/moved-task", dry_run=True)
receipt = client.migrate_results("/path/to/moved-task")
repository = client.results("/path/to/moved-task")
```

Migration checks the completed run record and every file it lists before
writing. Changed bytes, missing files, duplicate candidate IDs, unknown evidence
or annotation joins, and paths outside the task directory stop the operation.
The first real migration preserves the previous run record as
`.glycornascout-run.pre-relative-paths.json`.

## Advanced API and generated reference

Most scripts only need `GlycoRNAScout` and `ResultRepository`. The classes
below cover configuration models, plan objects, auto-build builders, bootstrap,
and direct tool adapters.

::: glycornascout.api.GlycoRNAScout

::: glycornascout.config.AnalysisConfig

::: glycornascout.config.ReferenceConfig

::: glycornascout.config.ReferenceBuildConfig

::: glycornascout.config.ExportConfig

::: glycornascout.config.ToolConfig

::: glycornascout.config.MotifConfig

::: glycornascout.config.SampleConfig

::: glycornascout.task_plan.OperationPlan

::: glycornascout.engine.AnalysisResult

::: glycornascout.results.ResultRepository

::: glycornascout.autobuild.AutoBuildManager

::: glycornascout.autobuild.AutoBuildPlan

::: glycornascout.bootstrap.BootstrapPlan

::: glycornascout.ensembl_autobuild.EnsemblOnlyBuilder

::: glycornascout.ensembl_autobuild.EnsemblGenome

::: glycornascout.prepared_roles.PreparedRoleBuilder

::: glycornascout.tools.BlastTool

::: glycornascout.tools.SecondaryStructureTool

::: glycornascout.tools.MotifTool
