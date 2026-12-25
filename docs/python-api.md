# Python API

Use the Python API to integrate GlycoRNAScout into scripts, notebooks, and
automation. Use the [CLI](cli.md) for shell commands and
[Tools](tools.md) for downstream analysis of a completed result.

## Create a client

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
```

The default client resolves the runtime bundled in the wheel. It does not need
a Web application checkout or pipeline path. Passing a `RuntimePaths` object or
an external development root remains available for package development, but it
is not part of the third-party installation workflow.

## Packaged example

`example()` writes the packaged WGA public result into a new directory:

```python
root = client.example("quickstart-result")
repository = client.results(root)
assert len(repository.candidates()) == 39
```

The destination must be new or empty. This operation does not discover the
native runtime, access the network or start a subprocess.

## Identify

```python
from glycornascout import GlycoRNAScout, load_analysis_config

client = GlycoRNAScout()
config = load_analysis_config("analysis.yml")
result = client.identify(config)

print(result.candidates)
print(result.evidence)
print(result.annotations)
print(result.report)
```

Plan without executing by setting `execute: false` in the config, or by
creating a copy with `model_copy(update={"execute": False})`. A planned output
directory can later be upgraded to execution only when the complete contract is
otherwise identical.

## Reference planning

`reference_plan()` writes only `config.json` and `effective.json`. It does not
discover a runtime, access the network or write a source template.

```python
plan = client.reference_plan(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
)
print(plan.as_dict())
```

`allow_network=False` is recorded in both planning files:

```python
offline_plan = client.reference_plan(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
    allow_network=False,
)
```

## Reference build

```python
receipt = client.reference_build(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
    action="build",
)
```

For an offline rebuild, provide an explicit source specification or reuse the
previously written `<out>/auto-build.yml`:

```python
receipt = client.reference_build(
    "MERR HRP-seq",
    "human",
    "/path/to/reference-output",
    action="build",
    spec_file="/path/to/reference-output/auto-build.yml",
    allow_network=False,
)
```

Offline mode verifies the local source identity and checksum. A cache miss
raises `ReferenceError`; it never falls back to the network.

Fixed method sources follow the same `allow_network` policy. For human
`GlycoRNA RT-stop mapping`, an offline rebuild requires the bundled viral
filters and a verified Dfam 4.0 entry in the persistent method-source cache;
otherwise `ReferenceError` is raised before compilation.

After a successful first download, preserve `auto-build.yml`,
`auto-build.lock.yml`, `source-download.json` and the complete `source/`
directory. `AutoBuildManager` validates the workflow, normalized species,
assembly, complete source-ID set, provenance records and locked SHA-256 values
before reusing or rebuilding from the cache.

## Motif library preparation

AME and FIMO require an optional CISBP-RNA 2.00 motif library. The package
does not bundle or download CISBP-RNA data. Obtain RBP info and PFMs for Build
2.00 from the official
[CISBP-RNA bulk downloads](https://cisbp-rna.ccbr.utoronto.ca/bulk.php) page
and prepare the local species cache from the merged ZIP or its extracted
directory:

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
receipt = client.prepare_motif_library(
    "human",
    "/path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip",
)
```

Pass `cache_root="/path/to/motif-cache"` to override the default cache base
for this call. Supported species are `human`, `mouse`, `rat`, `zebrafish`,
`fruit-fly`, `yeast` and `arabidopsis`. The returned dictionary reports the
metadata motif count, usable non-empty motifs, skipped empty PWM entries,
source identity, content SHA-256 and prepared path.

The prepared cache is content-addressed and isolated by species and release.
Invalid input or a failed write leaves an existing valid library intact.
`motif()` resolves libraries in this order: explicit `resource_directory`,
prepared species cache, then an optional development runtime directory.
AME/FIMO raise `ToolError` with a `motif-library prepare` remediation when a
required library is missing or invalid, before creating the Motif output
directory. `methods=("streme",)` is sufficient for library-free STREME-only
analysis:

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

## Export and tools

`export()`, `blast()`, `secondary_structure()` and `motif()` accept
`execute=False` and `plan_dir=...`. In planning mode they write only the two
plan JSON files and return a JSON-safe summary.

### Export

```python
output = client.export(
    result="/path/to/result",
    kind="candidates",
    output="/path/to/candidates.tsv",
)
```

Supported kinds:

- TSV: `candidates`, `evidence`, `samples`, `alignment`;
- JSON: `annotations`, `distribution`, `reproduction`;
- native archive: `native`.

### BLAST

```python
receipt = client.blast(
    query="query.fa",
    target="target.fa",
    output_dir="/path/to/blast",
)
```

### Secondary structure

```python
receipt = client.secondary_structure(
    query="query.fa",
    target="representative-rna.fa",
    output_dir="/path/to/structure",
)
```

The Python API accepts the selected target FASTA explicitly. To build a target
from a completed result, export or prepare the desired candidate or complete
representative RNA sequence first. The CLI provides the result-linked
`--result`, `--rna-id` and `--sequence-scope` convenience path described in
[Tools](tools.md).

### Site-level motif

```python
site_plan = client.motif(
    workflow="GlycoRNA RT-stop mapping",
    species="human",
    sequences="sequences.fa",
    sites="sites.tsv",
    output_dir="motif-site",
    execute=False,
)
```

### RNA-level motif

```python
rna_plan = client.motif(
    motif_mode="rna",
    species="human",
    positive_fasta="positive.fa",
    control_fasta="control.fa",
    motif_annotations="annotations.tsv",
    output_dir="motif-rna",
    execute=False,
)
```

Site and RNA input forms are mutually exclusive. The RNA executor performs
exact-sequence deduplication within each group and requires at least five
distinct sequences per group.

## Results

```python
repository = client.results("/path/to/result")
alignment = repository.export_table("alignment", "/path/to/alignment.tsv")
annotations = repository.export_artifact(
    "annotations",
    "/path/to/annotations.json",
)
```

The result repository uses the same runtime selection as the client.

### Move and migrate a completed result

Schema-3 receipts store task-relative paths. A completed task directory can
therefore be moved without rewriting its public artifacts:

```python
dry_run = client.migrate_results("/path/to/moved-task", dry_run=True)
receipt = client.migrate_results("/path/to/moved-task")
repository = client.results("/path/to/moved-task")
```

`migrate_results()` validates the committed receipt and all sealed files before
writing. It rejects changed bytes, missing files, duplicate candidate IDs,
unknown evidence or annotation joins, and paths outside the task directory.
The first real migration preserves the previous receipt as
`.glycornascout-run.pre-relative-paths.json`.

## Doctor

```python
checks = client.doctor()
failed = [row for row in checks if row["status"] != "ok"]
```

Each row contains a stable name, status, detail and remediation string.

## Bootstrap

`bootstrap_plan()` resolves the three-environment tool plan without changing
the filesystem:

```python
plan = client.bootstrap_plan("~/.local/share/glycornascout")
print(plan.as_dict())
```

`bootstrap(..., execute=True)` runs that same receipt-backed lifecycle used by
the CLI:

```python
result = client.bootstrap(
    "~/.local/share/glycornascout",
    execute=True,
)
receipt = client.validate_bootstrap("~/.local/share/glycornascout")
```

Set `offline=True` only when all three environments already have `conda-meta`
records and the bootstrap receipt validates. Offline mode never falls back to
host tools or network installation.

## Public models and implementations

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
