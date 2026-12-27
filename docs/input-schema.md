# Input schema

Use an analysis YAML file to choose a workflow and reference, group your
FASTQ samples, and specify where to write results.

## Analysis YAML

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
    template_role: pMN_Input
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
motif: null
output_dir: results/wga-glycorna-pmn
threads: 32
validate_fastq: true
execute: true
```

## Top-level fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `schema_version` | integer | No | Input schema version, default `1` |
| `workflow` | string | Yes | Public workflow name from `glycornascout catalog` |
| `mode` | string | No | Derived and checked from the workflow route |
| `species` | string | Yes | Core species name (for example, `mouse` or `Mus musculus`) or custom species |
| `analysis_name` | string | No | Name shown on the analysis, up to 120 characters |
| `reference` | object | Yes | Custom, auto-build or Web-staged prepared reference |
| `samples` | list | Yes | Independent sequencing libraries |
| `parameters` | object | No | Native workflow parameters |
| `target_rna_types` | list | No | RNA type subset for a registered workflow and species; omit to analyze all types |
| `motif` | object/null | No | One-stop motif analysis for site-level workflows |
| `output_dir` | path | Yes | Task directory; a plan may contain only `config.json` and `effective.json` |
| `threads` | integer | No | Snakemake core count, default 32 |
| `runtime` | object | No | Explicit native runtime paths |
| `validate_fastq` | boolean | No | Full FASTQ validation, default true |
| `execute` | boolean | No | Write only the plan when false; run the analysis when true |

Enter the species name in `species`. If `reference.assembly` is set, it must
match the assembly declared by the selected reference.
Use the exact public ID or display name shown by `glycornascout catalog`.
Normalized configurations and run records use the stable public ID.

With `execute: false`, the task validates the configuration and writes the
plan. Runtime discovery, FASTQ reads, reference unpacking or building,
external reference-directory changes, process-environment changes, and
subprocess startup wait for execution. `identify --dry-run` forces this
behavior. Set both outer `execute` and `reference.auto_build.execute` to true
for execution; an outer `true` with an inner `false` is rejected as ambiguous.

Use the RNA type labels for the workflow and species in WebServer Analyze,
for example `target_rna_types: [snoRNA]` for yeast SPCgRNA. An empty or duplicate
list is invalid. Omitting the field or listing every supported type uses the
full native workflow. For a subset, custom and auto-build references must use
the unified reference files and annotations. Configuring a subset with an uploaded reference
can stage the declared source files before running FASTQ analysis. WGA glycoRNA profiling
selects types after testing and correction across the complete count background.

## Reference fields

For a clean wheel installation, use a `source-only` reference package: a
generated bundle that contains the reference inputs and annotations without
prebuilt indexes. Each analysis builds the indexes it needs.

```yaml
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
```

`prepared` is a Web-integration compatibility mode for a reference already
staged by the original Web application:

```yaml
reference:
  mode: prepared
```

Use it where that staged reference exists. On a separate installation, the
command returns an actionable configuration error and directs you to
`auto-build` or a local `custom` root/bundle.

Use exactly one of these custom-reference forms:

```yaml
reference:
  mode: custom
  root: /path/to/ready-reference
```

```yaml
reference:
  mode: custom
  bundle: /path/to/reference.zip
```

`root` is an existing directory containing exactly the selected workflow's
source files for each required role and `web-reference.json`. A build directory
with `built/` indexes, `validated-reference.json`, downloaded
intermediates, or extra files uses a `bundle` instead: pass the generated
`public-reference.zip` through `bundle`, or repack the required roles as a
root that contains only the required source files. `bundle` is an existing reference or source ZIP; `zip` is an
input alias for `bundle`. A ZIP containing only source files may omit the manifest; when a
manifest is present it must be a JSON object. Both forms reject symlinks,
unsafe archive members, duplicate or encrypted members, and empty payloads
during model validation. Execution archives a `root` into the task or consumes
a `bundle`; planning validates the input without extraction. Keep task
`output_dir` outside a custom reference `root` to separate task files from the
archived reference.

## Sample fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `sample_id` | string | Yes | Unique safe analysis sample ID |
| `condition` | string | Varies | Workflow-defined condition. AMOUR, SPCgRNA and TnORNA can derive it. |
| `group` | string | No | Independent experimental group. `cohort` is a legacy alias. |
| `replicate` | string | No | Biological library label within the group and condition. Omit to have the runtime assign one. |
| `template_role` | string | Varies | Explicit sample role for the selected workflow definition |
| `fastq1` | path/list | Yes | Single-end or R1 files for one library, in technical run order. |
| `fastq2` | path/list | No | R2 files in matching technical run order when the assay uses paired-end reads. |
| `assay` | string | No | Public assay ID; requires `template_role` |
| `library_structure` | string | No | `linker` or `illumina`; requires `template_role` |
| `metadata` | object | No | Must be omitted or empty; non-empty values are rejected |

Each sample row represents one independent library. Keep technical runs in the
same row. The runtime binds sample roles for the selected workflow and species
and validates conditions within each group, including when library counts differ.
When specifying `assay`, use the `Public assay ID` shown in the role reference.
The adapter binds it to the selected native template. Omit `template_role` only
when the selected workflow definition can infer the role from the sample and
condition. `metadata` stays in the package record; provide reusable
experimental values through `sample_id`, `group`, `condition` and `replicate`.

## Motif fields

Use `motif` only with a site-level workflow such as GlycoRNA RT-stop mapping.

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `methods` | list | No | Subset of `ame`, `fimo`, `streme`; defaults to all three |
| `cohort` | string | No | Required when the result contains multiple cohorts |
| `flank` | integer | No | Extract 13–100 bases per side, default 25. Scoring uses a centered 51-nt window |
| `max_per_label` | integer | No | Sample 5–10,000 sites per label before filtering, default 10,000 |
| `reference_cache` | path | No | Reuse a task genome FAI cache |
| `resource_directory` | path | No | Explicit motif library directory; overrides the prepared CISBP-RNA cache for AME/FIMO |

`resource_directory` is optional. Prepare the CISBP-RNA 2.00 motif library
locally before using AME or FIMO, or point to an explicit valid directory (see
[Tools](tools.md)). AME and FIMO require a valid library from that explicit
directory or the prepared cache; STREME-only analysis runs without a library.

## File naming

Preserve original FASTQ filenames and canonical sample/run accessions. The
package stores task-local aliases and associations in its normalized config.
Ordinary filenames are associated manually through `fastq1` and `fastq2` in
the YAML. Files named `sample=<ID>__group=<ID>__condition=<condition>__run=<ID>__read=<SE|R1|R2>.fastq.gz`
use the WebServer sample naming rules: omit `condition` for AMOUR; `run` and `replicate`
are optional (`replicate` precedes `run`). The package checks the encoded
sample metadata and pairs mates by run ID. Use one naming convention per
library. When full FASTQ validation is enabled, mate records are verified
within each run, including for ordinary filenames paired in list order.
