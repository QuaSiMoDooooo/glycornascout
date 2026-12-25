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
| `species` | string | Yes | Core species, scientific name or custom species |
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
| `execute` | boolean | No | Pure plan/render when false; external execution when true |

Use the species name, not the name of its assembly. If `reference.assembly`
is set, it must match the assembly declared by the selected reference.
Use the exact public ID or display name shown by `glycornascout catalog`.
Normalized configurations and run records use the stable public ID.

With `execute: false`, the task stops after writing the plan. It does not
discover or activate the native runtime, read FASTQ, unpack or build
references, modify external reference directories, change the process
environment or start a subprocess. `identify --dry-run` forces this behavior.
An outer `execute: true` with `reference.auto_build.execute: false` is rejected
because it does not define whether the reference should be prepared.

Use the RNA type labels for the workflow and species in WebServer Analyze,
for example `target_rna_types: [snoRNA]` for yeast SPCgRNA. An empty or duplicate
list is invalid. Omitting the field or listing every supported type uses the
full native workflow. For a subset, custom and auto-build references must use
the unified reference contract. Configuring a subset with an uploaded reference
can stage the declared source files before running FASTQ analysis. WGA glycoRNA profiling
selects types after testing and correction across the complete count background.

## Reference fields

For a clean wheel installation, use a generated source-only bundle:

```yaml
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
```

`prepared` is a Web-integration compatibility mode and is not self-contained in
the wheel:

```yaml
reference:
  mode: prepared
```

It is valid only where the original Web application has already staged the
matching reference. The packaged runtime rejects this mode with an actionable
configuration error when no such external reference exists.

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

`root` is an existing directory that still contains exactly the selected
workflow's source-only role files and `web-reference.json`. Do not point `root`
at a build result or working tree containing `built/` indexes,
`validated-reference.json`, downloaded intermediates, or other extra files.
Consume an Auto Build result through its generated `public-reference.zip`
`bundle`, or repack the required roles as a source-only root. `bundle` is an
existing reference or source ZIP; `zip` is an input alias for `bundle`. A
source-only ZIP may omit the manifest; when a manifest is present it must be a
JSON object. Both forms reject symlinks, unsafe archive members, duplicate or
encrypted members, and empty payloads during model validation. A `root` is
archived into the task during execution; a `bundle` is consumed during
execution. Planning never extracts either source. The task `output_dir` must
remain outside a custom reference `root` so task files cannot be included in
the archived reference.

## Sample fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `sample_id` | string | Yes | Unique safe analysis sample ID |
| `condition` | string | Varies | Workflow-defined condition. AMOUR, SPCgRNA and TnORNA can derive it. |
| `group` | string | No | Independent experimental group. `cohort` is a legacy alias. |
| `replicate` | string | No | Biological library label within the group and condition. Omit to have the runtime assign one. |
| `template_role` | string | Varies | Explicit sample-role selector from the workflow contract |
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
when the selected workflow contract can infer the role from the sample and
condition. `metadata` is not forwarded to the native design; provide reusable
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

`resource_directory` is optional. AME and FIMO require a valid motif library
from either this explicit directory or a locally prepared CISBP-RNA 2.00
cache (see [Tools](tools.md)). STREME-only analysis does not require a
library. CISBP-RNA data are not bundled with the package and are never
downloaded automatically during analysis.

## File naming

Preserve original FASTQ filenames and canonical sample/run accessions. The
package stores task-local aliases and associations in its normalized config.
Ordinary filenames are associated manually through `fastq1` and `fastq2` in
the YAML. Files named `sample=<ID>__group=<ID>__condition=<condition>__run=<ID>__read=<SE|R1|R2>.fastq.gz`
use the WebServer contract: omit `condition` for AMOUR; `run` and `replicate`
are optional (`replicate` precedes `run`). The package checks the encoded
sample metadata and pairs mates by run ID. Use one naming convention per
library. When full FASTQ validation is enabled, mate records are verified
within each run, including for ordinary filenames paired in list order.
