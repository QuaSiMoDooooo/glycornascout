# Input schema

## Analysis YAML

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: prepared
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
motif: null
output_dir: results/wga-glycorna-pmn
threads: 32
validate_fastq: true
execute: true
```

## Top-level fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `schema_version` | integer | Yes | Input schema version, currently `1` |
| `workflow` | string | Yes | Public workflow name from `glycornascout catalog` |
| `mode` | string | No | Derived and checked from the workflow route |
| `species` | string | Yes | Core species, scientific name or custom species |
| `analysis_name` | string | No | Name shown on the analysis, up to 120 characters |
| `reference` | object | Yes | Prepared, custom or auto-build reference |
| `samples` | list | Yes | Independent sequencing libraries |
| `parameters` | object | No | Native workflow parameters |
| `target_rna_types` | list | No | RNA type subset for a registered workflow and species; omit to analyze all types |
| `motif` | object/null | No | One-stop motif analysis for site-level workflows |
| `output_dir` | path | Yes | New task directory |
| `threads` | integer | No | Snakemake core count, default 32 |
| `runtime` | object | No | Explicit native runtime paths |
| `validate_fastq` | boolean | No | Full FASTQ validation, default true |
| `execute` | boolean | No | Configure only when false |

Use the species name, not the name of its assembly. If `reference.assembly`
is set, it must match the assembly declared by the selected reference.
Use the exact name shown by `glycornascout catalog`. Internal IDs in JSON and
saved analysis records are not accepted as configuration values.

Use the RNA type labels for the workflow and species in WebServer Analyze,
for example `target_rna_types: [snoRNA]` for yeast SPCgRNA. An empty or duplicate
list is invalid. Omitting the field or listing every supported type uses the
full native workflow. For a subset, custom and auto-build references must use
the unified reference contract. Configuring a subset with an uploaded reference
can stage the declared source files before running FASTQ analysis. WGA glycoRNA profiling
selects types after testing and correction across the complete count background.

## Sample fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `sample_id` | string | Yes | Unique safe analysis sample ID |
| `condition` | string | Varies | Workflow-defined condition. AMOUR, SPCgRNA and TnORNA can derive it. |
| `group` | string | No | Independent experimental group. `cohort` is a legacy alias. |
| `replicate` | string | No | Biological library label within the group and condition. Omit to have the runtime assign one. |
| `template_role` | string | No | Legacy role identifier accepted for older configurations. |
| `fastq1` | path/list | Yes | Single-end or R1 files for one library, in technical run order. |
| `fastq2` | path/list | No | R2 files in matching technical run order when the assay uses paired-end reads. |
| `assay` | string | No | Optional assay associated with the library. |
| `library_structure` | string | No | EV layout, `linker` or `illumina`, when needed to resolve the library. |
| `metadata` | object | No | Additional design metadata |

Each sample row represents one independent library. Keep technical runs in the
same row. The runtime binds sample roles for the selected workflow and species
and validates conditions within each group, including when library counts differ.

## Motif fields

Use `motif` only with a site-level workflow such as GlycoRNA RT-stop mapping.

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `methods` | list | No | Subset of `ame`, `fimo`, `streme`; defaults to all three |
| `cohort` | string | No | Required when the result contains multiple cohorts |
| `flank` | integer | No | Bases on each side of the site, 10-100; default 25 |
| `max_per_label` | integer | No | Maximum positive and control windows sampled |
| `reference_cache` | path | No | Reuse a task genome FAI cache |
| `resource_directory` | path | No | Override the native motif resource directory |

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
