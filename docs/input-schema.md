# Input schema

## Analysis YAML

```yaml
schema_version: 1
workflow: cell24
species: mouse
reference:
  mode: prepared
samples:
  - sample_id: pMN_Input
    condition: Input
    cohort: pMN
    replicate: "1"
    template_role: pMN_Input
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    cohort: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
motif: null
output_dir: results/cell24-pmn
threads: 32
validate_fastq: true
execute: true
```

## Top-level fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `schema_version` | integer | Yes | Input schema version, currently `1` |
| `workflow` | string | Yes | One of the twelve workflow IDs |
| `mode` | string | No | Derived and checked from the workflow route |
| `species` | string | Yes | Core species, scientific name or custom species |
| `reference` | object | Yes | Prepared, custom or auto-build reference |
| `samples` | list | Yes | Native sample-role instances |
| `parameters` | object | No | Native workflow parameters |
| `motif` | object/null | No | One-stop motif analysis for site-level workflows |
| `output_dir` | path | Yes | New task directory |
| `threads` | integer | No | Snakemake core count, default 32 |
| `runtime` | object | No | Explicit native runtime paths |
| `validate_fastq` | boolean | No | Full FASTQ validation, default true |
| `execute` | boolean | No | Configure only when false |

## Sample fields

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `sample_id` | string | Yes | Unique safe analysis sample ID |
| `condition` | string | Yes | Native condition |
| `cohort` | string | No | Experimental source group |
| `replicate` | string | No | Independent replicate label |
| `template_role` | string | Yes | Native assay role from the selected template |
| `fastq1` | path/list | Yes | One or more R1 technical files |
| `fastq2` | path/list | No | R2 technical files matching the native role |
| `assay` | string | No | Optional assertion checked against the native role |
| `metadata` | object | No | Additional design metadata |

## Motif fields

Use `motif` only with a site-level workflow such as Cell21.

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
