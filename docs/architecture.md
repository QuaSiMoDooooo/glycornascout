# Architecture

## Core boundaries

```text
YAML config / Python API / CLI
             |
       package validation
             |
    runtime + registry binding
             |
  native template + reference contract
             |
 Snakemake -> native cohort outputs
             |
 result conversion and annotations
             |
 CLI/API result directory + tools
```

## Modules

| Module | Responsibility |
| --- | --- |
| `catalog` | Frozen 12-workflow metadata and literature context |
| `config` | Pydantic analysis, sample and reference schemas |
| `runtime` | Native path discovery, activation and doctor checks |
| `autobuild` | Species resolution, source plans and downloads |
| `ensembl_autobuild` | Official Ensembl resolution and non-core source compilation |
| `engine` | Web/native design binding and full FASTQ execution |
| `results` | Candidate lookup and FASTA selection |
| `tools` | BLAST, secondary structure and motif adapters |
| `api` | Stable Python API |
| `cli` | Typer command surface |

## Source of truth

Native algorithms, reference roles and sample-role contracts remain in the
validated GlycoRNA runtime. The package does not fork count units, statistical
tests or reference identities.

## Dependency inversion

- `WebserverEngine` depends on runtime paths and explicit registry state.
- Tool adapters depend on public result files and native callable interfaces.
- Network access is isolated in auto-build planning and download.
- Tests replace external execution with pure transformations and fixtures.

## Data integrity

The package validates:

- workflow and route consistency;
- unique safe sample identities;
- native condition/role compatibility;
- paired-end layout;
- workflow-specific minimum designs;
- core versus custom/auto-build species;
- Ensembl-only workflow eligibility, assembly accession, release and taxonomy;
- reference ZIP presence;
- existing output protection.

Native validation remains responsible for complete reference inventories,
source checksums, count matrices and scientific acceptance.
