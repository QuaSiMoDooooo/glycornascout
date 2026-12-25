# Architecture

## Core boundaries

```text
YAML config / Python API / CLI
             |
       package validation
             |
  plan -> render task contract
             |
   config.json + effective.json
             |
      execute: false stops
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
| `catalog` | Frozen 12 native-workflow metadata plus the independent General Pipeline entry |
| `general_config` | General Pipeline RNA-level configuration, read layout and preprocessing contract |
| `general_runtime` | General Pipeline bundled runtime dispatch and result contract |
| `config` | Pydantic analysis, sample and reference schemas |
| `runtime` | Native path discovery, activation and doctor checks |
| `autobuild` | Species resolution, source plans and downloads |
| `ensembl_autobuild` | Official Ensembl resolution and non-core source compilation |
| `task_plan` | Pure task/operation planning and two-file contract materialization |
| `engine` | Plan/render/execute phases and Web/native design binding |
| `results` | Candidate lookup and FASTA selection |
| `tools` | BLAST, secondary structure and site/RNA motif adapters |
| `api` | Stable Python API |
| `cli` | Typer command surface |

## CLI and Python API boundary

The CLI and `GlycoRNAScout` call the same planning and execution operations.
`AnalysisResult` returns paths to result files; scripts use `ResultRepository`
to read public tables and artifacts. `RuntimePaths`, `AutoBuildManager`, and
the direct tool classes are extension points for package development and appear
in the generated API reference.

## Workflow identity boundary

`catalog.Workflow` is the public naming source: `public_id` is the stable
machine-readable identifier and `display_name` is the human-readable label.
The runtime adapter alone maps those identities to native template and assay
keys. The frozen package contract and sample-role tables use public IDs. Native
designs and reference bundles are projected back to `workflow_id` before they
leave the adapter; result exports apply the same projection to TSV, JSON, FASTA
headers and native archives.

## Two-phase execution

`plan` validates typed inputs, resolves lexical paths and computes effective
parameters. `render_config` writes only `config.json` and `effective.json`.
Neither phase discovers or activates the runtime, changes `sys.path` or
environment variables, downloads sources, unpacks references, builds indexes or
starts subprocesses.

`execute` is the only side-effect phase. It revalidates custom reference sources
to detect deletion or replacement after planning, then prepares the reference,
activates the native runtime and dispatches the native workflow. A custom `root`
is archived into the task directory; a custom `bundle`/`zip` is consumed by the
native preparation path. Auto-build and all network access occur only here.

CLI `identify --dry-run`, `reference --dry-run`, `export --dry-run` and
`tool --dry-run` use the same boundary. `reference` is plan-only by default;
`--write-template`, `--download` and `--build` explicitly enter execution.

## Source of truth

Native algorithms, reference roles and sample-role contracts remain in the
validated GlycoRNA runtime. The package does not fork count units, statistical
tests or reference identities.

## Cross-repository science contract

Two layers keep package behavior aligned with the Web baseline:

- `src/glycornascout/resources/web-contract-snapshot.json` is the deterministic
  package-side snapshot used by release tests;
- `contracts/web-authority/2026-12-20/beb0b43d/contract.json` records the
  reviewed Web baseline for the 12 native workflows, 84 reference plans, the
  independent General Pipeline public contract, result fields, coordinate and
  unit rules, downstream tools, parameter bounds and intentional differences.
- `contracts/web-authority/2026-12-20/beb0b43d/equivalence-receipt.json`
  records the isolated Web-source and installed-wheel executions for WGA
  glycoRNA profiling identification, GlycoRNA RT-stop mapping inference and
  the complete Motif tool. The earlier `2026-12-13/f1a17d4e` authority and
  receipt remain unchanged for historical comparison.

The authority document records the committed source hashes, the current
worktree hashes and a digest of the reviewed worktree patch. This permits a
development-branch contract to represent the exact reviewed Web state without
mislabeling it as a clean commit. The wheel continues to use the package
snapshot and never reads the Web checkout.

```bash
PYTHONPATH=src python scripts/validate-cross-runtime-receipt.py
PYTHONPATH=src python scripts/export-web-contract-snapshot.py --check
PYTHONPATH=src python scripts/check-web-authority-contract.py
```

The first command validates the frozen cross-runtime evidence and its scientific
digest. The second verifies the package snapshot can be regenerated from bundled
contracts. The third compares the snapshot field by field with the versioned
Web authority. `production_cutover=false` remains mandatory;
`production_equivalence_verified=true` means the three representative cases
passed, not that every workflow or the production Web service was activated.

## Dependency inversion

- `WebserverEngine` depends on runtime paths and explicit registry state.
- Tool adapters depend on public result files and native callable interfaces.
- Network access is isolated in the execution phase.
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
- custom `root` versus `bundle`/`zip` exclusivity and source safety;
- sample fields that the native design cannot consume;
- existing output protection and idempotent plan materialization.

Native validation remains responsible for complete reference inventories,
source checksums, count matrices and scientific acceptance.
