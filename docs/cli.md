# CLI

```text
glycornascout --help
glycornascout catalog [--route site|rna] [--json]
glycornascout identify --config analysis.yml
glycornascout identify --config analysis.yml --mode site --motif --motif-cohort H9
glycornascout reference --workflow WORKFLOW --species SPECIES --out DIR [--build]
glycornascout tool --result DIR --rna-id ID --blast --query QUERY --out DIR
glycornascout tool --site-result DIR --cohort NAME --motif --out DIR
glycornascout doctor [--json]
```

## Catalog

`catalog` requires no native runtime.

## Identify

`identify` resolves the native runtime and executes the selected workflow.
For site-level workflows, `--motif` runs AME/FIMO/STREME after identification.
Use `--motif-methods`, `--motif-cohort`, `--motif-flank`,
`--motif-max-per-label`, `--motif-reference-cache` and
`--motif-resource-dir` to control the attached analysis.

## Reference

`reference` writes an auto-build source plan. Add `--download` to fetch every
resolved URL. Add `--build` to fetch and compile a task-ready native reference
ZIP. Core species use the frozen cross-database source contract. The
Surface-FISHseq, MERR HRP-seq, AMOUR, SCOOPS-seq and GalNAz-ONT glycoRNA profiling workflows can resolve non-core
species through Ensembl. Use `--spec` for explicit provider links, especially
when a workflow needs cross-database sources.

## Export

```bash
glycornascout export --result results/wga-glycorna --kind alignment --out alignment.tsv
```

Choose `candidates`, `evidence`, `samples` or `alignment` for TSV; `annotations`,
`distribution` or `reproduction` for JSON; and `native` for a native result
archive. An existing output file is not overwritten.

## Tool

Select exactly one of:

- `--blast`
- `--secondary-structure`
- `--motif`

## Doctor

`doctor` writes one status row per runtime component or external executable.
The process exits with status 1 when any check fails.
