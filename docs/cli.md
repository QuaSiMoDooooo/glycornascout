# CLI

```text
glycornascout --help
glycornascout catalog [--route site|rna] [--json]
glycornascout identify --config analysis.yml
glycornascout reference --workflow WORKFLOW --species SPECIES --out DIR
glycornascout tool --result DIR --rna-id ID --blast --query QUERY --out DIR
glycornascout doctor [--json]
```

## Catalog

`catalog` requires no native runtime.

## Identify

`identify` resolves the native runtime and executes the selected workflow.

## Reference

`reference` writes an auto-build source plan. Add `--download` to fetch every
resolved URL.

## Tool

Select exactly one of:

- `--blast`
- `--secondary-structure`
- `--motif`

## Doctor

`doctor` writes one status row per runtime component or external executable.
The process exits with status 1 when any check fails.
