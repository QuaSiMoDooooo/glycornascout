# Identify

`glycornascout identify` validates one YAML design and sends it to the selected
native workflow.

```bash
glycornascout identify --config analysis.yml
```

## Execution sequence

1. Load and validate the YAML schema.
2. Resolve the native runtime and unified registry.
3. Convert sample roles into the selected native design.
4. Select prepared, custom or auto-build reference handling.
5. Validate FASTQ files and paired-read names.
6. stage the native template and config.
7. run Snakemake with the configured thread budget.
8. convert native output to candidates, evidence, QC, annotations and
   distributions.
9. write `glycornascout-run.json`.

## Configuration-only mode

```yaml
execute: false
```

This writes the native task configuration without starting Snakemake.

## FASTQ validation

`validate_fastq: true` performs full-file FASTQ and gzip validation and checks
paired-read names and counts. Use `false` only when another validated system
has already performed the same checks.
