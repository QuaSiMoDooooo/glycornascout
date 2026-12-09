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
6. Stage the native template and config.
7. Run Snakemake with the configured thread budget.
8. Convert native output to candidates, evidence, QC, annotations and
   distributions.
9. Optionally prepare positive/control site windows and run AME, FIMO or
   STREME.
10. Write `glycornascout-run.json`.

## One-stop site motif analysis

GlycoRNA RT-stop mapping can run motif analysis in the same `identify` invocation:

```bash
glycornascout identify \
  --config rt-stop-mapping.yml \
  --mode site \
  --motif \
  --motif-cohort H9 \
  --motif-methods ame,fimo \
  --motif-flank 25
```

The motif inputs and outputs are written under `analysis/motif/`.
`motif-result.json` records the window preparation, source archive, selected
methods and tool result. The Python API uses the same behavior through the
`motif` section of `AnalysisConfig`.

## Configuration-only mode

```yaml
execute: false
```

This writes the native task configuration without starting Snakemake.

## FASTQ validation

`validate_fastq: true` performs full-file FASTQ and gzip validation and checks
paired-read names and counts. Use `false` only when another validated system
has already performed the same checks.
