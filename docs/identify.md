# Identify

`glycornascout identify` validates one YAML design and sends it to the selected
native workflow.

```bash
glycornascout identify --config analysis.yml
```

## Execution sequence

1. Load and validate the YAML schema.
2. Resolve paths and compute the effective configuration without probing the
   native runtime.
3. Write only `config.json` and `effective.json`.
4. If `execute: true`, discover and activate the native runtime and unified
   registry.
5. Load the selected custom `root`/`bundle` or Auto Build result. The
   `reference.mode: prepared` branch is reserved for a payload already staged by
   the Web integration; it is not a self-contained wheel workflow.
6. Validate FASTQ files and paired-read names.
7. Stage the native template and config.
8. Run Snakemake with the configured thread budget.
9. Convert native output to candidates, evidence, QC, annotations and
   distributions.
10. Optionally prepare positive/control site windows and run AME, FIMO or
   STREME.
11. Write `glycornascout-run.json`.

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

This writes only `config.json` and `effective.json` to `output_dir` after
validating the package schema. It does not resolve the native runtime, read FASTQ
files, unpack or build references, modify external reference directories, change
the process environment, or start any process, even when
`reference.auto_build.execute` is true. Local `root` and `bundle`/`zip` inputs
are still checked for existence, manifest safety and archive readability because
that is part of input validation; they are not extracted or built.

The CLI form `glycornascout identify --config analysis.yml --dry-run` forces the
same plan-only behavior even when the YAML says `execute: true`.

For a real run, set `execute: true`, enable `reference.auto_build.execute` when
using auto-build, and use a fresh `output_dir`. A clean installation normally
builds a `custom` reference first, then passes the generated
`public-reference.zip` to the analysis contract. An outer `execute: true` with
`reference.auto_build.execute: false` is rejected as ambiguous.

## FASTQ validation

`validate_fastq: true` performs full-file FASTQ and gzip validation and checks
paired-read names and counts. Use `false` only when another validated system
has already performed the same checks.
