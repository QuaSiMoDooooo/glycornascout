# Identify

`glycornascout identify` runs the workflow selected in your analysis YAML.
Choose a workflow and species, list the FASTQ files, and select a reference.
See [Input schema](input-schema.md) for an example.

```bash
glycornascout identify --config analysis.yml
```

## Execution sequence

1. Plan the run and review `config.json` and `effective.json`.
2. Use a custom reference `root` or `bundle`, or enable Auto-build. Use `prepared`
   within Web integrations that have already staged the matching reference.
3. Run the workflow with `execute: true`. The run checks FASTQ files and
   paired-read names when validation is enabled and uses the configured threads.
4. Open the output directory to review candidates, evidence, QC, annotations,
   distributions, and the completed run record (`glycornascout-run.json`).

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

<a id="configuration-only-mode"></a>

## Check the configuration without running the analysis

```yaml
execute: false
```

This validates the package schema and writes only `config.json` and
`effective.json` to `output_dir`. Local `root` and `bundle`/`zip` inputs receive
existence, manifest-safety and archive-readability checks as part of input
validation. Reference extraction and building, runtime resolution, FASTQ reads,
external reference-directory changes, process-environment changes, and native
process startup wait for execution.

The CLI form `glycornascout identify --config analysis.yml --dry-run` forces the
same plan-only behavior even when the YAML says `execute: true`.

For a real run, set `execute: true`, enable `reference.auto_build.execute` when
using auto-build, and use a fresh `output_dir`. A clean installation normally
builds a `custom` reference first, then passes the generated
`public-reference.zip` in `analysis.yml`. An outer `execute: true` with
`reference.auto_build.execute: false` is rejected as ambiguous.

## FASTQ validation

`validate_fastq: true` performs full-file FASTQ and gzip validation and checks
paired-read names and counts. Use `false` only when another validated system
has already performed the same checks.
