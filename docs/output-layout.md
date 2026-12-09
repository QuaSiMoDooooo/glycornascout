# Output layout

```text
<output_dir>/
  analysis/
    native/
    result/
      candidates.tsv
      evidence.tsv
      qc.tsv
      alignment-summary.json
      candidate-annotations.json
      rna-distribution.json
      native-results.tar.gz
    motif/
      inputs/
      run/
      motif-result.json
  report.html
  native-template/
  reference-runtime/
  config.yaml
  task-binding.json
  glycornascout-run.json
  native-samples.tsv
  workflow.log
```

Prepared-reference tasks also retain `reference-source-binding.json` and the
task-local `reference-runtime/`. Auto-build or uploaded tasks add
`reference-build.json`. The native configuration is stored under
`native-template/main/config/config.json`; `native-results.tar.gz` includes
the original workflow count and statistics tables. Multi-group tasks keep
independent native tables per group; the public tables preserve group labels.
Use `ResultRepository.sections()` for samples, comparisons, alignment, QC and
evidence summaries, and `export_table()` for the corresponding Web TSV
projection of candidates, evidence, samples or alignment. Exports leave the
native identifiers and values on disk unchanged.
`distribution()` keeps native count units and separates unavailable counts
from an empty set of selected candidates. `reproduction()` lists the saved
effective parameters and task-local records, including each group's native
configuration when the workflow executes groups independently.

## Candidate fields

Fields vary by native workflow. Shared links include:

- native candidate identity;
- public RNA or site identity;
- native evidence unit;
- condition and comparison;
- source annotation;
- sequence or coordinate fields where defined.

## Annotation fields

`candidate-annotations.json` separates:

- primary reference ID and RNA name;
- alternate IDs and names;
- genomic intervals;
- RNA or source-sequence intervals;
- length and length basis;
- source records and unresolved mapping reasons.

Coordinates follow the native route contract. Genomic intervals use 0-based
half-open coordinates with explicit strand.

## Run metadata

`glycornascout-run.json` records:

- package workflow and route;
- native runtime paths;
- task configuration path;
- candidate path;
- report path;
- Python runtime.

The task configuration, native configuration and `native-results.tar.gz`
retain the complete scientific and reproducibility record.

`keep_intermediates: false` removes `analysis/native/data` after conversion and
report generation. Cohort tables, native configuration, sample reports, logs,
references and the compressed native result archive remain. Set
`keep_intermediates: true` to retain bulk alignment and preprocessing files.

`analysis/motif/` appears when `AnalysisConfig.motif` is set or
`identify --motif` is used with a site-level workflow.
