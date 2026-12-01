# Output layout

```text
<output_dir>/
  analysis/
    native/
    result/
      candidates.tsv
      evidence.tsv
      qc.tsv
      candidate-annotations.json
      rna-distribution.json
      native-results.tar.gz
  report.html
  native-template/
  reference-runtime/
  config.yaml
  configuration.json
  glycornascout-run.json
  native-samples.tsv
  workflow.log
```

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

The native `configuration.json` and `native-results.tar.gz` retain the complete
scientific and reproducibility record.
