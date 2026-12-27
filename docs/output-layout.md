# Output layout

```text
<output_dir>/
  analysis/
    native/
    public/
      candidates.tsv
      evidence.tsv
      candidate-annotations.json
      result-sections.json
      rna-distribution.json
      samples.tsv
      alignment.tsv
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
  config.json
  effective.json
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
`identify` and `AnalysisResult` link to the result files under `analysis/public/`.
Their `configuration` field points to `config.json`, the normalized
configuration. `effective.json` records the resolved settings: `planned` means
configuration validation only, and `bound` means the native inputs are ready.
A completed `glycornascout-run.json` marks the result as complete. A `planned`
directory can be upgraded to execution with the same `output_dir` when
`execute` is the only changed field; any other input, reference, workflow,
parameter or sample-design change stops before execution. A `bound` directory can resume
with the same configuration. Choose a new `output_dir` after any other input,
reference, workflow, parameter or sample-design change.
The task-local `config.yaml`, workflow log, records of the tools and commands
used, and original result files retain what is needed to replay the workflow. The `native` export
contains the projected archive. Use it for public sharing, and use the
task-local original when reproducing the native execution.
`distribution()` keeps native count units and separates unavailable counts
from an empty set of selected candidates. `reproduction()` lists the saved
effective parameters and available public run records. Group-specific native
configurations stay in the original task directory.

## Candidate fields

Fields vary by native workflow. Shared links include:

- native candidate identity;
- public RNA or site identity;
- the workflow's original statistical evidence;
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

Coordinates follow the workflow's original coordinate definitions. Genomic intervals use 0-based
half-open coordinates with explicit strand.

## Run metadata

`glycornascout-run.json` records:

- package workflow and route;
- native runtime paths;
- task configuration path;
- candidate path;
- candidate, evidence and annotation artifact paths, sizes, row/record counts
  and SHA-256 values;
- the `Candidate-NNNNNN` IDs assigned in candidate-row order;
- report path;
- Python runtime.

For run records with an artifact list (`schema_version: 2`), the result reader
rejects a missing `committed` status, a `staging` record, a path outside
`analysis/public`, a size or checksum mismatch, a row-count mismatch, a
non-public candidate ID, or annotations that refer to unknown candidates.
Public candidate list, lookup, annotations and export therefore share the one
ordered namespace recorded in the run record. A task that uses
`.glycornascout-run-state.json` is readable publicly only after a completed run
validates every public artifact. `failed` and `staging` tasks are
rejected even when candidate tables remain on disk; only GlycoRNAScout itself
reads a `staging` result before it is complete.

New run records use `schema_version: 3` and `path_schema: task-relative-v1`.
They additionally record `result-sections.json` and `rna-distribution.json`;
`samples.tsv` and `alignment.tsv` are optional when the native workflow emits
them. `sections()`, `distribution()`, candidate views and every public export
revalidate the run record with `status: committed` before reading. Once a run
record is committed, it is the authoritative read path even if a stale state
file still says `staging`.

A complete task directory can be moved without rewriting scientific files.
The task-relative run record continues to resolve against its new root:

```bash
mv /path/to/completed-task /path/to/new-parent/completed-task
glycornascout results migrate --result /path/to/new-parent/completed-task --dry-run
glycornascout results migrate --result /path/to/new-parent/completed-task
glycornascout export \
  --result /path/to/new-parent/completed-task \
  --kind candidates \
  --out /path/to/candidates.tsv
```

`migrate` validates every recorded result file before writing. Its first real
migration preserves the previous run record as
`.glycornascout-run.pre-relative-paths.json`. A path outside the task directory,
a missing file, a changed byte, a malformed candidate join or a damaged
annotation record leaves public reads disabled until the migrated run record and
every file it lists pass validation.

A public result directory without a run record is rejected. Supported compatibility
paths are explicit: an older run record without a status field remains readable,
and a native result created before run records were introduced requires
`.glycornascout-result-compatibility.json` with
`kind: legacy-result` and `candidate_namespace: native`. The bundled example is
unpacked from the wheel with a checksum-pinned `kind: packaged-example` marker. Native
candidate connection keys from either path are projected once, in candidate-row
order, to the same `Candidate-NNNNNN` namespace used by lookup, annotations,
evidence and exports.

For a bundled installation, `runtime.selection.unified_root` and
`runtime.selection.registry_directory` point to the verified runtime
unpacked from the wheel. `source_unified_root` and
`source_registry_directory` preserve the upstream build provenance.

The task configuration, native configuration and `native-results.tar.gz`
retain the complete scientific and reproducibility record.

`keep_intermediates: false` removes `analysis/native/data` after conversion and
report generation. Cohort tables, native configuration, sample reports, logs,
references and the compressed native result archive remain. Set
`keep_intermediates: true` to retain bulk alignment and preprocessing files.

`analysis/motif/` appears when `AnalysisConfig.motif` is set or
`identify --motif` is used with a site-level workflow.

Standalone `tool --motif` writes its selected `mode` to the native
`request.json` and `result.json`. Site mode uses `sequences.fasta` plus
`sites.tsv`; RNA mode uses `positive.fasta`, `control.fasta` and an optional
`annotations.tsv`.
