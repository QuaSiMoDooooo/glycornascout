# General Pipeline

Use General Pipeline when you need an RNA-level enrichment comparison or an
Input-only abundance analysis and can supply a reference with the rPAL source
roles. For a published capture-specific design, choose one of the 12 literature
workflows in the [selection guide](index.md).

Set the analysis mode and supply FASTQ files with a compatible reference.
General Pipeline supports seven core species. See
[non-core species](../reference-auto-build.md#ensembl-only-non-core-workflows)
for Ensembl-based reference options.

## Analysis modes

- `enrichment_comparison` (default): every experimental group must contain
  `input` and `enriched` libraries. The comparison uses pooled exact
  right-tail Fisher tests, independent BH correction, RPM fold change and
  fractional molecule estimates.
- `abundance_detection`: accepts `input` libraries only. Results retain count,
  RPM, TPM and passing-library conditions without enrichment P/FDR values.

Single-end and paired-end inputs are inferred automatically. An explicit
`read_layout` must match the supplied files. Paired-end analysis uses
concordant pairs and counts each fragment once.

## Preprocessing and execution

The default `preprocessing_preset` is `none`: no trimming and no UMI capture.
Select `rpal-compatible` explicitly for the two-pass Cutadapt preset with the
R1 5-prime 12-nt UMI. Use `custom` with an explicit preprocessing block for
other Cutadapt settings.

New tasks use `cutadapt-em-v2`. `cutadapt-em-v1` and `legacy-primary-v1` are
retained only for reading saved historical results and are rejected for new
submissions. The default `em_max_iterations` is 30 and `em_tolerance` must be
strictly between 0 and 1.

## Input example

```yaml
workflow: General Pipeline
species: mouse
reference:
  mode: custom
  root: /data/references/mouse-general
samples:
  - sample_id: input-1
    condition: input
    group: culture
    replicate: "1"
    fastq1: /data/fastq/input-1_R1.fastq.gz
  - sample_id: enriched-1
    condition: enriched
    group: culture
    replicate: "1"
    fastq1: /data/fastq/enriched-1_R1.fastq.gz
output_dir: /data/results/general-enrichment
threads: 8
execute: true
```

The default mode is `enrichment_comparison`. For abundance detection, set
`quantification_mode: abundance_detection` and supply only `input` libraries.

## Run

```bash
glycornascout identify --config general.yml --dry-run
glycornascout identify --config general.yml
```

The first command forces a dry run and writes only `config.json` and
`effective.json`, even when `execute: true` is set in the YAML. The second
command omits `--dry-run` and runs the analysis. Reusing the same directory for
execution is allowed only while the analysis settings are unchanged. A
different input, reference, workflow or parameter requires a new directory.

```python
from glycornascout import GlycoRNAScout

client = GlycoRNAScout()
result = client.identify("general.yml")
print(result.workflow, result.candidates, result.evidence)
```

## Reference sources

A custom root contains `web-reference.json` and the source files declared by
its manifest. A custom bundle is a ZIP of that root. Prepared references are
not shipped in the wheel; use a custom root, custom bundle or the package
reference auto-build path.

The General reference roles are `transcripts`, `transcript_family`,
`rna_metadata`, `rna_coordinates` and `rna_catalog`. See the
[supported species and sources](../support-matrix.md) page for the species and
role matrix.

## Outputs

Completed runs write `analysis/public/` and `analysis/result/` products,
including `candidates.tsv`, `evidence.tsv`, `qc.tsv`,
`candidate-annotations.json`, `rna-distribution.json`, `report.html`,
`config.yaml`, `effective.json`, `task-binding.json` and
`glycornascout-run.json`. The binding records immutable input FASTQ and
custom-reference source digests; a rerun rejects changed source content before
rewriting task outputs.
