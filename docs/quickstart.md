# Quick start

## 1. Confirm the runtime

```bash
glycornascout doctor
```

Resolve every missing item before starting a full FASTQ analysis.

## 2. Select a workflow

```bash
glycornascout catalog --route rna
glycornascout catalog --route site
```

Use the [workflow selection guide](workflows/index.md) for biological context.

## 3. Prepare FASTQ and design files

FASTQ files remain on local or shared storage and are referenced by path. The
YAML design declares the workflow, species, reference mode, samples and
analysis parameters.

## 4. Validate the configuration

Set:

```yaml
execute: false
```

Then run:

```bash
glycornascout identify --config analysis.yml
```

This creates the task configuration without starting Snakemake.

## 5. Run the analysis

Set `execute: true` and run:

```bash
glycornascout identify --config analysis.yml
```

## 6. Open the result

The result root contains:

```text
analysis/result/
  candidates.tsv
  evidence.tsv
  qc.tsv
  candidate-annotations.json
  rna-distribution.json
  native-results.tar.gz
config.yaml
task-binding.json
glycornascout-run.json
report.html
```

See [Output layout](output-layout.md) for fields and downstream links.
