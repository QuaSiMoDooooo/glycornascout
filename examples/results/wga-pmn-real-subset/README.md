# WGA glycoRNA profiling public example result

This directory contains the de-identified public result files from a real
two-library WGA glycoRNA profiling run. The result was produced by the packaged
WGA glycoRNA profiling workflow from the source accessions below; it is not a synthetic
schema fixture.

## Inputs

| Role | GEO/SRA run | FASTQ records | FASTQ SHA-256 |
| --- | --- | ---: | --- |
| pMN Input | SRR27034834 | 250,000 | `43e1fea066d672979965d0a6b43f23a53bd32643aeaf91a81fd2a5a7f83038d9` |
| pMN WGA | SRR27034830 | 250,000 | `3f53d6602b1177a6c6b858fd619900d0eb23eb9c45176784eed6f5d05e2a4aa0` |

Both runs belong to GEO series GSE224128 and form one matched pMN Input/WGA
library pair. The maintained snapshot contains exactly 250,000 records per
run. It was generated as a fixed prefix of each public FASTQ and archived with
the checksums above.

## Reference and parameters

- Workflow: `WGA glycoRNA profiling`
- Species: mouse
- Assembly: GRCm39
- Reference mode: source-only `custom` reference
- Required roles: genome, adapter FASTA and ncRNA FASTA
- Count prefilter: `count > 30 * N`, with `N=2`
- Candidate gates: independent BH FDR `< 0.05` and RPM fold `>= 4`
- Count unit: weighted reads

The reference package was materialized inside the task before index creation.
No Web application, MongoDB instance or Web runtime was used.

## Reproduction

Download the public runs with the SRA Toolkit:

```bash
mkdir -p inputs
prefetch SRR27034834 SRR27034830
fasterq-dump --split-files --skip-technical --outdir inputs \
  SRR27034834 SRR27034830
```

Create a fixed 250,000-record prefix. Recompressing can change the gzip byte
stream even when the underlying records are identical:

```bash
for run in SRR27034834 SRR27034830; do
  seqkit head -n 250000 "inputs/${run}.fastq" |
    gzip -n > "inputs/${run}.250k.fastq.gz"
done
```

Build the source-only reference and configure the analysis:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out references/mouse-wga \
  --build
```

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
samples:
  - sample_id: pMN_Input
    condition: Input
    group: pMN
    replicate: "1"
    template_role: pMN_Input
    fastq1: inputs/SRR27034834.250k.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: inputs/SRR27034830.250k.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: results/wga-pmn-example
threads: 16
validate_fastq: true
execute: true
```

```bash
glycornascout identify --config analysis.yml --dry-run
glycornascout identify --config analysis.yml
```

Inspect or export the public result:

```bash
glycornascout export \
  --result results/wga-pmn-example \
  --kind candidates \
  --out exported-candidates.tsv
glycornascout export \
  --result results/wga-pmn-example \
  --kind annotations \
  --out exported-annotations.json
```

## Published result files

| File | Rows/records | Bytes | SHA-256 |
| --- | ---: | ---: | --- |
| `candidates.tsv` | 39 | 16,575 | `45a92c071590badf8dd035bacf8b4f4f9d31eba7392b4c43f4086315e5087405` |
| `evidence.tsv` | 39 | 31,394 | `5f946c58fc27d0d091e7a6e81defe6e20064d67bf2262f6edc38efbd670f37c6` |
| `candidate-annotations.json` | 39 candidates | 45,557 | `a856391160d73df66b8e8a5b9bb4d76cdb049a8fce805395445b780fd07d8acd` |

The first candidate is `Candidate-000001`, reference RNA
`URS00027E1AA4_10090`, sequence `AAATCGGTCGTCCGACC`. The evidence file records
141 WGA reads and 5 Input reads against mapped denominators of 94,714 and
62,442 reads, respectively.

These files contain only public accessions, RNA identifiers, sequences,
coordinates and analysis fields. They contain no local account names, server
paths, credentials or Web task metadata.
