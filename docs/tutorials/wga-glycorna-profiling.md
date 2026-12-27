# WGA glycoRNA profiling full FASTQ tutorial

This tutorial runs the WGA glycoRNA profiling workflow from public FASTQ data
through a task-local reference, candidate and evidence tables, annotation, and
an optional RNA-level motif analysis. It uses the installed wheel, its
native bootstrap, and public source files.

## Public example data

The example comes from GEO series
[GSE224128](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224128) and
uses the following paired Input and WGA runs:

| Role | SRA run | Public link |
| --- | --- | --- |
| pMN Input | SRR27034834 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR27034834) |
| pMN WGA | SRR27034830 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR27034830) |

The two runs are one matched source cohort. They are independent libraries for
the dynamic `N=2` prefilter. This example uses only these two matched
libraries.

## 1. Install and prepare native tools

Install the wheel using the GitHub Releases or source installation instructions in [Installation](../installation.md), then prepare native tools:

```bash
glycornascout bootstrap --execute
glycornascout doctor --json
```

`doctor` must return status 0. It checks the Python environment, the bundled
workflow runtime, the native tool install directory, the three pinned tool environments, and
the actual `RNA` import used by the secondary-structure worker. A failed row
contains the suggested fix.

## 2. Download the public FASTQ files

Install the NCBI SRA Toolkit and fetch the two runs:

```bash
mkdir -p inputs
prefetch SRR27034834 SRR27034830
fasterq-dump --split-files --skip-technical --outdir inputs \
  SRR27034834 SRR27034830
gzip -f inputs/SRR27034834.fastq inputs/SRR27034830.fastq
```

For a smaller local smoke test, subsample each FASTQ before running the
workflow. Record the sampling seed and retain the original files. The
maintainer acceptance snapshot below used a fixed 250,000-read subset.

<a id="3-build-the-reference-by-scientific-name"></a>

## 3. Build the reference by species name

Species lookup recognizes `mouse` and `Mus musculus` and records the
assembly, source roles, URLs, filenames, checksums, and release identity:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species "Mus musculus" \
  --out refs/mouse-wga \
  --build
```

The build writes `refs/mouse-wga/public-reference.zip` and
`refs/mouse-wga/source-download.json`. The ZIP contains the reference inputs
and annotations without prebuilt indexes; each task builds its alignment indexes inside its task directory.

To reuse the same verified sources without network access:

```bash
glycornascout reference \
  --workflow "WGA glycoRNA profiling" \
  --species mouse \
  --out refs/mouse-wga \
  --build \
  --offline
```

If a source is unavailable, the command reports the role and provider
details. Cache reuse requires a file with the matching origin and checksum.

<a id="4-write-the-analysis-contract"></a>

## 4. Write the analysis configuration

Save this as `wga-glycorna.yml`:

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: custom
  bundle: refs/mouse-wga/public-reference.zip
samples:
  - sample_id: pMN_Input
    condition: Input
    group: pMN
    replicate: "1"
    template_role: pMN_Input
    fastq1: inputs/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    template_role: pMN_WGA
    fastq1: inputs/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: results/pMN-wga
threads: 8
validate_fastq: true
execute: true
```

`template_role` binds the sample to the selected workflow template. The
condition and group drive the matched capture/Input comparison. The public
workflow ID is stored in `effective.json`; internal engine keys remain inside
the engine.

## 5. Plan, execute, and inspect

Write a plan to inspect the configuration without reading FASTQ content or
creating a reference index:

```bash
glycornascout identify --config wga-glycorna.yml --dry-run
```

Then execute the analysis with the same configuration in the same directory:

```bash
glycornascout identify --config wga-glycorna.yml
```

The execution validates in this order:

1. all sample files and the reference ZIP are read and validated;
2. the reference inputs and annotations are unpacked into the task;
3. the native workflow builds its indexes and runs the FASTQ analysis;
4. candidates, evidence, annotations, statistics, and the run record are validated;
5. `glycornascout-run.json` is committed only after the public result is
   complete.

The resulting layout is:

```text
results/pMN-wga/
  config.json
  effective.json
  config.yaml
  task-binding.json
  glycornascout-run.json
  report.html
  analysis/result/
    candidates.tsv
    evidence.tsv
    qc.tsv
    candidate-annotations.json
    rna-distribution.json
    result-source-contract.json
    native-results.tar.gz
```

Use the run record to decide whether the result is complete:

```text
{
  "status": "committed",
  "workflow": "WGA-glycoRNA-profiling",
  "species": "mouse",
  "requested_species": null
}
```

The exact fields are documented in [Output layout](../output-layout.md). A run
record with `status: committed` marks a complete result.
`requested_species` keeps the original spelling only when it differs from the
normalized public species value.

## 6. What the RNA-level result means

The native analysis collapses exact sequences, maps ncRNA and genome
candidates, uses all mapped reads as the denominator, applies a strict
prefilter of `count > counts_per_library * N`, and tests capture/Input
enrichment with a one-sided right-tail Fisher test and independent BH
families. The effective threshold and library count are written to the result
metadata.

The maintainer acceptance snapshot for the public two-run example, using a
fixed 250,000-read subset, produced:

| Quantity | Observed |
| --- | ---: |
| Candidates | 39 |
| Evidence rows | 39 |
| Annotation records | 39 |
| Genome candidates | 0 |
| Independent libraries | 2 |
| Prefilter | count > 60 |
| Input mapped reads | 62,442 |
| WGA mapped reads | 94,714 |
| Tested exact sequences | 186 |
| Count unit | weighted reads |

The first two public candidate rows have this shape:

```text
candidate_id	evidence_level	locus	rna_id	rna_type	evidence_state	description	sequence	enriched_comparisons	native_contrast_count	native_method	genomic_intervals	location_assemblies	reference_intervals	reference_location_kind	sequence_length	sequence_lengths	length_basis	location_status	location_reason
Candidate-000001	rna		URS00027E1AA4_10090	rRNA	rna_enrichment_candidate	URS00027E1AA4_10090	AAATCGGTCGTCCGACC	pMN:WGA	1	GlycoRNA enrichment / matched capture-Input right-tail Fisher test / BH / RNA-type annotation				rna_reference	17	17	Candidate sequence	not_provided	No verified genomic mapping is supplied for the selected RefSeq RNA accession; RNA-reference fragment coordinates are retained
Candidate-000002	rna		URS000066DC72_10090	snRNA	rna_enrichment_candidate	URS000066DC72_10090	AAATGGATTTTTGGAACTAGGAGT	pMN:WGA	1	GlycoRNA enrichment / matched capture-Input right-tail Fisher test / BH / RNA-type annotation				rna_reference	24	24	Candidate sequence	not_provided	No verified genomic mapping is supplied for the selected RefSeq RNA accession; RNA-reference fragment coordinates are retained
```

The `Candidate-*` key is the stable public result identifier. Counts, mapped
denominators, Fisher p-values, BH FDR, RPM fold, and annotation fields are in
the corresponding evidence and statistics files. The runnable snapshot and all
three public files are available under
[the public result page](../examples/wga-pmn-real-subset.md).

## 7. Export and downstream analysis

Export the candidate table and annotations:

```bash
glycornascout export \
  --result results/pMN-wga \
  --kind candidates \
  --out exports/pMN-wga-candidates.tsv

glycornascout export \
  --result results/pMN-wga \
  --kind annotations \
  --out exports/pMN-wga-annotations.json
```

Run RNA-level motif analysis with the complete positive and control FASTA
files. Exact duplicates are removed within each group, and each group must
retain at least five distinct sequences:

```bash
glycornascout tool \
  --motif \
  --motif-mode rna \
  --species mouse \
  --positive-fasta inputs/positive.fa \
  --control-fasta inputs/control.fa \
  --motif-annotations inputs/annotations.tsv \
  --motif-methods ame,fimo,streme \
  --out results/pMN-wga-rna-motif
```

The output records `mode: "rna"`, complete-sequence coordinates, deduplication
statistics, AME enrichment, FIMO occurrences, STREME discovery, library
identity, and SHA-256 checksums. A run with zero significant motifs completes
normally and is a valid scientific result.

## 8. Re-run and recovery

The same directory can be reused when the saved configuration is identical. Run
the original command again; the native execution layer invokes Snakemake with
`--rerun-incomplete`.

```bash
glycornascout identify --config wga-glycorna.yml
```

If the run record is `failed` or `staging`, inspect
`.glycornascout-run-state.json` first. Keep completed results and bound task
files unchanged. If the input, reference, workflow, species, or parameters
changed, use a new output directory.

## 9. Scientific scope and troubleshooting

This workflow reports enrichment of exact captured RNA sequences relative to
the matched Input using this workflow's coordinate model. The reference must
contain the complete selected library; a task-local annotation failure is
reported with the error detail.

Common checks:

- `doctor` reports a missing native tool: run `bootstrap --execute`;
- the reference build reports a missing role: inspect `auto-build.yml` and
  the source role, then retry with a complete source;
- the output directory contains a different plan: use a new directory;
- FASTQ validation fails: confirm the path, compression, and read structure;
- a motif group has fewer than five distinct sequences: add enough valid
  distinct sequences to reach five.

For complete CLI and Python API signatures, see [CLI](../cli.md),
[Python API](../python-api.md), and [Reference auto-build](../reference-auto-build.md).
