# GlycoRNA RT-stop mapping full FASTQ tutorial

This tutorial runs the site-level GlycoRNA RT-stop mapping workflow from
public FASTQ data through a task-local source reference, RT-stop site calling,
genomic projection, direct RNA annotation, public result export, and optional
site-level motif analysis.

## Public example data

The example comes from GEO series
[GSE136967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136967). It
uses two Input and two Enriched technical source runs from the H9 cohort:

| Role | SRA run | Public link |
| --- | --- | --- |
| H9 Input run 1 | SRR10075168 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075168) |
| H9 Input run 2 | SRR10075169 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075169) |
| H9 Enriched run 1 | SRR10075170 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075170) |
| H9 Enriched run 2 | SRR10075171 | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRR10075171) |

The four runs preserve the native experiment design: one source group has at
least two Input and two Enriched independent records. Technical source runs
remain visible as technical records and are not silently collapsed into one
sample.

## 1. Install and prepare native tools

```bash
python -m pip install --upgrade pip
python -m pip install "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
glycornascout bootstrap --execute
glycornascout doctor --json
```

The site workflow uses the pinned Bowtie2 2.4.4 environment and the packaged
RT-stop runtime. `doctor` checks both, along with Python imports, the native
tool prefix, and the three bootstrap environments. Resolve every failed row
before continuing.

## 2. Download the public FASTQ files

```bash
mkdir -p inputs
prefetch SRR10075168 SRR10075169 SRR10075170 SRR10075171
fasterq-dump --split-files --skip-technical --outdir inputs \
  SRR10075168 SRR10075169 SRR10075170 SRR10075171
gzip -f \
  inputs/SRR10075168.fastq \
  inputs/SRR10075169.fastq \
  inputs/SRR10075170.fastq \
  inputs/SRR10075171.fastq
```

The maintainer acceptance snapshot below used a fixed 250,000-read subset of
each public run. Record any local subsampling seed and retain the original
FASTQ files.

## 3. Build the reference by scientific name

The reference combines repeat, tRNA, genome, annotation, metadata, compatible
annotation, and reference-locus roles:

```bash
glycornascout reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species "Homo sapiens" \
  --out refs/human-rtstop \
  --build
```

The build writes `refs/human-rtstop/public-reference.zip` and
`refs/human-rtstop/source-download.json`. The public ZIP remains source-only.
Task-local indexes are created under the analysis directory and are not mixed
into the published reference identity. For human RT-stop mapping the build
records the fixed human method contract and includes `repeat-segments.tsv`
and `trna-sequences.tsv` with the Repeat and post-CCA tRNA rules.

For offline reuse:

```bash
glycornascout reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out refs/human-rtstop \
  --build \
  --offline
```

Offline reuse verifies the source IDs, roles, origins, and checksums recorded
in `auto-build.yml`. It never falls back to a same-named file from another
provider.

## 4. Write the analysis contract

Save this as `rt-stop-mapping.yml`:

```yaml
schema_version: 1
workflow: GlycoRNA RT-stop mapping
species: human
reference:
  mode: custom
  bundle: refs/human-rtstop/public-reference.zip
samples:
  - sample_id: H9_Input_run1
    condition: Input
    group: H9
    replicate: "1"
    template_role: SRR10075168
    fastq1: inputs/SRR10075168.fastq.gz
  - sample_id: H9_Input_run2
    condition: Input
    group: H9
    replicate: "2"
    template_role: SRR10075169
    fastq1: inputs/SRR10075169.fastq.gz
  - sample_id: H9_Enriched_run1
    condition: Enriched
    group: H9
    replicate: "1"
    template_role: SRR10075170
    fastq1: inputs/SRR10075170.fastq.gz
  - sample_id: H9_Enriched_run2
    condition: Enriched
    group: H9
    replicate: "2"
    template_role: SRR10075171
    fastq1: inputs/SRR10075171.fastq.gz
parameters:
  log2fc_strict_threshold: 1
  mapq: 30
output_dir: results/h9-rtstop
threads: 16
validate_fastq: true
execute: true
```

The public workflow ID is written to the effective contract. Internal engine
keys are not part of the public interface and are rejected as input machine
IDs.

## 5. Plan and execute

```bash
glycornascout identify --config rt-stop-mapping.yml --dry-run
glycornascout identify --config rt-stop-mapping.yml
```

The execution lifecycle is:

1. validate all FASTQ files, reference resources, and sample design;
2. materialize the source-only reference under the task;
3. run branch-specific RT-stop calling and source-site aggregation;
4. project source sites to genomic coordinates and attach direct RNA
   annotations;
5. validate candidates, evidence, conservation counts, and public receipts;
6. commit `glycornascout-run.json` only after the public result is complete.

The output layout is:

```text
results/h9-rtstop/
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
    archive-comparison.json
    rt-stop-statistics.tsv.gz
    native-results.tar.gz
```

## 6. What the site-level result means

Each candidate is one public RT-stop source-site projection with an explicit
branch, source reference, source position, strand, genomic locus, and RNA
annotation. Genomic coordinates use 0-based, half-open intervals. The locus
column carries the public display coordinate; internal source-site and
reference identifiers remain available only for programmatic joins.

The maintainer acceptance snapshot for the public H9 example, using fixed
250,000-read subsets, produced:

| Quantity | Observed |
| --- | ---: |
| Candidate rows | 40,658 |
| Evidence rows | 40,658 |
| Annotation records | 2,578 |
| All RT-stop sites | 1,330 |
| Enriched source sites | 691 |
| Source-site assignments | 691 |
| Projected enriched sites | 854 |
| Unprojectable source sites | 94 |
| Unique annotated sites | 484 |
| RNA coordinate entities | 9,111 |
| Enriched sites without assignment | 0 |
| Assignments without enriched site | 0 |
| Duplicate assignment IDs | 0 |

The first seven columns of the exported candidate table have this shape. The
public `export` command assigns stable `Candidate-*` identifiers:

```text
candidate_id	evidence_level	locus	rna_id	rna_type	annotation_locus	description
Candidate-000001	site	15:25041994-25041995(+)	URS000011E0DE_9606	snoRNA	15:25041973-25042040(+)	SNORD109B
```

Internal source-site and reference join keys are intentionally omitted from
this excerpt. Use `locus`, `rna_id`, `annotation_locus`, `description`, and
annotation intervals for presentation and export.

The public receipt identifies the route and species:

```text
{
  "status": "committed",
  "workflow": "GlycoRNA-RT-stop-mapping",
  "species": "human",
  "requested_species": null
}
```

`requested_species` is populated only when the input name normalizes to a
different public value, such as `synthetic_fixture` to `custom`. For a core
value such as `human`, the normalized name is already preserved in `species`,
so the redundant field is `null`.

The source-site conservation checks in `rt-stop-statistics.tsv.gz` and the
native archive compare each enriched source site with its assignment exactly
once. Multiple genomic projections do not duplicate the original source count.

## 7. Export the public result

```bash
glycornascout export \
  --result results/h9-rtstop \
  --kind candidates \
  --out exports/h9-rtstop-candidates.tsv

glycornascout export \
  --result results/h9-rtstop \
  --kind evidence \
  --out exports/h9-rtstop-evidence.tsv

glycornascout export \
  --result results/h9-rtstop \
  --kind annotations \
  --out exports/h9-rtstop-annotations.json
```

Exports use public workflow identifiers and never expose internal engine keys
or legacy workflow names. The same sanitization applies to CLI JSON output,
FASTA headers, TSV fields, and user-visible errors.

## 8. Site-level motif analysis

The site motif tool reads the task's native all-RT-stop table, selects the
configured group, and extracts oriented 51-nt windows from the task reference:

```bash
glycornascout tool \
  --motif \
  --motif-mode site \
  --site-result results/h9-rtstop \
  --group H9 \
  --motif-methods ame \
  --out results/h9-rtstop-site-motif
```

`--flank` defaults to 25 bases per side and `--max-per-label` defaults to
10,000 sites before filtering. Windows with fewer than 26 known bases are
removed. The result records the input and library SHA-256 identities and keeps
site-level and RNA-level coordinates separate.

## 9. Re-run, recovery, and scientific scope

Rerun the original command for an interrupted result whose saved contract is
otherwise identical. The native execution layer invokes Snakemake with
`--rerun-incomplete`; there is no separate public rerun command:

```bash
glycornascout identify --config rt-stop-mapping.yml
```

If `glycornascout-run.json` is absent or not `committed`, the result is not
complete. Inspect `.glycornascout-run-state.json` and `task-binding.json`
before retrying. Do not edit bound files or reuse the directory for a different
sample design.

The workflow reports RT-stop sites and their mapped RNA context. It preserves
the native source-site count while allowing multiple genomic projections and
direct RNA annotations. A projection failure is recorded as an explicit
unprojectable reason rather than being replaced by a guessed locus.

Common checks:

- each Input and Enriched group has at least two independent records;
- the reference contains every required source role;
- `doctor` reports a valid Bowtie2 2.4.4 environment;
- the source-site assignment table has no missing or duplicate IDs;
- candidate and evidence files are read from `analysis/result`, not from an
  incomplete `analysis/public` directory.

For BLAST, secondary structure, and shared tool semantics, see
[Tools](../tools.md) and [Result-linked tools](tools.md).
