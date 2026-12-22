# Stage 3 Auto-build end-to-end execution

Recorded: 2026-12-22T18:53:42+08:00

## Frozen installation and evidence boundary

- Package worktree commit: `a5972ec54ac0ba4c15a96d484326a7c3165b0f4f`.
- Candidate wheel: `scratch/wheels/stage3-a5972ec/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`.
- Wheel SHA-256: `90810dedc26f94815853aa676e159c4f516f4f08db7127233643d70d15d89dc6`.
- Isolated runtime: `scratch/venv-runtime`, Python 3.11.16; commands ran from
  `/tmp` with `PYTHONPATH` unset.
- Installed import path:
  `scratch/venv-runtime/lib/python3.11/site-packages/glycornascout/__init__.py`.
- `doctor` passed all 40 checks.
- The evidence below distinguishes complete real FASTQ executions, a real
  paired technical subset, independent reference compilation checks, and
  result reopening through the installed public API.

## Scenario results

### Human: GlycoRNA RT-stop mapping

- Public workflow: GlycoRNA RT-stop mapping, site-level, H9 four-run design
  (`SRR10075168`, `SRR10075169` Input; `SRR10075170`, `SRR10075171`
  Enriched).
- Auto-build resolution: `Homo sapiens`, assembly `GRCh38.p14`, fixed human
  RT-stop reference schema `cell21-paperlike-repeat-trna-v1`, revision
  `paperlike-unified-sources-v3`.
- First cold-start attempt (`human-full.yml`): exit 1 after 49:24.72, max RSS
  83,712 KiB. The official RNAcentral sequences download stopped after five
  attempts (`peer closed connection without sending complete message body`)
  before reference compilation, indexing or FASTQ analysis. Transaction
  rollback removed that attempt's partial download.
- Successful retry (`human-full-retry-1.yml`): the same round's 13 verified
  official files were supplied through an explicit local-source YAML with
  `allow_network: false`. The normal `identify` entry still performed source
  validation, compilation, task binding, FASTQ validation and analysis.
- Public source-only reference ZIP: 3,362,238,661 bytes, SHA-256
  `6f0ad5c229b5ad1fb32a52854cf0729d15a61c10c592e5c3a621a69db0adccb7`.
- Complete H9 four-run execution: exit 0, wall 2:53:19, CPU 324%, max RSS
  6,538,900 KiB; 11,927 public candidates across 10 RNA categories,
  `selected_total=2,068,734` RT-stop reads. The candidate count matches the
  previous H9 comparison, while the evidence boundary is a new execution of
  the current wheel and current reference.
- Whole-reference audit: 8,451 catalog IDs; 536 catalog records without a
  valid direct genomic occurrence all carry an explicit `projection_reason`
  (0 without reason); 527 catalog records absent from metadata/locus all carry
  an explicit reason (0 without reason). Repeat panel has 19 representatives
  with the fixed 393 nt spacer layout; tRNA has 354 rows, 285 with CCA added
  and 69 without addition, all 354 unique after post-CCA normalization.
- Built-in HTTP cold-start success is not claimed; the successful path proves
  that the package validates and compiles the same official source files and
  runs the full RT-stop execution when an explicit local-source YAML is used.

### Dog: General Pipeline abundance detection

- Public workflow: General Pipeline, abundance detection, single-end.
- Input: complete `SRR3659971` small-RNA library (2,917,037 reads).
- Auto-build resolution: Ensembl release 116, assembly `ROS_Cfam_1.0`,
  accession `GCA_014441545.1`, scientific name `Canis lupus familiaris`.
- Source-only reference ZIP: 213,274,687 bytes, SHA-256
  `c2a031aee0c0a2caaa52b0a0efc03dd6582372b848b1a388aafafb1e0ae23ab5`.
- Reference build: 22:38.42 wall, max RSS 224,764 KiB, 55,335 annotation
  units, audit passed.
- Complete FASTQ run: exit 0, wall 12:02.96, CPU 142%, max RSS 726,640 KiB;
  Cutadapt retained 2,537,238 reads; 1,782,369 alignment units / EM groups;
  EM converged in 8 iterations with conservation error `9.31e-10`.
- Public result: 11,656 candidates across 14 RNA types; all 11,656 candidates
  have direct genomic locations; 55,335/55,335 catalog IDs matched a unique
  coordinate row.
- Public outputs include candidates, evidence, annotations, sections,
  distribution, samples and alignment; `glycornascout-run.json` status is
  `committed`.

### Chicken: General Pipeline abundance detection

- Public workflow: General Pipeline, abundance detection, single-end.
- Input: complete `SRR10868942` small-RNA library (1,396,171 reads).
- Auto-build resolution: Ensembl release 116, assembly
  `bGalGal1.mat.broiler.GRCg7b`, accession `GCA_016699485.1`, scientific
  name `Gallus gallus`.
- Source-only reference ZIP: 304,768,348 bytes, SHA-256
  `919b16cf7b86041df6397ffca826d1e0c6e6cd792a6e4913f798d8c13fa03093`.
- Reference build: 19:01.98 wall, max RSS 282,396 KiB, 72,689 annotation
  units, audit passed.
- Complete FASTQ run: exit 0, wall 17:10.91, CPU 114%, max RSS 850,008 KiB;
  179,088 filtered fragments; 1,001,572 alignment units / EM groups; EM
  converged in 10 iterations with conservation error `6.98e-10`.
- Public result: 2,642 candidates across 14 RNA types; all 2,642 candidates
  have direct genomic locations; 72,689/72,689 catalog IDs matched a unique
  coordinate row.
- The earlier chicken 20,000-read technical subset succeeded and used explicit
  `score_min: L,0,-0.6`; a separate `subset-local` attempt was stopped by
  scope steering and is retained only as an aborted attempt, not as evidence.

### Bat: MERR HRP-seq missing-role recovery

- Normal Auto-build with `Eptesicus fuscus` first returned HTTP 400 from
  Ensembl and `MissingReferenceRolesError` for `genome` and `gtf`, writing an
  editable `auto-build.yml` template before indexing or FASTQ analysis.
- Manual recovery supplied same-assembly NCBI RefSeq `GCF_027574615.1`
  (`DD_ASM_mEF_20220401`) genome FASTA and GTF through an explicit
  `prepared-role` source YAML.
- Source-only reference ZIP: 648,167,545 bytes, SHA-256
  `dcc6b1badd5af048c31cc9f67bd4280a4cb846bcdb86f71b2813cb2605cd581c`;
  48 genome sequences, 30,977 GTF gene IDs, all 45 GTF sequence IDs present in
  the genome, 0 conflicting/invalid loci.
- Complete paired technical-subset run (two real 20,000-pair subsets):
  exit 0, wall 10:50.78, CPU 463%, max RSS 4,906,240 KiB. Reference download
  and compilation, HISAT2 index construction and both samples completed in
  one normal `identify` task; no retry was needed.
- Alignment and feature assignment: `SRR36489423_subset` 19,506/20,000 pairs
  matched (97.53%), 14,710 assigned; `SRR36489430_subset` 19,361/20,000
  matched (96.805%), 14,447 assigned.
- Saved count matrix has 25,846 features and 7,314 non-zero genes across the
  two samples. The two-library one-replicate-per-condition design has no
  residual degrees of freedom; `merr-deseq2.R` therefore writes a
  `descriptive` comparison with no P/FDR, and the public candidate count is
  intentionally 0. No threshold or FASTQ was changed to manufacture
  candidates.
- Source traceability check: all 7,314 non-zero saved feature IDs normalize
  from the native quoted representation to a unique GTF `gene_id`; all 7,314
  resolve to a gene name, sequence ID, strand and 0-based half-open genomic
  interval, and all 7,314 genes have at least one exon row. Example top
  expressed features: SPP1 (`NC_072474.1`, 331 total counts), ACTB
  (`NC_072478.1`, 295), THBS1 (`NC_072477.1`, 226). Receipt:
  `bat-source-traceability.json`.
- Candidate annotation export is empty (`candidate-annotations.json` total 0)
  because the comparison has zero candidate rows; source-level GTF annotation
  traceability is recorded separately from candidate annotation export.

## Result reopening and reference-coordinate audit

- A fresh installed-wheel Python process from `/tmp` with `PYTHONPATH` unset
  reopened all four tasks through the public API. For every scenario,
  `candidates.tsv`, `evidence.tsv`, `samples.tsv` and `alignment.tsv` exports
  matched the sealed files byte-for-byte; `annotations`, `distribution` and
  `reproduction` exports succeeded.
- Installed import path:
  `scratch/venv-runtime/lib/python3.11/site-packages/glycornascout/__init__.py`.
- Receipt: `result-consumption-all.json`.
- Whole-reference coordinate audit: Dog 55,335/55,335 catalog IDs have unique
  coordinate rows and 11,656/11,656 candidates have direct genomic locations;
  Chicken 72,689/72,689 catalog IDs and 2,642/2,642 candidates; Human 8,451
  catalog IDs with all 536 non-genomic records carrying explicit reasons and
  564/564 candidate annotation records with genomic locations; Bat 48 genome
  sequences and 30,977 GTF gene IDs with 0 GTF/genome sequence mismatches.
  Receipt: `reference-library-coordinate-audit-all.json`.

## Commands and reproducibility

- Human configuration:
  `test/auto-build-end-to-end/main/03-end-to-end-execution/data/human-full-retry-1.yml`.
- Dog configuration:
  `test/auto-build-end-to-end/main/03-end-to-end-execution/data/dog-full.yml`.
- Chicken configuration:
  `test/auto-build-end-to-end/main/03-end-to-end-execution/data/chicken-full.yml`.
- Bat configuration:
  `test/auto-build-end-to-end/main/03-end-to-end-execution/data/bat-full.yml`.
- The exact command template for every scenario is:

```bash
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export PIP_CACHE_DIR="$SCRATCH/cache/pip"
export CONDARC="$SCRATCH/cache/condarc"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
unset PYTHONPATH
cd /tmp
/usr/bin/time -v -o "$SCRATCH/logs/<scenario>.time" \
  "$SCRATCH/venv-runtime/bin/glycornascout" identify \
  --config "$WORKTREE/test/auto-build-end-to-end/main/03-end-to-end-execution/data/<scenario>.yml"
```

## Limitations and unverified scope

- The Human first cold-start attempt failed during the official RNAcentral
  download after five attempts (`peer closed connection without sending
  complete message body`), before reference compilation or FASTQ analysis.
  The successful retry used the 13 official files already fetched in this
  round through an explicit local-source YAML with `allow_network: false`.
  Built-in HTTP cold-start success is therefore not claimed.
- The Human successful run is a complete H9 four-run execution from verified
  official source files, but it is not a successful uninterrupted built-in
  HTTP download run.
- Bat is a 20,000-pair real technical subset for the recovery/engineering
  path, not a complete biological MERR experiment. Its one-replicate-per-
  condition design supports descriptive effects only and produces 0 public
  candidates by design.
- No production Web, MongoDB, production reference, original FASTQ or
  external source file was modified. No push, release tag, PyPI upload or
  Pages deployment was performed.
