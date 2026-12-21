# Scenario C: Human GlycoRNA RT-stop mapping, eight-run execution

## Scope and identities

- Scope: real raw FASTQ, human, site-level RT-stop cascade, HeLa and H9 groups with two independent Input and two independent Enriched libraries per group (8 runs total).
- Reference: frozen source-only human bundle with `reference_revision=paperlike-unified-sources-v3`, `reference_schema=cell21-paperlike-repeat-trna-v1`, `reference_snapshot=unified-2026-11-07-v1`.
- Public reference ZIP SHA-256: `03bc188fd8823ce78f75a00f9c8db2f6763c8b0d64978c9f71cfebaa5e338843`.
- Final installed wheel: `wheels/90a4a0a/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256 `b9e8536c4b095202ce8c4be6163cb49c3122c7910447fb064fcd646311ff3095`.
- Runtime manifest SHA-256: `89e418f1b563c8db250171d0b1d7b1ab25fe067e60d1dfff77c6d42c39bfe588`.
- Environment: isolated `scratch/venv`; `PYTHONPATH` unset; working directory `/tmp`.

## Actual command

```bash
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
cd /tmp
/usr/bin/time -v \
  -o "$SCRATCH/logs/cell21-rtstop-resume-90a4a0a-time.txt" \
  "$SCRATCH/venv/bin/glycornascout" identify \
  --config "$WORKTREE/test/real-world-end-to-end/main/03-cell21-rtstop/data/cell21-rtstop-full.yml"
```

The derived sample jobs use `threads: 4` inside the group configuration (outer Snakemake `--cores 8`); Bowtie2 therefore runs with the sample-job thread contract rather than inheriting `threads: 8` as its actual `-p` value.

## Attempts and resource receipts

| Attempt | Package | Outcome | Wall time | Max RSS | Exit |
|---|---|---|---:|---:|---:|
| First full scientific attempt | wheel `7130b38` (`78b2acba...`) | HeLa four-library quantification completed; failed before full H9 conversion because legacy task-root contract omitted `cell21_rtstop_filters` | 2:59:11 | 6,472,348 KiB | 120 |
| Intermediate repair attempts | wheels `191748f`, `1bfa2f4`, `fc0e78f` | Early/rejected recovery checks during bound-task reuse repair; no independent accepted scientific receipt. `fc0e78f` validated all FASTQ inputs then refused an existing Cell21 build output before execution. | 35:49.69 for the longest check | 155,280 KiB | 1 |
| Final resumed execution | wheel `90a4a0a` (`b9e8536c...`) | Completed with public outputs and `glycornascout-run.json` status `committed`; validated and reused preserved complete Cell21 build output instead of rebuilding | 2:39:49 | 6,262,208 KiB | 0 |

- Final attempt `/usr/bin/time` CPU: `266%`.
- HeLa quantification was produced by the first attempt and preserved; the final package identity validated reference/index hashes and completed the task outputs. H9 four-library quantification and both group result conversions completed in the final attempt; H9 Snakemake elapsed `2:01:51.690072`.
- The failed first-attempt scientific evidence is retained under `scenarios/cell21-rtstop/failed-attempt-7130b38-evidence/` and the final public output is under `scenarios/cell21-rtstop/full/`.

## Reference and method-resource receipts

- Reference build status: `completed`; `projection_policy=supplied_same_assembly_direct_source_map`.
- Repeat panel: 19 selected segments; source lengths sum to 16,036 nt, projected fragment lengths sum to 16,042 nt, spacer total 393 nt, and assembled container spans 16,429 nt (`segment_start_0=20` through `segment_end_0=16429`).
- Repeat category composition (paper labels): `snRNA: 11`, `Y_RNA: 4`, `rRNA: 2`, `SRP_RNA: 1`, `snoRNA: 1`.
- tRNA panel: 354 rows and 354 distinct alignment/source/post-CCA hashes; 285 sequences received 3' CCA and 69 already carried CCA. All 354 have direct projection-window records.
- Annotation integrity: 8,451 annotation units; 7,915 with direct genomic annotation and 536 without direct genomic annotation. Reason counts: 523 spliced-length differences, 6 RNA-versus-spliced-genome sequence differences, 5 no direct RNAcentral genomic annotation, 2 source contigs absent from the selected genome.
- Method filters observed in all eight sample QC receipts: `repeat=30`, `trna=unique`, `genome=30`; all other branches use `30`.

## Per-sample stage conservation

The following values are the input sequences and unique mapped records at the Repeat, tRNA and genome cascade stages. All seven cascade stages in every sample satisfy `processed == matched + not_matched`, every next stage starts from the previous unmatched remainder, and every stage reports `conservation_ok=true`.

| Sample | Group | Condition | Input reads | Repeat unique | tRNA unique | Genome unique |
|---|---|---|---:|---:|---:|---:|
| SRR10075164 | HeLa | Input | 17,273,464 | 1,599,132 | 1,871,131 | 492,276 |
| SRR10075165 | HeLa | Input | 26,052,082 | 3,002,591 | 2,540,944 | 891,225 |
| SRR10075166 | HeLa | Enriched | 8,544,867 | 550,963 | 898,688 | 241,433 |
| SRR10075167 | HeLa | Enriched | 11,086,132 | 836,334 | 1,133,839 | 402,841 |
| SRR10075168 | H9 | Input | 26,457,123 | 6,135,220 | 2,358,829 | 1,057,741 |
| SRR10075169 | H9 | Input | 19,249,636 | 4,678,328 | 1,574,712 | 765,491 |
| SRR10075170 | H9 | Enriched | 9,363,303 | 1,833,375 | 804,703 | 570,211 |
| SRR10075171 | H9 | Enriched | 11,484,304 | 2,347,005 | 970,017 | 741,793 |

## Public result receipts

- `glycornascout-run.json`: `status=committed`, `workflow=GlycoRNA-RT-stop-mapping`, `species=human`, `route=site`.
- Both `group-hela` and `group-h9` have completed `cohort/complete.json` outputs with recorded hashes and 4 samples each; within-group comparisons are `Enriched vs Input`, `edgeR quasi-likelihood`, status `statistical`, Input n=2 and Enriched n=2.
- Public candidates: 23,373 rows. Groups: HeLa 11,446; H9 11,927. Public evidence: 23,373 rows with the same group split, all rows `statistics_status=tested` and method `edgeR quasi-likelihood`.
- Candidate RNA-type distribution (all 23,373 candidates): tRNA 8,979; snoRNA 5,323; snRNA 4,890; rRNA 2,752; SRP_RNA 651; Y_RNA 398; ncRNA 124; pre_miRNA 110; scaRNA 100; miRNA 41; telomerase_RNA 5.
- Candidate annotations: 606 candidate annotation entries, all `annotation_status=available` and `location_status=available`; source families include direct genome alignment (469), paperlike post-CCA direct tRNA annotation (217), paperlike repeat-segment direct annotation (20), and metadata/RNA FASTA linkage (606).
- Public `rna-distribution.json`: `aligned_read_status=available`, `aligned_read_unit=rt_stop_reads`, `selected_total=4,551,465`, 11 final/aligned RNA categories.
- Public outputs present: `candidates.tsv` (8,062,038 bytes), `evidence.tsv` (6,428,750 bytes), `candidate-annotations.json` (684,381 bytes), `rna-distribution.json` (9,855 bytes), `result-sections.json` (43,245 bytes), `samples.tsv` (250 bytes), `alignment.tsv` (12,433 bytes), and `report.html`.
