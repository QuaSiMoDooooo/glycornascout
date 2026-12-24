# Independent-server full-release acceptance on `biotree_tang_12`

Date: 2026-12-24 (Asia/Shanghai)

Status: passed for the retained independent-server test root, with the evidence
boundaries below. No original FASTQ, external reference, formal Web service,
MongoDB record, production result, or remote publication asset was modified.

## Frozen package and installation

- Package source commit: `951fecf5843588644b5786530a401bcc31b376fa`.
- Installed wheel: `glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`.
- Wheel SHA-256:
  `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40`.
- Installed environment:
  `/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-951fecf-r2`.
- New-process result reads imported from:
  `/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-951fecf-r2/lib/python3.12/site-packages/glycornascout/__init__.py`,
  with `PYTHONPATH` empty and the working directory outside the source tree.
- Test root retained without cleanup:
  `/home/data/t120455/tmp/glycornascout-test`.
- Earlier passes with wheel SHA-256
  `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`
  (source commit `0e1757c`) remain valid for the unchanged workflows and
  Auto-build evidence. They are identified separately from fresh runs below.

## Resource and process control

- Runs were serial, configured with 4 threads, and kept below the 8-CPU
  per-task and 48-CPU / 200-GiB account limits. The highest retained
  `/usr/bin/time -v` CPU value was 292% (Surface), and the highest RSS was
  41,683,088 KiB (about 39.75 GiB, Surface).
- The stopped old orchestration process PID 2875942, which used the earlier
  `runtime-venv-0e1757c`, was verified and terminated; it no longer exists.
  No second analysis queue was started. Only the low-load resource sampler
  PID 449873 remains active.
- Final resource sample at `2026-12-24T15:38:43+08:00`: test root
  `223,764,856,832 B` (about 208.4 GiB); quota approximately
  `654,982,512,640 / 1,073,741,824,000 B` used (about 610 GiB of 1000 GiB),
  with about 418.8 GB free. No analysis process was active.

## Workflow matrix

The 15 rows below cover all 13 public workflows; General Pipeline contributes
three separately run variants. Each row was checked for committed state,
candidate rows, annotation/location status, QC rows, native quantification,
and distribution JSON. `genomic` counts candidate annotations with direct
genomic intervals; `RNA-ref` is an RNA-reference interval without a genomic
claim.

| Scenario | Evidence / wheel | Candidates | Genomic | RNA-ref | Samples / distribution unit | Elapsed; peak RSS | Result directory |
|---|---|---:|---:|---:|---|---|---|
| Cell21 RT-stop mapping (mouse) | reused full run, `0e1757c` | 1 | 1 | 0 | 4; `rt_stop_reads` | 1:01.01; 168,000 KiB | `runs/full-release-acceptance-0e1757c/cell21-mouse` |
| WGA glycoRNA profiling | reused full run, `0e1757c` | 1 | 1 | 0 | 2; `weighted_reads` | 0:10.56; 170,016 KiB | `.../wga` |
| rPAL-seq | reused full run, `0e1757c` | 9 | 9 | 0 | 6; `umi_em_expected_molecules` | 0:31.86; 719,716 KiB | `.../rpal` |
| General SE Input-Enriched | reused full run, `0e1757c` | 1 | 1 | 0 | 2; `estimated_molecules` | 0:02.82; 157,752 KiB | `.../general-se` |
| General PE Input abundance | reused full run, `0e1757c` | 2 | 2 | 0 | 2; `estimated_molecules` | 0:02.84; 157,752 KiB | `.../general-pe` |
| General rPAL-compatible preset | reused full run, `0e1757c` | 1 | 1 | 0 | 2; `estimated_molecules` | 0:03.46; 153,392 KiB | `.../general-rpal` |
| VEGF-A165-RNA-capture | reused real FASTQ subset, `0e1757c` | 76 | 76 | 0 | 9; `deduplicated_umi_molecules` | 0:37.48; 712,700 KiB | `.../vegf-public` |
| AMOUR | reused real FASTQ subset, `0e1757c` | 2034 | 2034 | 0 | 2; `estimated_reads` | 13:17.23; 10,125,804 KiB | `.../amour-public` |
| SCOOPS-seq | reused real FASTQ subset, `0e1757c` | 35 | 35 | 0 | 8; `estimated_fragments` | 24:35.97; 16,749,384 KiB | `.../scoops-public` |
| Surface-FISHseq | reused real FASTQ subset, `0e1757c` | 926 | 926 | 0 | 6; `assigned_counts` | 1:45:11; 41,683,088 KiB | `.../surface-public` |
| SPCgRNA-N-glycoRNA | retained native run plus final `951fecf` annotation/distribution/export rebuild | 1209 | 1207 | 2 | 2; `assigned_counts` | original 0:29.63; 560,680 KiB | `.../retests-951fecf-r1/spcgrna-bundle` and `spcgrna-root` |
| TnORNA-Tn-type-O-glycoRNA | retained native run plus final `951fecf` annotation/distribution/export rebuild | 1183 | 1181 | 2 | 2; `assigned_counts` | original 0:29.99; 577,252 KiB | `.../retests-951fecf-r1/tnorna-bundle` and `tnorna-root` |
| MERR-HRP-seq | fresh full entry, `951fecf`, source-subset reference | 1 | 1 | 0 | 8; `assigned_counts` | 8:51.82; 717,096 KiB | `.../retests-951fecf-r2/merr-subsetsource-r2` |
| GalNAz-ONT glycoRNA profiling | fresh full entry, `951fecf`, source-subset reference | 17 | 17 | 0 | 4; `estimated_reads` | 1:08.31; 1,740,024 KiB | `.../retests-951fecf-r2/ont-subsetsource` |
| Large-EV glycoRNA profiling | fresh full entry, `951fecf`, source-subset reference | 18 | 18 | 0 | 4; `assigned_counts` | 2:46.05; 569,564 KiB | `.../retests-951fecf-r2/ev-subsetsource` |

All listed workflow result directories have `status=committed` in both
`glycornascout-run.json` and `.glycornascout-run-state.json` unless otherwise
noted. The SPCgRNA/TnORNA final annotation counts have zero candidates without
either a genomic or RNA-reference interval; their two RNA-reference-only rows
are retained with explicit location status. The old intermediate failure
directories are preserved and were not used as final pass evidence.

### MERR, ONT and EV reference scope

These three fresh workflows used explicitly marked
`technical_source_subset` references on GRCh38.p14 contigs `19`, `21`, `22`,
and `MT`, derived from the independently copied official sources. Their
manifests record `source_subset.kind=technical_source_subset_fixture` and state
that they are not complete human references. MERR's first attempt was rejected
for an incorrect fixture root layout; that directory is retained. After the
fixture manifest was corrected, each of the three workflows was executed once.
No full-human-reference or whole-FASTQ result is claimed for them.

## Result consumption and exports

A new Python process imported `GlycoRNAScout` from the installed `951fecf`
wheel and opened MERR, ONT, and EV with `ResultRepository`. For each scenario,
all eight public export kinds passed:
`candidates`, `evidence`, `samples`, `alignment`, `annotations`,
`distribution`, `reproduction`, and `native` (24/24). Exported candidate,
evidence, sample, and alignment TSVs byte-matched the sealed public tables;
annotation and distribution JSON matched semantically. Machine-readable
details and hashes are in
`audit-receipts/independent-server-public-consumption-951fecf-20261224.json`.

The retained native runs for SPCgRNA and TnORNA were re-opened without
repeating FASTQ. Their final annotations, QC summaries, distributions and
eight export kinds passed for both bundle and root reference variants; counts
are preserved in `independent-server-annotation-rebuild-951fecf-20261224.json`.
Earlier successful exports for the other workflows, including the General
export/migration receipt under `runs/d4-export`, are reused rather than rerun.

## Advanced tools and failure boundaries

- BLAST `blastn-short`: exit 0; 2 targets, 1 matched target, 8 HSPs,
  best identity 100%.
- BLAST standard `blastn`: exit 0; 2 targets, 2 matched targets, 2 HSPs,
  best identity 100%.
- Site-level STREME without a motif library: exit 0; 5 STREME motifs,
  zero AME/FIMO requirements; no CISBP library was used.
- Local official CISBP-RNA ZIP preparation and site/RNA AME+FIMO:
  preparation exit 0; site result generated 2 AME records, 599 FIMO records
  and 102 combined hits; RNA-level result generated 2 AME records, 599 FIMO
  records, 5 STREME records and 102 combined hits. These are fixture results,
  not biological candidate claims.
- Secondary structure: the first multi-header target FASTA was rejected with
  `Target FASTA must contain exactly one >header and sequence.` and retained.
  The single-sequence rerun exited 0, with 100% sequence identity, 3 conserved
  pairs, RNAfold MFE -2.9 kcal/mol on both sequences, and aligned RNAdistance
  0. The failure was an input-contract rejection, not an environmental
  omission.
- Export and migration evidence under `runs/d4-export` covers the public
  result artifact kinds and a migration dry-run.

## Auto-build evidence reused

The independent-server Auto-build evidence is retained in prior package
receipts and was not repeated in this follow-up:

- Human from an empty isolated cache: explicit official-source download and
  offline build with Dfam method-source provenance; the final reference ZIP
  reproduced 16 role hashes and whole-library metrics. A separate Human
  identify smoke was synthetic and is not presented as H9 biological data.
- Dog and Chicken: official Ensembl sources downloaded and built, followed by
  20,000-read subset identify runs that produced 444 and 234 candidates
  respectively with direct genomic annotations and successful exports.
- Big brown bat: upstream missing-role diagnostics were captured; a clearly
  marked synthetic/manual bundle was used for a technical identify smoke.
  It is not an official bat reference.

See the corresponding `audit-receipts/independent-autobuild-*.{json,md}`
files for the exact source receipts.

## Code fixes and retest scope

The following package fixes were committed before the final `951fecf` wheel;
the retained failure evidence was not overwritten:

1. `0beeec8` `fix(engine): isolate custom reference snapshots from native grouping`
2. `6326b0f` `fix(results): join scoped small-RNA candidates to native counts`
3. `e9324d0` `fix(results): resolve scoped small-RNA annotations`
4. `951fecf` `fix(results): preserve scoped small-RNA distributions`

The fixes were exercised against the saved SPCgRNA/TnORNA native outputs,
then MERR/ONT/EV were newly run serially on the final candidate wheel. No
already successful Cell21, WGA, General, BLAST, structure, STREME, motif,
Auto-build, or whole-library FASTQ run was repeated.

## Remaining limits

- No full human reference index or full human genome run was repeated in this
  follow-up; MERR/ONT/EV evidence is explicitly source-subset only.
- Human/Dog/Chicken Auto-build and prior Human/Dog/Chicken FASTQ evidence are
  reused from their retained wheel receipts rather than rerun here.
- The retained real FASTQ evidence uses documented subsets/fixtures; it does
  not establish whole-production-dataset resource or biological conclusions.
- No push, tag, GitHub Release/draft, PyPI/TestPyPI/Bioconda upload, GitHub
  Pages deployment, or formal Web/MongoDB/production reference modification
  was performed.

## Receipts

- Full machine-readable receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/independent-server-full-release-acceptance-951fecf-20261224.json`
  (mirrored in `audit-receipts/`).
- Public result-consumption receipt:
  `audit-receipts/independent-server-public-consumption-951fecf-20261224.json`.
- Annotation-rebuild receipt:
  `audit-receipts/independent-server-annotation-rebuild-951fecf-20261224.json`.
- Raw time/resource evidence remains under
  `/home/data/t120455/tmp/glycornascout-test/runs/full-release-acceptance-0e1757c/`
  and its `retests-*` subdirectories; no large scratch was deleted.
