# Independent server end-to-end evaluation matrix

- Recorded at: 2026-12-23T18:21:27+0800
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Package HEAD: `b6bacf7c231cb6a0b156f637013f631b531f0bf4`
- Candidate wheel: `0.1.1`, SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`
- Installed venv: `install/runtime-venv-311dd8e`; import from
  `.../runtime-venv-311dd8e/lib/python3.12/site-packages/glycornascout/__init__.py`
- Resource limits observed: single task at most 4 threads, serial execution.

## A. Application scenarios

| ID | Scenario | Evidence | Status | Key result | Receipt / run path |
|----|----------|----------|--------|------------|--------------------|
| A1 | Cell21 site-level GlycoRNA RT-stop mapping | reused | pass | committed, mouse, 1 candidate, 4 samples, 0:13.21, 692% CPU, 170,024 KiB RSS, threads 4 | `runs/c1-cell21/full-v4` |
| A2 | WGA RNA-level glycoRNA profiling (Cell24/Cell2 narrative) | reused | pass | committed, mouse, 1 candidate, 0:15.59, 362% CPU, 163,860 KiB RSS, threads 4 | `runs/c2-cell24/full-5ff96de-r2` |
| A3 | rPAL-seq standalone installed-wheel run | new run | pass | committed, human fixture, 9 lncRNA candidates, 9/9 genomic annotations, 0:26.34, 339% CPU, 726,004 KiB RSS, threads 4 | `runs/c3-rpal/full-nonrrna-v4-20261223` |
| A4 | General Pipeline SE enrichment baseline | reused | pass | committed, mouse, `enrichment_comparison`, `single_end`, preset `none`, 1 candidate, threads 2 | `runs/c4-general/full` |
| A5 | General Pipeline PE abundance detection | reused | pass | committed, mouse, `abundance_detection`, `paired_end`, preset `none`, 2 candidates, threads 2 | `runs/c4-general-pe-abundance/full` |
| A6 | General Pipeline explicit rpal-compatible preset | reused | pass | committed, mouse, `enrichment_comparison`, `single_end`, preset `rpal-compatible`, 0 candidates (real zero-candidate outcome), threads 2 | `runs/c4-general-rpal-preset/full` |
| A7 | General Pipeline rpal-compatible unique-identity branch | reused | pass | committed, mouse, `enrichment_comparison`, `single_end`, preset `rpal-compatible`, 1 candidate, threads 2 | `runs/c4-general-rpal-unique/full` |
| D1 | BLAST tool | reused | pass | `blastn: 2.17.0+`; standard `blastn` 2 HSP, best identity 100%; `blastn-short` 8 HSP, 1 matched target, best identity 100% | `runs/d-tools/d1-blastn`, `runs/d-tools/d1-blast-short` |
| D2 | Secondary structure tool | reused | pass | RNAdistance/RNAforester completed; `result.json`, `distances.tsv`, `alignment.fasta`, `query.dbn` present | `runs/d-tools/d2-structure` |
| D3 | Motif STREME-only without CISBP-RNA library | reused | pass | `methods: ["streme"]`, 30 input sites, 15 positive, 15 control, exit 0 | `runs/d-tools/d3-motif-streme` |

Reused runs are prior installed-wheel executions in this test root. They were verified from
existing `glycornascout-run.json`/`result.json` artifacts and were not re-executed.

## B. Auto-build matrix

| ID | Scenario | Evidence | Status | Key result | Receipt / run path |
|----|----------|----------|--------|------------|--------------------|
| B0 | Reference contract and custom root/ZIP checks | reused | pass | 13/13 checks in an earlier checkpoint (`fef34df`, `733c58f`) | `receipts/scenario-b-reference-contract.json` |
| E1 | Human RT-stop reference plan contract dry-run | new run | pass | exit 0, 0:00.33, 45,152 KiB, only `plan/config.json` and `plan/effective.json`; no network | `runs/e-autobuild-boundary/human-plan-contract-20261223` |
| E2 | General Pipeline offline prepared-role reference build | new run | pass | exit 0, 0:00.48, 49,212 KiB, `allow_network=false`, 5 roles, GRCm39, `General Pipeline-custom-reference.zip` 3,510 B SHA-256 `876d950b...2d15` | `runs/e-autobuild-boundary/general-offline-build` |
| E3 | General identify smoke from the offline-built reference | new run | pass | exit 0, 0:03.16, 532% CPU, 155,944 KiB, threads 4, committed, 1 candidate `TX1` annotated `chr1:1200-1280(+)` GRCm39 | `runs/e-autobuild-boundary/general-offline-build/identify-smoke` |
| E4 | Big brown bat missing-source boundary | reused | boundary | `execute=false` dry-run plan only; no source resolution attempted on this server | `runs/e-autobuild-boundary/bat-reference-dry-run` |
| E5 | Human cold start, dog, chicken, bat full Auto-build evidence | reused | pass (repository receipts) | `test/auto-build-end-to-end/main/03-end-to-end-execution/result/stage3-summary.md` at package HEAD `b6bacf7` | package repo receipts |

No official human/mouse source cache exists in this independent test root; no reference
download was performed. E1-E3 are local contract, offline build, and identify-smoke checks.
The full cold-start and species Auto-build evidence remains the package-repository receipts.

## C. rPAL conclusion

The earlier C3 failures were fixture contract defects, not package defects:

- `nonrrna-v2`: `transcript_family.csv` lacked the required `biotype` column.
- `nonrrna-v3`: `rna_coordinates.tsv` lacked the complete typed sidecar columns.

Both failed directories and logs are retained. The v4 fixture adds twelve non-rRNA
lncRNA targets plus full typed sidecars and ran once through the installed public
`identify` entry with exit 0. Candidates: `TX3`, `TX4`, `TX6`, `TX8`, `TX10`, `TX11`,
`TX12`, `TX13`, `TX14` (all lncRNA). Annotation quality: 9 total, 9 with genomic
location, 0 without location, 0 with RNA-reference-only location, 0 multiple primary IDs.
Selected total 2,345 across six samples. The `cpup` packaging fix `311dd8e` is active
and validated; no further package code change was needed.

## D. Resource and cleanup proof

- Test root size: 11,591,509,557 B (~11.6 GB).
- Quota: 442,673,893,376 B used of 1,073,741,824,000 B; 631,067,930,624 B free (58.77%).
- `/dev/sda` 81% used at measurement.
- No task processes remained (no `t120455` analysis process; other users' bowtie2 jobs are unrelated).
- Wrong path `/home/data/t120455/tmp/glycorna-test` does not exist.
- Resource log: `/home/data/t120455/tmp/glycornascout-test/logs/resource-usage.tsv`.
- The correct test root, runs, fixtures, and receipts were retained; no user data was deleted.

## E. Installed contract, commits, and unverified scope

- Installed contract smoke (`receipts/scenario-installed-contract.json`): import from
  site-packages, version `0.1.1`, 13 catalog workflows including `General Pipeline`,
  `identify`/`tool`/`reference`/`motif-library` help exit 0.
- `doctor --json`: 41 checks, 39 ok, 1 missing (optional CISBP-RNA motif library), 1 invalid
  (existing bootstrap receipt was created for a different native-tool manifest).
- Relevant package commits: `5ff96de` (Cell24 annotations), `311dd8e` (cpup), plus
  receipt commits `5e35ef4` and `b6bacf7`; this checkpoint adds receipts and PROCESS only.
- Unverified on this server: new Human cold-start download; new bootstrap; AME/FIMO with
  CISBP-RNA library; repeated full FASTQ for reused scenarios.

No formal Web service, MongoDB, production reference, original FASTQ, remote branch,
tag, GitHub Release, package registry, or Pages deployment was modified. No push occurred.
