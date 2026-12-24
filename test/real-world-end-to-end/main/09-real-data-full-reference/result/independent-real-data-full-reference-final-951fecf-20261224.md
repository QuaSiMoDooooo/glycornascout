# Independent-server real-data/full-reference final receipt

- Generated: `2026-12-24T23:32:58+08:00` (Asia/Shanghai)
- Status: `passed_with_declared_scope`
- Server/test root: `biotree_tang_12` / `/home/data/t120455/tmp/glycornascout-test` (retained; no cleanup)
- Wheel: `/home/data/t120455/tmp/glycornascout-test/install/dist-wheel-951fecf/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl` (SHA-256 `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40`, source commit `951fecf5843588644b5786530a401bcc31b376fa`, version `0.1.1`)
- Import: `/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-951fecf-r2/lib/python3.12/site-packages/glycornascout/__init__.py`; Python `3.12.3`; cwd outside source tree; no `PYTHONPATH`

## Real-data, complete-reference scenarios

| Scenario | Real input | Complete reference ZIP SHA-256 | Exit/state | Candidates/evidence | Annotation | Distribution | Wall; peak RSS |
|---|---|---|---|---:|---|---|---|
| Human H9 RT-stop mapping | 4 files, 400,000 fragments/reads, single_end | `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1` | 0/committed | 3095/3095 | 197 genomic, 0 RNA-ref, 0 missing | 17060 rt_stop_reads | 33:13.24; 6930680 KiB |
| Dog General abundance | 1 files, 20,000 fragments/reads, single_end | `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c` | 0/committed | 444/444 | 444 genomic, 0 RNA-ref, 0 missing | 12314.750221 estimated_molecules | 10:33.16; 603696 KiB |
| Chicken General abundance | 1 files, 20,000 fragments/reads, single_end | `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52` | 0/committed | 234/234 | 234 genomic, 0 RNA-ref, 0 missing | 14052.729488 estimated_molecules | 16:29.04; 790180 KiB |
| Human 293T rPAL-seq | 12 files, 3,200,000 fragments/reads, single_end | `80913454b7486848c30c46115387fdd0d024ca87dc7fe1f3b1c4e86edab69cd7` | 0/committed | 10/10 | 8 genomic, 2 RNA-ref, 0 missing | 4483.938518 umi_em_expected_molecules | 6:52.31; 733856 KiB |
| Human MERR-HRP-seq | 16 files, 800,000 fragments/reads, paired_end | `bfd5cc3c71da1c5421afd4bd2bd6481125d9a6031cfad9b2cba7d8c0aa7c62ce` | 0/committed | 0/0 | 0 genomic, 0 RNA-ref, 0 missing | 0 assigned_counts | 1:20:35; 6950708 KiB |
| Human GalNAz-ONT | 4 files, 34,835 fragments/reads, single_end | `e1ce8b2335b7d65d57992bd9147489f9f2e5dab524ef2920f541b3dbf7d0c24a` | 0/committed | 23/23 | 23 genomic, 0 RNA-ref, 0 missing | 3075.942 estimated_reads | 9:23.92; 19770876 KiB |
| Human Large-EV | 4 files, 400,000 fragments/reads, single_end | `ded1cf21454e0d54a13cba252a448f083128ade3b0041ac51490a03de8e151de` | 0/committed | 115/115 | 115 genomic, 0 RNA-ref, 0 missing | 21264 assigned_counts | 50:52.77; 6340048 KiB |
| Mouse WGA / Cell24 | 2 files, 1,000,000 fragments/reads, single_end | `6a72d9d7976e5abec4697eaa9dd1e76b25409492e5bd58e962df4c178a4f45ce` | 0/committed | 61/61 | 51 genomic, 10 RNA-ref, 0 missing | 123402 weighted_reads | 6:11:20; 16748748 KiB |

All eight runs used installed-wheel public `identify` entry points, exited `0`, and have `run_receipt_status=committed` / `state_status=committed`. Inputs are real public FASTQ prefixes; no synthetic reads were used in these eight runs. References are complete official-source bundles with verified SHA-256 values, not subsets.

## Public result consumption and exports

- **Human H9 RT-stop mapping**: `3095` candidates, `3095` evidence, `4` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/h9-public-consumption/h9-public-consumption.json`
- **Dog General abundance**: `444` candidates, `444` evidence, `1` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/dog-public-consumption/dog-public-consumption.json`
- **Chicken General abundance**: `234` candidates, `234` evidence, `1` QC rows; all 8 public export artifacts exist; existing installed-CLI exports verified; per-export exit codes not recorded in this receipt; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/chicken-public-consumption/chicken-public-consumption-final.json`
- **Human 293T rPAL-seq**: `10` candidates, `10` evidence, `12` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/rpal-public-consumption/rpal-public-consumption.json`
- **Human MERR-HRP-seq**: `0` candidates, `0` evidence, `8` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/merr-public-consumption/merr-public-consumption.json`
- **Human GalNAz-ONT**: `23` candidates, `23` evidence, `4` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/ont-public-consumption/ont-public-consumption.json`
- **Human Large-EV**: `115` candidates, `115` evidence, `4` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/ev-public-consumption/ev-public-consumption.json`
- **Mouse WGA / Cell24**: `61` candidates, `61` evidence, `2` QC rows; all 8 public export artifacts exist; 8/8 recorded exports exit 0; TSV byte equality and JSON semantic equality verified. Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/wga-public-consumption/wga-public-consumption.json`

Native archive comparisons: Dog/Chicken/H9/rPAL retain their documented sanitized-export differences with equal member paths and matching public tables; MERR (46 members), ONT (38), EV (25) and WGA (17) record zero unexpected scientific differences after the declared export normalizations (including WGA scoped `RNAname` canonicalization for 61 candidate, 270 annotation and 270 test rows).

## Auto-build and downstream identity

- Human empty-cache cold start: 13 official sources (`2,492,069,288 B`) verified and offline build exit 0 with wheel `0e1757c` (SHA-256 `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498`); Dfam was downloaded in the isolated run and the supplemental empty-method-cache probe recorded HTTP 200 partial then HTTP 206 resume to `30,902,108 B` with pinned SHA-256. Reference ZIP `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1`; 16 role hashes match the prior audit. Receipt: `/home/data/t120455/tmp/glycornascout-test/receipts/independent-autobuild-human-empty-coldstart-0e1757c-20261224.json`
- Dog Ensembl 116 `ROS_Cfam_1.0`: `777,146,252 B` sources, build ZIP `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c`, real 20k-read downstream committed 444/444 direct genomic annotations. Receipt: `/home/data/t120455/tmp/glycornascout-test/receipts/independent-autobuild-dog-ensembl116-20261224.json`
- Chicken Ensembl 116 `bGalGal1.mat.broiler.GRCg7b`: `386,264,923 B` sources, build ZIP `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52`, real 20k-read downstream committed 234/234 direct genomic annotations. Receipt: `/home/data/t120455/tmp/glycornascout-test/receipts/independent-autobuild-chicken-ensembl116-20261224.json`
- Bat: current-wheel Auto-build returned exit 1 with explicit missing roles for MERR (`genome`, `gtf`) and General (`transcripts`, `transcript_family`, `rna_metadata`, `rna_coordinates`, `rna_catalog`) and generated editable templates. No real complete bat reference + real bat FASTQ manual-recovery run was available; the earlier manual fixture remains synthetic technical evidence only.

## Advanced tools from real results

- H9 self-FASTA and task-bound BLAST (`blastn`, `blastn-short`), single-sequence secondary structure, and task-bound runtime sequence API all exited 0; receipts `h9-tools-verification.json` and `h9-result-linked-tools.json`.
- H9 real site Motif: exit 0, 55.108 s, 130100 KiB RSS; summary `{'input_sequences': 400, 'input_sites': 400, 'positive': 200, 'control': 200, 'padded_windows': 0, 'ambiguous_windows': 47, 'positive_analyzed': 169, 'control_analyzed': 178}`; method counts `{'ame_entries': 0, 'ame_significant': 0, 'fimo_entries': 599, 'fimo_significant': 0, 'streme_motifs': 5, 'streme_significant': 1, 'hit_total': 1879}`; official CISBP-RNA 2.00 library with 599 non-empty PWMs. Receipt `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/h9-site-motif.json`.
- rPAL real RNA-level Motif: retry exit 0 after the retained first-attempt wrapper PATH failure; summary `{'positive': 10, 'positive_analyzed': 10, 'control': 100, 'control_analyzed': 100, 'input_sequences': 110}`; method results `{'ame_entries': 105, 'ame_significant': 0, 'fimo_entries': 599, 'fimo_significant': 0, 'streme_motifs': 5, 'streme_significant': 0, 'hit_total': 1255}`. Tool execution and output contracts passed. No AME/FIMO/STREME motif met the package significance threshold on the 10 real rPAL candidates versus 100 deterministic expressed non-candidate controls; this is recorded as a no-signal result, not a tool failure. Receipt `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/rpal-rna-motif-receipt.json`.

## Resources, quota and retention

- Serial execution with configured threads `{'cell21_human_h9': 4, 'general_dog': 2, 'general_chicken': 2, 'rpal_human_293t': 2, 'merr_human': 4, 'ont_human': 4, 'ev_human': 4, 'wga_mouse_cell24': 4}`; observed peak task CPU `378%` of one core and peak RSS `19770876` KiB, below per-task 8 CPU and account 48 CPU / 200 GiB limits.
- Final snapshot `2026-12-24T23:32:58+08:00`: quota `425G / 1000G` used (`575G` available); test root `313,814,546,631 B`; run root `90,871,336,063 B`; no active science processes; resource sampler only: `449873       1 S     0.0 17060    09:32:46 python3         python3 /home/data/t120455/tmp/glycornascout-test/logs/resource-sampler-v2.py`.
- The test root, run root, failed attempts, caches and outputs were retained. No deletion or cleanup was performed in this follow-up.

## Scope limits and unverified items

- Human H9, rPAL, WGA, Dog and Chicken used real FASTQ prefixes (100,000 reads per H9/rPAL run, 500,000 per WGA library, 20,000 per Dog/Chicken library), not full production FASTQ libraries; results are prefix-level full-reference results.
- MERR HRP-seq completed committed with zero candidates under its native truth-flag selection rule; the zero-candidate outcome is not a failed execution and is retained with QC and export evidence.
- Eptesicus fuscus Auto-build returned the real missing-source boundary and generated editable templates; no matching real complete bat reference plus real bat FASTQ manual-recovery run was available, so the earlier manual case remains synthetic technical evidence only.
- Human/Dog/Chicken Auto-build reference downloads/builds were produced with earlier wheel 0e1757c (SHA-256 303f9c...91498); the real FASTQ downstream runs used wheel 951fecf (SHA-256 d738a5...cbe40) and bind the exact same reference ZIP SHA-256 values.
- Chicken public-export files were verified from existing installed-CLI exports and compared to sealed public outputs; its consumption receipt does not record per-export exit codes, while the other seven scenarios record exit 0 for all eight exports.
- No full production-library FASTQ rerun, no reference rebuild/download, no formal Web/MongoDB/production reference change, and no push/tag/Release/Pages/PyPI/TestPyPI/Bioconda action occurred in this follow-up.

## Receipt paths

- Machine-readable: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/independent-real-data-full-reference-final-951fecf-20261224.json`
- Human-readable: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/independent-real-data-full-reference-final-951fecf-20261224.md`
- Stage receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/independent-real-data-full-reference-stage-951fecf-20261224.json`
