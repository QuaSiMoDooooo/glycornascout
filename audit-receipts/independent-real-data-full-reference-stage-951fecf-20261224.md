# Independent-server real-data/full-reference stage receipt

Generated: 2026-12-24T19:48:55+0800 (Asia/Shanghai)
Status: `stage_record_in_progress_wga_pending_merr_ont_ev_full_reference`

## Frozen wheel and earlier Auto-build wheel

- Current wheel: `d738a5dba3b67112965818276ff0d0731d1c6837d13242115288c7396bfcbe40` (source commit `951fecf`, version 0.1.1).
- Earlier Auto-build wheel: `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498` (source commit `0e1757c`).
- Current downstream runs bind the exact earlier Auto-build ZIPs by SHA-256 (see table); these are two distinct wheel generations.

## Completed real-prefix/full-reference scenarios

| Scenario | Inputs | Ref ZIP SHA-256 | Candidates | Genomic annotation | Distribution | Exit/state | Time; RSS |
|---|---:|---|---:|---|---|---|---|
| cell21_human_h9 | 4 FASTQ files | `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1` | 3095 | 197/197 genomic; 0 RNA-ref; 0 missing | 17060 rt_stop_reads | 0/committed | 33:13.24; 6930680 KiB |
| general_dog | 1 FASTQ files | `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c` | 444 | 444/444 genomic; 0 RNA-ref; 0 missing | 12314.750221 estimated_molecules | 0/committed | 10:33.16; 603696 KiB |
| general_chicken | 1 FASTQ files | `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52` | 234 | 234/234 genomic; 0 RNA-ref; 0 missing | 14052.729488 estimated_molecules | 0/committed | 16:29.04; 790180 KiB |
| rpal_human_293t | 12 FASTQ files | `80913454b7486848c30c46115387fdd0d024ca87dc7fe1f3b1c4e86edab69cd7` | 10 | 8/10 genomic; 2 RNA-ref; 0 missing | 4483.938518 umi_em_expected_molecules | 0/committed | 6:52.31; 733856 KiB |

## Auto-build identity binding

- **human**: earlier wheel `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498` built `/home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-human-empty-coldstart-0e1757c-20261224T0352+0800/reference-out/public-reference.zip` (SHA-256 `400e3c7b9805e2c27edce5da1bdd6be4dee51943574459572f1492ca9352c8c1`); current `cell21_human_h9` config/task-binding uses the same bundle: `True`.
- **dog**: earlier wheel `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498` built `/home/data/t120455/tmp/glycornascout-test/references/dog-ensembl116-0e1757c-20261224T0219+0800/General Pipeline-custom-reference.zip` (SHA-256 `11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c`); current `general_dog` config/task-binding uses the same bundle: `True`.
- **chicken**: earlier wheel `303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498` built `/home/data/t120455/tmp/glycornascout-test/references/chicken-ensembl116-0e1757c-20261224T0305+0800/General Pipeline-custom-reference.zip` (SHA-256 `4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52`); current `general_chicken` config/task-binding uses the same bundle: `True`.

## Advanced tools from real results

- H9 self-FASTA BLAST/structure: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/h9-tools-verification.json` (results blast-standard:0, blast-short:0, secondary-structure:0).
- H9 task-bound BLAST/structure/API: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/h9-result-linked-tools.json` (results result-linked-blast:0, result-linked-structure:0, direct_python_api_with_runtime:0).
- H9 real site Motif: exit 0, AME 0, FIMO 599, STREME 5, summary {'input_sequences': 400, 'input_sites': 400, 'positive': 200, 'control': 200, 'padded_windows': 0, 'ambiguous_windows': 47, 'positive_analyzed': 169, 'control_analyzed': 178}.
- rPAL real RNA-level Motif: retry exit 0, {'ame_entries': 105, 'ame_significant': 0, 'fimo_entries': 599, 'fimo_significant': 0, 'streme_motifs': 5, 'streme_significant': 0, 'hit_total': 1255}; first attempt failure was wrapper PATH omission, retained.

## Bat boundary (current wheel)

- Receipt: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/autobuild-bat-boundary-951fecf.json`
- Both MERR and General missing-source probes returned exit 1 and generated editable templates; no official bat source was downloaded or fabricated.
- No real matching bat complete reference + real FASTQ manual recovery was verified. The earlier two-candidate manual case is synthetic technical evidence only.

## Pending before final acceptance

- WGA full-reference run is still in progress; its result is not counted yet.
- MERR, ONT and EV full-reference runs remain to be executed serially after WGA; prior source-subset runs are not full-reference acceptance.
- No push, tag, Release, PyPI/TestPyPI/Bioconda, Pages, formal Web/MongoDB, production reference, or original-FASTQ modification/deletion occurred.

## Receipts

- Machine-readable: `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/receipts/independent-real-data-full-reference-stage-951fecf-20261224.json`
- Raw run logs/resources remain under `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/logs` and outputs under `/home/data/t120455/tmp/glycornascout-test/runs/real-data-full-reference-951fecf-20261224/outputs`.
