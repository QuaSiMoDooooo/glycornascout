# Independent server Auto-build: dog (Ensembl release 116)

- Status: passed
- Code commit: 0e1757c
- Installed wheel SHA-256: 303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498
- Test root: /home/data/t120455/tmp/glycornascout-test
- Python import: site-packages of install/runtime-venv-0e1757c
- Species/assembly: Canis lupus familiaris, ROS_Cfam_1.0 (GCA_014441545.1), Ensembl release 116

## Source download and reference build

- Official source download: exit 0, 23:22.15 wall, 777146252 B across 4 Ensembl sources.
- Offline build (same verified output/cache, separate plan dir): exit 0, 1:06.18 wall, max RSS 241208 KiB.
- Reference bundle: General Pipeline-custom-reference.zip, 213274687 B, SHA-256 11fe4966f21d46ead879479d9d6e52934ace1b6976385e8acbb4198678c7d03c.
- Reference content: 55335 transcript records, 55335 coordinate rows, audit status passed; effective species custom with requested_species canis_lupus_familiaris.

## Input and identify

- Input: SRR3659971, 20,000-read subset (80,000 FASTQ lines), subset SHA-256 c89efc28449cfd26df4f6499f2d85fbf2a4352564b29b67b03fd813da679caa6.
- Identify: exit 0, state committed, 10:58.23 wall, max RSS 607040 KiB, monitor peak 475968 KiB, threads 4.
- Workflow: General Pipeline; quantification_mode abundance_detection; read_layout single_end; preprocessing_preset custom; execution_version cutadapt-em-v2.

## Results and exports

- Candidates: 444 (protein_coding: 185, miRNA: 131, snoRNA: 77, lncRNA: 18, rRNA: 16, Y_RNA: 6, misc_RNA: 3, pseudogene: 2, scaRNA: 2, snRNA: 2, ribozyme: 1, vault_RNA: 1).
- Annotation quality: 444/444 with direct genomic location, 0 without location.
- Distribution selected total: 12314.750221 estimated molecules.
- QC: raw reads 20000, retained fragments 17648, candidate alignment units 12596, EM groups 12596 (basis read), EM iterations 15, converged true, conservation error 0.
- Public exports: candidates, evidence, annotations, distribution, reproduction all exit 0; candidates/evidence rows 444/444; paths and SHA-256 are in the JSON receipt.

## Build invocation notes

- A fresh `--out` directory cannot reuse another output directory's offline source cache; it exits 1 with `Network download is disabled and source is not cached`.
- Reusing the download output directory without a separate plan directory exits 1 because its existing `plan/config.json` records `action: download`.
- The successful build reused the verified source files in place in the download output directory with a fresh `--plan-dir` (`runs/dog-ensembl116-build-plan-0e1757c-20261224T0250+0800`); it did not re-download or copy the source files.

## Scope and limits

- This is an installed-wheel Auto-build and General Pipeline abundance engineering smoke on a real 20,000-read subset; it is not the full library or a glycoRNA enrichment result.
- Full library and biological interpretation remain unverified; the full downloaded FASTQ is retained in the test root for audit.
