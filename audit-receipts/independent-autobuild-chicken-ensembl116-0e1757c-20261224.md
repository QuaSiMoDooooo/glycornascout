# Independent server Auto-build: chicken (Ensembl release 116)

- Status: passed
- Code commit: 0e1757c
- Installed wheel SHA-256: 303f9c9e2af48013bca1dbf117e1fffe9f6988047b0e3f6d2356abdb9bb91498
- Test root: /home/data/t120455/tmp/glycornascout-test
- Python import: site-packages of install/runtime-venv-0e1757c
- Species/assembly: Gallus gallus, bGalGal1.mat.broiler.GRCg7b (GCA_016699485.1), Ensembl release 116

## Source download and reference build

- Official source download: exit 0, 10:07.58 wall, 386264923 B across 4 Ensembl sources.
- Offline build: exit 0, 0:48.94 wall, max RSS 278628 KiB.
- Reference bundle: General Pipeline-custom-reference.zip, 304768348 B, SHA-256 4ae8ee8c38437b361c5d1fee8bf80a6073b901952b36594cef6a102cc1ea2a52.
- Reference content: 72689 transcript records, 72689 coordinate rows, audit status None; species custom with requested_species gallus_gallus.

## Input and identify

- Input: SRR10868942, 20,000-read subset (80,000 FASTQ lines), subset SHA-256 ac4c2d13838a6c1b230f8e6d2d19294218d6730918f447b0cbed3a505ceffc80.
- Identify: exit 0, state committed, 16:59.79 wall, max RSS 792688 KiB, monitor peak 596320 KiB, threads 4.
- Workflow: General Pipeline; quantification_mode abundance_detection; read_layout single_end; preprocessing_preset custom; execution_version cutadapt-em-v2.

## Results and exports

- Candidates: 234 (miRNA: 90, protein_coding: 48, lncRNA: 41, rRNA: 26, snoRNA: 20, Mt_tRNA: 5, Mt_rRNA: 2, Y_RNA: 1, snRNA: 1).
- Annotation quality: 234/234 with direct genomic location, 0 without location.
- Distribution selected total: 14052.729488 estimated molecules; QC estimated molecules: 14155.0.
- QC: raw reads 20000, retained fragments 17208, candidate alignment units 14155, EM groups 14155 (basis read), EM iterations 12, converged true, conservation error 0.0.
- Public exports: candidates, evidence, annotations, distribution, reproduction all exit 0; candidates/evidence rows 234/234; paths and SHA-256 are in the JSON receipt.

## Scope and limits

- Installed-wheel Auto-build and General Pipeline abundance engineering smoke on a real 20,000-read subset; not the full library or a glycoRNA enrichment result.
- Full library and biological interpretation remain unverified; the full downloaded FASTQ is retained in the test root for audit.
