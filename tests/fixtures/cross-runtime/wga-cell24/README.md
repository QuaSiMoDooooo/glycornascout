# WGA glycoRNA profiling cross-runtime fixture

This fixture preserves the minimal WGA glycoRNA profiling native-count inputs
required to re-execute candidate identification without rerunning FASTQ
alignment.

Source run:

- Workflow: `WGA glycoRNA profiling`
- Species and assembly: mouse, GRCm39
- Samples: `pMN_Input` (SRR27034834) and `pMN_WGA` (SRR27034830)
- Input FASTQ: the first 10,000 records from each public GEO/SRA run
- Reference: the hash-locked `unified-2026-11-07-v1` source-only bundle
- Counts: `small-rna.counts.tsv`, 1,302 exact sequences
- Mapped-weight denominators: 2,459 Input and 3,747 WGA
- Candidate policy: total count > `30 * 2`, right-tail Fisher/BH, FDR < 0.05,
  RPM fold >= 4

The checked-in files are small scientific fixtures. They are not a replacement for
the full reference bundle or FASTQ inputs.

Expected SHA-256:

- `analysis/native/cohort/small-rna.counts.tsv`:
  `f8ab56d17928931c9da11124e6adc4324065440f924fb547f1c91ba5abb94488`
- `analysis/native/samples/pMN_WGA/sequence-annotations.tsv`:
  `67c9f63a34ada6b9671ee29fcd2afbfa773cc4dce05f6907b9be22b8d74b36c3`
- `analysis/native/samples/pMN_Input/sequence-annotations.tsv`:
  `03f5866c4f82d64239801ddaad1ba4b2d08ebda51cf51da1d584ddd56ca09713`
- `expected-native-candidates.tsv`:
  `bee4f82f92082a012be6b5ee60aee05017c35bae1092619a65f2485a501c1358`
