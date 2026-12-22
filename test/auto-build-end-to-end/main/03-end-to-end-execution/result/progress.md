# Stage 3 end-to-end execution progress

Last updated: 2026-12-22T19:23:25+08:00

## Frozen installation and inputs

- Package worktree commit: `a5972ec` (`feat(autobuild): support non-core General reference contracts`).
- Candidate wheel: `scratch/wheels/stage3-a5972ec/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`.
- Wheel SHA-256: `90810dedc26f94815853aa676e159c4f516f4f08db7127233643d70d15d89dc6`.
- Runtime import: `<scratch>/venv-runtime/lib/python3.11/site-packages/glycornascout/__init__.py`.
- `PYTHONPATH` is unset and commands run from `/tmp`.
- Bootstrap and doctor completed; `doctor.json` has 40 checks, all `ok`.
- Supplemental AMOUR coordinate-handoff wheel: `531f2dc` follow-up wheel
  `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256
  `a167df0172469017737f9d685deb8975ab78a2d94be9f074cbd079cd7bfc0c1d`;
  installed in `scratch/venv-runtime` and re-imported from `/tmp` with
  `PYTHONPATH` unset.
- Dog FASTQ `SRR3659971.fastq.gz`: 80,129,272 bytes, MD5 `6ba0ad07d55fa63c36afcb36288bcbaf`.
- Chicken FASTQ `SRR10868942.fastq.gz`: 26,465,866 bytes, MD5 `4d9fc2b647669ecc0b58e63f21cc9484`.
- Dog and chicken 20,000-read real subsets exist under `scratch/inputs/`.

## Completed execution

- Dog General Pipeline Auto-build reference built from Ensembl release 116 into `scratch/references/dog-auto`.
- Dog source-only ZIP: 213,274,687 bytes; SHA-256 `c2a031aee0c0a2caaa52b0a0efc03dd6582372b848b1a388aafafb1e0ae23ab5`.
- Dog reference build elapsed 22:38.42, max RSS 224,764 KiB.
- Dog `subset-local`: exit 0, wall `9:59.44`, CPU `102%`, max RSS `625,196 KiB`; Cutadapt retained 17,648 of 20,000 reads; 7,550 alignment units / EM groups; EM converged in 26 iterations; 173 public candidates across 10 RNA types.
- Dog `subset-end-to-end` with explicit `score_min: L,0,-0.6`: exit 0, wall `10:04.38`, CPU `102%`, max RSS `628,600 KiB`; Cutadapt retained the same 17,648 reads; 12,596 alignment units / EM groups; EM converged in 15 iterations; 248 public candidates. The comparison is stored in `scratch/logs/dog-subset-comparison.json`; 164 candidates are shared, 9 are local-only and 84 are end-to-end-only.
- Chicken General Pipeline Auto-build reference completed from Ensembl release 116: 72,689 records, assembly `bGalGal1.mat.broiler.GRCg7b`, accession `GCA_016699485.1`, wall `19:01.98`, max RSS `282,396 KiB`, ZIP SHA-256 `919b16cf7b86041df6397ffca826d1e0c6e6cd792a6e4913f798d8c13fa03093`. The ZIP contains all five General source roles.
- Chicken `subset-end-to-end` with explicit `score_min: L,0,-0.6`: exit 0, wall `16:07.16`, CPU `101%`, max RSS `825,864 KiB`; Cutadapt retained 17,208 of 20,000 reads; 14,155 alignment units / EM groups; EM converged in 12 iterations; 168 public candidates across 7 RNA types; all 168 candidates have direct genomic locations. A previously started chicken `subset-local` run was stopped by scope steering to avoid a redundant local-mode comparison; its partial directory is retained in scratch as an aborted attempt and is not used as evidence.
- Dog full library `SRR3659971` through normal `identify` Auto-build: exit 0, wall `12:02.96`, CPU `142%`, max RSS `726,640 KiB`; 2,917,037 raw reads, 2,537,238 retained by Cutadapt, 1,782,369 alignment units / EM groups, EM converged in 8 iterations with conservation error `9.31e-10`; 11,656 public candidates across 14 RNA types; all 11,656 candidates have direct genomic locations; 55,335 annotated reference units.
- Chicken full library `SRR10868942` through normal `identify` Auto-build: exit 0, wall `17:10.91`, CPU `114%`, max RSS `850,008 KiB`; 1,396,171 raw reads, 179,088 filtered fragments, 1,001,572 alignment units / EM groups, EM converged in 10 iterations with conservation error `6.98e-10`; 2,642 public candidates across 14 RNA types; all 2,642 candidates have direct genomic locations; 72,689 annotated reference units.
- Bat normal Auto-build entry produced the expected missing-role response: HTTP 400 for Ensembl `eptesicus_fuscus`, `MissingReferenceRolesError` for roles `genome` and `gtf`, and an editable `scratch/references/bat-auto-missing/auto-build.yml`. The failed task plan contains `config.json`, `effective.json` and run-state metadata, with no FASTQ execution or index.
- Bat paired technical subsets were streamed from public ENA URLs: `SRR36489423` (Efk3B mock 3, control condition) and `SRR36489430` (Efk3B polyIC 3, label condition), 20,000 read pairs each. Receipts are in `scratch/logs/bat-srr36489423-subset.json` and `scratch/logs/bat-srr36489430-subset.json`.
- Bat explicit RefSeq source YAML validated through the public `reference --dry-run` entry; `bat-full.yml` also passed `identify --dry-run`.
- Dog and chicken full results were reopened in a fresh installed-wheel Python process from `/tmp` with `PYTHONPATH` unset. Public `candidates`, `evidence`, `samples` and `alignment` exports match the sealed files byte-for-byte; annotations, distribution and reproduction artifacts exported successfully. Receipt: `dog-chicken-consumption-receipt.json`.
- Whole-reference coordinate audit for dog and chicken passed: dog 55,335/55,335 and chicken 72,689/72,689 catalog IDs have unique coordinate rows on the selected assembly, with no missing-location entries and no catalog/coordinate mismatches. Receipt: `reference-library-coordinate-audit-dog-chicken.json`.
- Human first cold-start `identify` attempt failed during the RNAcentral download after five attempts before compilation or FASTQ analysis. The successful `human-full-retry-1` run used the same round's 13 verified official files through an explicit local-source YAML with `allow_network: false`; the normal `identify` entry validated, compiled, bound and ran the H9 four-run task. Result: exit 0, wall 2:53:19, max RSS 6,538,900 KiB, 11,927 public candidates across 10 RNA types; whole-reference audit found 8,451 catalog IDs and 536 non-genomic records, all with explicit reasons (0 without reason). Built-in HTTP cold-start success remains unclaimed.
- Bat manual RefSeq recovery completed through the normal `identify` entry with the explicit `prepared-role` YAML. Result: exit 0, wall 10:50.78, max RSS 4,906,240 KiB; 48 genome sequences, 30,977 GTF gene IDs, 0 sequence-ID mismatches; 7,314 non-zero genes across two 20,000-pair technical subsets. The 1-vs-1 design produces descriptive statistics without P/FDR and therefore 0 public candidates by design; all 7,314 non-zero feature IDs resolve to GTF gene IDs, names and genomic coordinates.
- All four scenarios were reopened through the installed public API in a fresh process: exported tables match sealed files byte-for-byte and annotations/distribution/reproduction artifacts exported successfully. Whole-reference audit and Bat source traceability receipts are stored under `result/`.
- AMOUR supplemental coordinate handoff: the first real-subset attempt failed in Ensembl source receipt construction (`ensembl-gallus-gallus-genome`); commit `531f2dc` fixed local official source inclusion and the follow-up wheel was installed. A retry without the tool prefix failed on missing `salmon`; with the isolated prefix exported, the real 20,000-read subset failed in Kallisto because all reads are 20-30 nt and the preserved index uses `k=31` (2,365 deduplicated reads, 0 pseudoaligned). The deterministic synthetic positive from `ENSGALT00010000007.1` (120 reads, 50 nt) completed the normal `identify` entry: exit 0, wall 5:00.59, CPU 118%, max RSS 1,401,304 KiB; 117/120 pseudoaligned, count 117.0, TPM 1,000,000.0, and `Candidate-000001` annotated to `MT:2823-3798(+)` via `rna_coordinates`. Fresh installed-wheel reopening matched sealed exports. Receipt: `chicken-amour-coordinate-handoff.json`.

## Status

- Stage 3 execution and evidence collection, including the supplemental AMOUR coordinate-handoff receipt, are complete. Large scratch artifacts are retained only until final receipt verification and cleanup.
