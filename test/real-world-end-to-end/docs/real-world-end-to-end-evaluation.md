# GlycoRNAScout real-world end-to-end evaluation

## Scope and conclusion

This evaluation exercised the installed `glycornascout 0.1.0` wheel as an
independent package from public CLI and Python API entry points. The
evaluation window was 2026-12-21 12:46 +08:00 through 2026-12-22 06:11
+08:00. The source worktree was
`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
on branch `codex/glycornascout-web-sync-stage2-20261217`; the final
scientific source baseline used by the last Motif retry was `4c2d99e`.

All four approved real-FASTQ scenarios completed through installed wheels:
General four-library enrichment, human RT-stop eight-run mapping, WGA two-library
compatibility and General paired-end abundance engineering validation. The
completed outputs were reopened in a new process, exported and checked. A
Motif downstream run from the human RT-stop result exposed one package-side
repeat-member lookup defect; commit `4c2d99e` fixed it and one retry succeeded.
Five isolated failure-boundary checks also passed.

No formal Web source, MongoDB state, official reference selection, production
result, release tag, PyPI/TestPyPI distribution or Pages deployment was
modified. The temporary scratch tree and its project mapping were removed
after evidence consolidation.

## Evidence layers

| Layer | What was actually run | Relation to other evidence |
|---|---|---|
| Installed package | New Python 3.12.3 venv, wheel installed in `site-packages`, cwd `/tmp`, no `PYTHONPATH`; public bootstrap and 37-check `doctor` | All scenario and Motif executions below used installed wheels |
| Full real FASTQ A | Four complete Mouse libraries, General Pipeline enrichment, explicit `rpal-compatible` preprocessing | Final run used wheel `55fa1c3`; earlier `61b8d6e` attempt was kept only as failure evidence |
| Full real FASTQ C | Eight complete human runs, two cohorts, two Input and two Enriched libraries per cohort | Final resumed run used wheel `90a4a0a` and reused verified build/HeLa quantification from the earlier attempt |
| Full real FASTQ D | Two approved Mouse pMN libraries, WGA-glycoRNA-profiling compatibility | Final run used wheel `7dfa08e`; earlier `7130b38` attempt failed before science |
| Full real FASTQ B | Two real paired-end poly(A) mock Input libraries, General abundance detection | Used wheel `7dfa08e`; engineering validation only, not a glycoRNA biological conclusion |
| Result consumption | Fresh-process reopening and export of A/C/D/B committed outputs | No FASTQ, alignment or EM recomputation |
| Motif downstream | H9 site windows from the committed C result | Reused C output; no FASTQ rerun. Initial attempt failed in package preparation; one retry after `4c2d99e` succeeded |
| Failure boundaries | Synthetic tiny FASTQ and copied reference in isolated scratch paths | Small fixtures only; did not alter completed scenarios |

## Full FASTQ scenario results and resources

| Scenario | Final package | Outcome | Candidates | Wall | Peak RSS | Exit |
|---|---|---|---:|---:|---:|---:|
| A General Mouse enrichment | wheel `55fa1c3`, SHA-256 `03b189d7bab528c81d31d1557fba1c71aea0bfb679a7833e9838ee2d1d138b35` | committed, 29 candidates matching the Web baseline in identity and statistics | 29 | 59:30.42 | 1,111,660 KiB | 0 |
| C human RT-stop mapping | wheel `90a4a0a`, SHA-256 `b9e8536c4b095202ce8c4be6163cb49c3122c7910447fb064fcd646311ff3095` | committed, both cohorts complete | 23,373 | 2:39:49 | 6,262,208 KiB | 0 |
| D WGA Mouse Cell24 compatibility | wheel `7dfa08e`, SHA-256 `7e0e10792c145bcd3a99d7831e0280f46e92fb16a051a2a6f1f24bc8834552d3` | committed; public candidates exclude Genome consistently | 2,779 | 3:21:37 | 16,088,024 KiB | 0 |
| B General paired-end abundance | wheel `7dfa08e`, SHA-256 `7e0e10792c145bcd3a99d7831e0280f46e92fb16a051a2a6f1f24bc8834552d3` | committed; concordant pairs counted once, fragment EM grouping | 3,606 | 35:43.12 | 501,752 KiB | 0 |

- A candidate types: SRP RNA 2, miRNA 1, mt-tRNA 1, rRNA 3, snRNA 16,
  snoRNA 3, tRNA 3. Per-library QC: input-r01/02 and enriched-r01/02
  retained 9,932,069, 6,005,515, 12,728,842 and 19,643,564 reads.
- C candidate types: tRNA 8,979, snoRNA 5,323, snRNA 4,890, rRNA 2,752,
  SRP_RNA 651, Y_RNA 398, ncRNA 124, pre_miRNA 110, scaRNA 100, miRNA 41,
  telomerase_RNA 5. HeLa contributes 11,446 candidates and H9 11,927. All
  23,373 evidence rows are tested with edgeR quasi-likelihood.
- D native archive has 3,244 rows, of which 465 are Genome; the public
  candidates/evidence/annotations all contain the same 2,779 IDs after
  mandatory Genome exclusion. Per-library quantification totals are 3,112,116
  (pMN_Input) and 9,922,920 (pMN_WGA).
- B has 45,852,129 and 40,053,486 retained pairs, 566,785 and 533,419
  concordant candidate fragments, and 20/19 EM iterations with convergence
  true. All 3,606 abundance rows are fractional with RPM/TPM and empty
  P/FDR/fold semantics.

Detailed commands, inputs, references, per-library tables and interpretation
are in `../main/02-general-enrichment/result/scenario-summary.md`,
`../main/03-cell21-rtstop/result/scenario-summary.md`,
`../main/04-wga-cell24/result/scenario-summary.md` and
`../main/05-general-pe-abundance/result/scenario-summary.md`.

## Package fixes found by the evaluation

| Commit | Defect fixed | Evidence scope |
|---|---|---|
| `9bbd9bb` | report paths resolved through an authorized symlink crossed the task boundary during receipt sealing | A first attempt; final rerun had changed execution threads |
| `55fa1c3` | validated General thread count was not propagated to actual native commands | A final run |
| `4baed18` | schema-3 native archive export searched only public path, not task-local `analysis/result` | result consumption |
| `7130b38` | human RT-stop auto-build selected ordinary unified reference instead of method-contract reference | C |
| `b474234`, `191748f`, `1bfa2f4`, `fc0e78f` | Cell21 fixed filters, bound-task reuse, workflow identity normalization and effective snapshot recovery | C |
| `90a4a0a` | verified completed Cell21 reference build could not be reused on resume | C |
| `7dfa08e` | registered source-only ZIP identity was rejected at the public user boundary | D; wheel also used by B |
| `4c2d99e` | repeat member site IDs were not resolved through `repeat_segments.tsv`; SHA and 0-based coordinates were preserved | Motif retry |

The first A wheel `61b8d6e` supplied the native-tool binding baseline; it is
not a separate defect commit.

## Result reopening and export

The result-consumption command ran in a fresh Python process with wheel
`7dfa08e`, `PYTHONPATH` unset, cwd `/tmp`, and imported from
`site-packages`. It exited 0 in `2:14.94`, CPU `104%`, max RSS `290,988 KiB`.
All four `candidates.tsv`, `evidence.tsv`, `samples.tsv` and `alignment.tsv`
exports matched the sealed task bytes. Annotations, distribution,
reproduction and native archives exported successfully for all four.

| Result | Candidates | Distribution unit and selected total | Export checks |
|---|---:|---|---|
| A General enrichment | 29 | estimated molecules, 42,674.720901 | 4/4 tables, 4/4 artifacts |
| C RT-stop | 23,373 | RT-stop reads, 4,551,465 | 4/4 tables, 4/4 artifacts |
| D WGA Cell24 | 2,779 | weighted reads, 6,847,291 | 4/4 tables, 4/4 artifacts |
| B General PE abundance | 3,606 | estimated molecules, 1,100,140.431136 | 4/4 tables, 4/4 artifacts |

The machine-readable receipt is
`../main/06-result-consumption/result/result-consumption-summary.json`; the
human-readable receipt is `../main/06-result-consumption/result/scenario-summary.md`.

## Motif retry

- First attempt: exit 1, wall `0:18.47`, max RSS 122,428 KiB. Error:
  `Task reference FASTA lacks 16 requested record(s): URS000000A142_9606,
  URS00000F9D45_9606, URS0000103047_9606, URS000032B6B6_9606,
  URS000035C796_9606`. Runtime/tool discovery was not missing; the package
  failed while preparing site windows before running AME/FIMO/STREME.
- Root cause and fix: `repeat_fasta.fa` stores a concatenated
  `Repeat_regions` container, whereas site evidence uses member RNA IDs.
  `repeat_segments.tsv` provides the interval mapping and source-sequence
  checksum. Commit `4c2d99e` resolves member windows from that sidecar,
  rejects malformed/checksum-mismatched segments with a domain error and keeps
  the 0-based native `reference_position` conversion.
- Rebuilt wheel: commit `4c2d99e`, SHA-256
  `2fbcd299bc94dab2f9301463709b73c36afef435e8b2239c9eaa7c7277b03c08`.
  One retry exit 0, wall `1:06.13`, CPU 122%, max RSS 126,832 KiB.
- Retry output: 1,000 H9 windows, 500 positive and 500 control from 33,065
  source sites; all window centers are 1-based position 26; 51-nt windows
  with 25-nt flanks; branches genome 545, repeat 310, tRNA 145; 17 distinct
  repeat reference IDs. Input summary: 0 padded, 89 ambiguous, 431 positive
  and 469 control analyzed. Native results: AME 0 motifs, FIMO 599, STREME 4,
  5,403 total hits. AME zero is a valid tool result, not an execution error.
- Input/output receipts: `site-motif-summary.json` and compact
  `motif-result-summary.json` in
  `../main/08-motif-downstream/result/`. The full per-hit `result.json` and
  sequence windows were temporary scratch outputs and were removed with the
  scratch tree.

## Failure boundaries

The five isolated checks exited 0 as an audit harness and passed in 5.23
seconds, CPU 381%, max RSS 96,288 KiB:

- paired-end missing R2: CLI exit 1 with
  `General Pipeline: missing_R2.fastq.gz: FASTQ file is missing or empty`;
  no `glycornascout-run.json`, no `analysis/public`, no `analysis/result` tables;
- changed input in an existing dry-run directory: exit 1 with field-level
  `Existing plan file differs`; original plan hashes unchanged; no result tree;
- changed reference ZIP: exit 1 with explicit bundle-path differences; original
  plan hashes unchanged;
- reuse of a committed directory: exit 1 with
  `Output directory already contains a committed GlycoRNAScout lifecycle`; all
  sealed artifact hashes and top-level entries unchanged;
- empty tool prefix: `doctor --json` reports 33 missing rows including
  `native_tool:blastn` with bootstrap remediation; `tool --blast` exits 1 with
  `blastn is not available in the active environment`.

The check script intentionally treats task-local plan/reference staging files
as non-public diagnostic state; only public result tables and a committed
receipt are forbidden on the rejected paired-end task. The exact JSON receipt
is `../main/07-failure-boundaries/result/failure-boundary-checks.json`.

## Verification and cleanup

- Targeted pytest: `tests/test_site_evidence.py` plus
  `tests/test_docs_cli_parity.py` passed 314 tests.
- `mypy --strict src/glycornascout/site_evidence.py` passed; Ruff check and
  format check passed for both evaluation Python scripts.
- The temporary scratch tree was verified as
  `/mnt/tank/wutian/project/glycornascout-real-world-e2e-20261221T1246+0800`
  (owner `wutian:wutian`, 122 GiB allocated, 246,062,907,311 apparent bytes).
  No active process, open FD or cwd referenced it. The ignored `scratch` link
  was unlinked, then only that unique tree was removed with
  `rm -rf --one-file-system`. The real path, logical path and project link are
  absent after cleanup; tank available bytes increased by 128,584,777,728.
  Original FASTQ and source reference files were left intact. The detailed
  receipt is `scratch-cleanup-receipt.json`.

## Remaining boundaries

- The public Pages installation channel still points to the older 12-workflow
  wheel; this evaluation verified the approved local candidate wheel, not a
  PyPI or Pages publication.
- Full FASTQ was not rerun for the Motif downstream or failure checks. Motif
  used the committed C site result, and failure checks used synthetic tiny
  fixtures.
- No new full-species reference rebuild or full re-execution of all 13
  workflows was performed. Official production reference selection and
  formal Web state remain unchanged.
- The only unverified release-level operation is publishing/deploying this
  evaluated package; that operation was outside this task's authorization.
