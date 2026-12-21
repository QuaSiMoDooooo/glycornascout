# Scenario D: Cell24 / WGA two-library compatibility

## Scope and identity

- Real raw FASTQ, mouse, approved two-library `pMN` design: `SRR27034834` (`pMN_Input`) and `SRR27034830` (`pMN_WGA`).
- Official frozen source-only Cell24 mouse ZIP: SHA-256 `6a72d9d7976e5abec4697eaa9dd1e76b25409492e5bd58e962df4c178a4f45ce`; source manifest SHA-256 `958e38f2995c547b97e87c28eb82528a548ed010b587cc907bc54925ab437875`; snapshot `unified-2026-11-07-v1`; GRCm39.
- Reference built in the job from five uploaded source roles: 432,359 annotation units (432,358 directly mapped, 1 without direct genomic mapping).
- Final installed wheel: `wheels/7dfa08e/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256 `7e0e10792c145bcd3a99d7831e0280f46e92fb16a051a2a6f1f24bc8834552d3`; imported from isolated `site-packages`, no `PYTHONPATH`, cwd `/tmp`.

## Actual command and outcome

```bash
export TMPDIR="$SCRATCH/tmp" XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime" GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1 PYTHONPATH=
cd /tmp
/usr/bin/time -v -o "$SCRATCH/logs/wga-cell24-time.txt" \
  "$SCRATCH/venv/bin/glycornascout" identify \
  --config "$WORKTREE/test/real-world-end-to-end/main/04-wga-cell24/data/wga-cell24-full.yml"
```

- Outcome: exit 0, wall `3:21:37`, CPU `598%`, max RSS `16,088,024 KiB`.
- `threads=8`; outer Snakemake used `--cores 8 --resources mem_mb=128000`; reference builds used 8 threads; actual sample Bowtie2 commands used `-p 4`.
- Configuration: `counts_per_library=30`, `fdr=0.05`, `rpm_fold=4`, one Input and one WGA library, hence `N=2` and strict effective candidate filter `Total count > 60` for within-group `WGA vs Input`.
- First attempt failed before science because the frozen official source-only ZIP carries the registered internal Cell24 bundle identity. Fix `7dfa08e` accepts registered source bundle identities while keeping task runtime-bundle validation strict. Rejected attempt evidence remains under `scratch/scenarios/wga-cell24/first-failure-evidence` (exit 1, 0.73 s, RSS 67,860 KiB).

## Scientific and output checks

- Native candidate table inside `analysis/result/native-results.tar.gz`: 3,244 data rows, of which 465 are `Genome`.
- Public `candidates.tsv` and `evidence.tsv`: 2,779 rows each after consistent Genome exclusion; both candidate-ID sets are identical and equal the 2,779 keys of `candidate-annotations.json`.
- Public row counts by RNA type: circRNA 1,855; rRNA 772; snoRNA 41; snRNA 39; tRNA 35; miRNA 20; ncRNA 11; pre_miRNA 3; SRP_RNA 1; scaRNA 1; antisense_RNA 1; Genome 0.
- Distribution: `aligned_read_status=available`, `weighted_reads`, selected total 6,847,291 = `pMN_Input` 110,560 + `pMN_WGA` 6,736,731 = sum of aligned-read categories. Identity chart has 1,968 distinct `(RNA type, RNA identity)` entries; its unit is distinct from the 2,779 sequence-candidate rows. Genome is absent.
- Quantification totals equal `sequence_count_sum`: `pMN_Input` 3,112,116 and `pMN_WGA` 9,922,920.
- `glycornascout-run.json` status is `committed`; `report.html` shows 2,779 candidates and the `pMN: WGA vs Input` read-level comparison. Task-relative artifacts and SHA-256 values are recorded in the run receipt.
- Historical paper-version counts 1,618 / native 3,244 are background only and not acceptance targets. This run's public result is the current frozen-reference result after mandatory Genome exclusion.

## Evidence status

- Raw-FASTQ scientific execution, public conversion, annotation, distribution and report completed.
- Large intermediates and isolated wheel environment stay in the temporary task scratch tree until final consolidation and safe cleanup; concise receipts and reproducible commands live in Git.
- No formal Web, MongoDB, official reference source or production result was modified.
