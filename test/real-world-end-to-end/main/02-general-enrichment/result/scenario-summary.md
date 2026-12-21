# Scenario A: General Pipeline full four-library enrichment

## Scope and identities

- Scope: real raw FASTQ, Mouse, single-end, four complete libraries, explicit `rpal-compatible` preprocessing, General Pipeline enrichment comparison.
- Inputs:
  - `example/general-pipeline/input-r01.fastq.gz` (637,748,372 bytes)
  - `example/general-pipeline/input-r02.fastq.gz` (366,286,128 bytes)
  - `example/general-pipeline/enriched-r01.fastq.gz` (1,504,173,939 bytes)
  - `example/general-pipeline/enriched-r02.fastq.gz` (2,822,741,750 bytes)
- Reference: source-supported-v2 Mouse source ZIP, SHA-256 `634176190a5be27dbdf98f162c6e76f32ae70ec23bdd05c9eb91cf04be5608ca`, audit `passed`, 12,217 annotation units.
- Execution version: `cutadapt-em-v2`; EM limit 30, relative tolerance 0.001.
- Final installed wheel: `wheels/55fa1c3/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256 `03b189d7bab528c81d31d1557fba1c71aea0bfb679a7833e9838ee2d1d138b35`.
- Fix commits included: `9bbd9bb` (preserve lexical task paths through the report boundary) and `55fa1c3` (propagate the validated public thread count into General native execution).
- Environment: isolated `venv` under the task scratch tree; `PYTHONPATH` unset; working directory `/tmp`.

## Actual command

```bash
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
cd /tmp
/usr/bin/time -v \
  "$SCRATCH/venv/bin/glycornascout" identify \
  --config "$WORKTREE/test/real-world-end-to-end/main/02-general-enrichment/data/general-enrichment-full.yml"
```

## Attempts and resource result

| Attempt | Package identity | Effective alignment threads | Result | Wall time | CPU | Max RSS | Exit |
|---|---|---|---:|---:|---:|---:|---:|
| 1 | wheel `61b8d6e` (`5c88bf92...`) | `bowtie2 -p 1`, `cutadapt -j 1` | Failed after science completed while sealing report path | 2:23:35 | 149% | 1,116,164 KiB | 1 |
| 2 | wheel `55fa1c3` (`03b189d7...`) | `bowtie2 -p 8 --reorder`, `cutadapt -j 8` | Committed | 59:30.42 | 614% | 1,111,660 KiB | 0 |

Attempt 1 failed with `WorkflowError: Receipt path is outside the task directory` because `generate_result_report()` resolved the requested lexical output path through the authorized `/mnt/raid/wutian/mytank` symlink to `/mnt/tank/...` before receipt-relative serialization. The full recomputation was justified by the changed actual execution contract (thread count and Bowtie2 `--reorder`), not by the report-path fix alone. Attempt 1 remains under `scenarios/general-enrichment/failed-attempt-61b8d6e` for diagnosis.

## Scientific comparison

- Candidate count: 29 in both attempts and in the frozen Web General demo baseline `Unified-General-Pipeline-demo-3a66b7c2005e4853a477f2daf33b9e8a`.
- Candidate identities: exact same 29 identifiers, order, RNA types, annotations, statistical integer totals, Fisher P values and BH FDR values.
- Attempt 1 versus attempt 2 candidate field differences: zero material differences; maximum absolute floating-point difference `1.862645149230957e-09`, maximum relative difference `1.6203155324102425e-15`.
- Web baseline versus attempt 2 candidate field differences: zero material differences; maximum absolute difference `1.862645149230957e-09`, maximum relative difference `2.018990270642439e-15`.
- QC differences are limited to floating-point `em_conservation_error` after parallel-alignment ordering: maximum absolute difference `2.79396772385e-09` against the Web baseline and `9.31322574615e-10` against attempt 1. All integers, convergence flags, iteration limits, candidate sets and statistical totals match.
- Representative candidate `URS000005203B_10090`: count `9.296757473947775`, baseline count `0.002603261729575914`, fold `3383.34872`, P `0.002482585095`, FDR `0.04645629534`.

## Per-library QC

| Sample | Raw reads | Retained reads | EM groups | EM iterations | Converged | Last L1 change |
|---|---:|---:|---:|---:|---:|---:|
| input-r01 | 16,803,876 | 9,932,069 | 7,312,253 | 30 | false | 23,035.3949807 |
| input-r02 | 9,944,695 | 6,005,515 | 4,397,987 | 30 | false | 13,273.8836349 |
| enriched-r01 | 43,084,910 | 12,728,842 | 5,770,970 | 30 | false | 21,435.9375622 |
| enriched-r02 | 85,390,529 | 19,643,564 | 6,589,435 | 30 | false | 21,965.1645431 |

## Contract and output checks

- Public workflow name is `General Pipeline` in `config.json`, `effective.json`, `glycornascout-run.json` and public artifacts.
- Public receipt paths are task-relative; `report.html`, `analysis/public/candidates.tsv`, `analysis/public/evidence.tsv`, `analysis/public/candidate-annotations.json`, `analysis/public/rna-distribution.json`, and `analysis/public/samples.tsv` exist.
- Scan of 21 public/receipt text artifacts found zero occurrences of the other 11 native workflow machine keys and native assay aliases. The token `rpal` occurs only as the documented public rPAL reference-family path/name (`.../rpal/source-supported-v2/mouse.zip`) and `unified-rpal-source-supported-v2`, not as a workflow output alias.
- The finished task directory occupies 23 MiB after bulk intermediates were removed; the complete scratch tree was 6.4 GiB at scenario completion.
