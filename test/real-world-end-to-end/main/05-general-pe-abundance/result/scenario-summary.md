# Scenario B: General Pipeline paired-end abundance execution

## Scope and identity

- Application/engineering scope: two real GSE224128 paired-end poly(A)-selected mock Input libraries (`SRR23286303` and `SRR23286302`) through the public Python API, `General Pipeline`, `abundance_detection`, RNA level, mouse, GRCm39. These are poly(A) mock libraries, not a glycoRNA-capture experiment; this run validates paired-end preprocessing, fragment counting, abundance quantification and result contracts and makes no glycoRNA biological conclusion.
- Reference: frozen `source-supported-v2` Mouse source ZIP, SHA-256 `634176190a5be27dbdf98f162c6e76f32ae70ec23bdd05c9eb91cf04be5608ca`; audit `passed`; 12,217 annotation units.
- Final installed wheel: `wheels/7dfa08e/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`, SHA-256 `7e0e10792c145bcd3a99d7831e0280f46e92fb16a051a2a6f1f24bc8834552d3`; imported from isolated `site-packages`; no `PYTHONPATH`; cwd `/tmp`.
- Existing planned `config.json` / `effective.json` in the same output directory were upgraded to `execute=true` before execution.

## Actual command and outcome

```bash
export TMPDIR="$SCRATCH/tmp" XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime" GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
cd /tmp
/usr/bin/time -v -o "$SCRATCH/logs/general-pe-abundance-time.txt" \
  "$SCRATCH/venv/bin/python" \
  "$WORKTREE/test/real-world-end-to-end/main/05-general-pe-abundance/script/run-scenario.py" \
  "$WORKTREE/test/real-world-end-to-end/main/05-general-pe-abundance/data/general-pe-abundance-full.yml" \
  "$SCRATCH"
```

- Outcome: exit 0, wall `35:43.12`, CPU `275%`, max RSS `501,752 KiB`; public `glycornascout-run.json` status `committed`.
- Both the generic engine precheck and the General preparation branch streamed all four input FASTQ files with full gzip/FASTQ validation before creating scientific outputs. This accounts for roughly 21 minutes of the run; the validation code path was not bypassed.
- Actual Cutadapt: one explicit `custom` pass, `-a AGATCGGAAGAGC -A AGATCGGAAGAGC -e 0.1 -O 5 -q 20 -Q 20 -m 20:20 --pair-filter both -j 8`.
- Actual PE alignment: `bowtie2 -p 8 -k 10 --seed 0 --very-sensitive-local --reorder --norc --no-mixed --no-discordant` against the selected RNA index. `--no-mixed --no-discordant` keeps concordant pairs only and the quantification receipt has `paired_fragments_count_once=true`.
- UMI configuration: `source=none`, `read1_length=0`, `read2_length=0`; `em_grouping_basis=fragment`; `usable_umi_groups`, `valid_umi_units`, `missing_umi_units` and `umi_groups` are empty/null, so no numeric UMI-group count is emitted.

## Per-library execution receipts

| Field | SRR23286303 | SRR23286302 |
|---|---:|---:|
| Raw reads (both ends) | 91,704,956 | 80,107,490 |
| Raw input fragments (pairs) | 45,852,478 | 40,053,745 |
| Cutadapt pairs input | 45,852,478 | 40,053,745 |
| Cutadapt filtered pairs | 349 | 259 |
| Retained pairs / alignment input | 45,852,129 | 40,053,486 |
| Concordant candidate fragments | 566,785 | 533,419 |
| EM groups (fragment basis) | 566,785 | 533,419 |
| EM iterations / converged | 20 / true | 19 / true |
| EM last L1 change | 544.2848347183943 | 522.6195167576794 |
| EM conservation error | 0.0 | 0.0 |

- Bowtie2 reported 1.24% and 1.33% overall concordant-alignment rates for the two libraries; filtered MAPQ records, strand records and proper-pair records were all 0 under the configured `mapq=0`, forward strand and concordant-pair contract.
- EM contract: `cutadapt-em-v2`, AS-weighted EM, `weight_mode=AS`, `beta=0.1`, `gamma=1.0`, `em_max_iterations=30`, relative tolerance `0.001`, `em_per_read_delta_as=2`, `em_per_read_top_k=0`. Both libraries converged with zero conservation error.

## Abundance result contract

- Public candidates, evidence and `candidate-annotations.json` each contain the same 3,606 candidate IDs.
- All 3,606 rows retain fractional `count` values with numeric RPM and TPM; all have `fold_change_status=not_applicable`, and `p_value` / `fdr` are empty (0 populated values). `comparison-status.json` has `comparisons=[]`, consistent with Input-only abundance detection.
- Public `analysis/public/rna-distribution.json`: `aligned_read_unit=estimated_molecules`, `aligned_read_scope=final_candidates`, `aligned_read_status=available`, `selected_total=1,100,140.431136`; the two sample selected totals are `566,745.439916` and `533,394.99122` and sum exactly to the global selected total. Per-category final candidate counts sum to 3,606.
- Example fractional result: `Candidate-000001` (`URS0000000CE0_10090`, `tRNA-Ile`, `tRNA`) has count `21.24205265544462`, RPM `19.30737632`, TPM `97.69461208`, `fold_change_status=not_applicable`; its evidence records fractional per-library counts for both libraries.
- `report.html` displays 3,606 candidates in the General Pipeline result view. `glycornascout-run.json` records task-relative public artifacts and SHA-256 hashes.

## Evidence status

- Full raw paired FASTQ execution completed through the public Python API, including custom Cutadapt, real concordant-pair Bowtie2 alignment, EM abundance estimation, annotation, distribution and report.
- Large temporary intermediates and isolated environment remain in the task scratch tree until final consolidation and safe cleanup; concise receipts and commands are retained in Git.
- No formal Web service, database, production reference selection or production result was modified.
