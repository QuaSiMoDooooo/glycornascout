# Stage 07: Failure boundaries on isolated small fixtures

## Scope and command

This stage uses small synthetic FASTQ files, a copied reference ZIP and a
separate output root under the temporary scratch tree. It does not alter any
completed scenario, raw FASTQ, reference source or formal Web data.

```bash
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
cd /tmp
/usr/bin/time -v \
  -o "$SCRATCH/logs/failure-boundary-checks-time.txt" \
  "$SCRATCH/venv/bin/python" \
  "$WORKTREE/test/real-world-end-to-end/main/07-failure-boundaries/script/run-failure-checks.py" \
  --scratch "$SCRATCH" \
  --worktree "$WORKTREE" \
  --result "$WORKTREE/test/real-world-end-to-end/main/07-failure-boundaries/result"
```

- Installed package under test: `0.1.0` from commit `4c2d99e`, wheel
  SHA-256 `2fbcd299bc94dab2f9301463709b73c36afef435e8b2239c9eaa7c7277b03c08`.
- Outcome: exit `0`, wall `5.23`, CPU `381%`, maximum RSS `96,288 KiB`.
- Machine-readable receipt: `failure-boundary-checks.json`.

## Five checks

| Check | Trigger | Observed contract |
|---|---|---|
| `pe_missing_pair` | Paired-end General config with a non-existent R2 | Exit 1 with `Error: General Pipeline: missing_R2.fastq.gz: FASTQ file is missing or empty`; no `glycornascout-run.json`, no `analysis/public` and no `analysis/result` tables. |
| `planned_input_change` | Reuse a dry-run directory after changing an input path | Exit 1 with a field-level `Existing plan file differs` difference; original `config.json` and `effective.json` hashes unchanged and no `analysis` result tree. |
| `planned_reference_change` | Reuse a dry-run directory after changing the reference ZIP | Exit 1 with explicit `config.reference.bundle` and effective bundle differences; original plan hashes unchanged. |
| `committed_directory_repeat` | Re-run a completed scenario directory | Exit 1 with `Output directory already contains a committed GlycoRNAScout lifecycle; choose a new output directory`; sealed receipt, candidate, evidence, annotation, config and effective hashes unchanged; top-level file list unchanged. |
| `missing_tools` | Empty isolated tool prefix | `doctor --json` reports missing checks (33 missing rows, including `native_tool:blastn`) with bootstrap remediation; `tool --blast` exits 1 with `Error: blastn is not available in the active environment`. |

## Contract note

For the rejected paired-end task, the task directory can retain package plan
files (`config.json`, `effective.json`), lifecycle state and task-local
reference staging created before execution. Those are not public scientific
results. The check is therefore tied to absence of a committed run receipt
and absence of result/public tables, not absence of the entire task directory.
The previous audit JSON in scratch records the earlier over-broad assertion;
the corrected script and this receipt reflect the package output contract.
