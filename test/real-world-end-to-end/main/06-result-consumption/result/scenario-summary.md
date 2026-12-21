# Stage 06: Result reopening, filtering, distribution and export

## Runtime and scope

- This stage reads already committed task directories; it does not rerun FASTQ
  preprocessing, alignment or EM.
- Runtime: Python 3.12.3 in the isolated scratch venv, working directory
  `/tmp`, `PYTHONPATH` unset. The imported module was
  `scratch/venv/lib/python3.12/site-packages/glycornascout/__init__.py`
  from the installed `0.1.0` wheel, not the source tree.
- Result-consumption wheel: commit `7dfa08e`, SHA-256
  `7e0e10792c145bcd3a99d7831e0280f46e92fb16a051a2a6f1f24bc8834552d3`.
- Scope: reopen all four completed scenarios through `GlycoRNAScout()`,
  `results()`, `candidates()`, `sections()`, `distribution()`,
  `reproduction()`, `export_table()` and `export_artifact()`.

## Command and resource receipt

```bash
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
cd /tmp
/usr/bin/time -v \
  -o "$SCRATCH/logs/result-consumption-time.txt" \
  "$SCRATCH/venv/bin/python" \
  "$WORKTREE/test/real-world-end-to-end/main/06-result-consumption/script/consume-results.py" \
  --export-root "$SCRATCH/scenarios/result-consumption/exports" \
  --summary "$SCRATCH/logs/result-consumption-summary.json" \
  general-enrichment="$SCRATCH/scenarios/general-enrichment/full" \
  cell21-rtstop="$SCRATCH/scenarios/cell21-rtstop/full" \
  wga-cell24="$SCRATCH/scenarios/wga-cell24/full" \
  general-pe-abundance="$SCRATCH/scenarios/general-pe-abundance/full"
```

- Outcome: exit `0`, wall `2:14.94`, CPU `104%`, maximum RSS
  `290,988 KiB`.
- The exact machine-readable receipt is preserved beside this summary as
  `result-consumption-summary.json`.

## Results reopened in a fresh process

| Label | Public candidates | Result unit and selected total | Tables (byte-identical to sealed) | Artifacts |
|---|---:|---|---|---|
| `general-enrichment` | 29 | `estimated_molecules`, 42,674.720901 | 4/4 | 4/4 ok |
| `cell21-rtstop` | 23,373 | `rt_stop_reads`, 4,551,465 | 4/4 | 4/4 ok |
| `wga-cell24` | 2,779 | `weighted_reads`, 6,847,291 | 4/4 | 4/4 ok |
| `general-pe-abundance` | 3,606 | `estimated_molecules`, 1,100,140.431136 | 4/4 | 4/4 ok |

All four public exports (`candidates.tsv`, `evidence.tsv`, `samples.tsv`,
`alignment.tsv`) matched the sealed task-local bytes after reopening. All
four artifact exports (`candidate-annotations.json`, `rna-distribution.json`,
`reproduction.json`, `native-results.tar.gz`) completed successfully.

### Candidate-type counts

- General enrichment: SRP RNA 2, miRNA 1, mt-tRNA 1, rRNA 3, snRNA 16,
  snoRNA 3, tRNA 3.
- Human RT-stop: tRNA 8,979, snoRNA 5,323, snRNA 4,890, rRNA 2,752,
  SRP_RNA 651, Y_RNA 398, ncRNA 124, pre_miRNA 110, scaRNA 100, miRNA 41,
  telomerase_RNA 5.
- WGA Cell24: circRNA 1,855, rRNA 772, snoRNA 41, snRNA 39, tRNA 35,
  miRNA 20, ncRNA 11, pre_miRNA 3, SRP_RNA 1, scaRNA 1, antisense_RNA 1.
- General PE abundance: tRNA 2,792, snRNA 196, miRNA 158, rRNA 151,
  snoRNA 151, 7SK-RNA 56, mt-tRNA 51, SRP RNA 23, mt-rRNA 16, RNase P RNA 4,
  scRNA 4, scaRNA 4.

### Representative candidate fields

- General enrichment: `Candidate-000008`, `URS00003C3031_10090`
  (`U2 snRNA`, snRNA), count 12,800.38995183715, baseline 2,133.0258493211522,
  fold 5.685388892, Fisher P 0, BH FDR 0.
- Human RT-stop: `Candidate-000001`, `URS000000A142_9606` (snRNA); site-level
  evidence is retained in `evidence.tsv` rather than candidate count columns.
- WGA Cell24: `Candidate-000001`, `URS000062D1CA_10090` (snoRNA); the sequence
  candidate table does not store a single read-level count column.
- General PE abundance: `Candidate-003164`, `URS000073C540_10090`
  (`MSUR1`, rRNA), fractional count 530,527.1461922373, no fold/P/FDR
  because the abundance-only comparison set is empty.

## Boundary

This stage proves public re-reading, filtering, category summaries, report
metadata, distribution availability and exports for the four completed runs.
It does not re-compute their FASTQ, alignment or statistical steps. The
export files and task outputs lived in the temporary scratch tree and are
not permanent assets after cleanup.
