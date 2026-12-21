# Stage 08: Motif downstream analysis from completed human RT-stop output

## Input and command

This stage consumes the committed scenario C site result; it does not rerun
FASTQ preprocessing or RT-stop quantification. The cohort is `H9`, the mode
is `site`, the window is 51 nt (25 nt flanks around an anchored site), and up
to 500 positive and 500 control sites are sampled with the package seed.

```bash
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/cache/xdg"
export GLYCORNASCOUT_HOME="$SCRATCH/runtime"
export GLYCORNASCOUT_TOOL_PREFIX="$SCRATCH/tools"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
cd /tmp
/usr/bin/time -v \
  -o "$SCRATCH/logs/cell21-rtstop-motif-h9-retry-1-time.txt" \
  "$SCRATCH/venv/bin/glycornascout" tool \
  --site-result "$SCRATCH/scenarios/cell21-rtstop/full" \
  --group H9 \
  --motif \
  --motif-mode site \
  --flank 25 \
  --max-per-label 500 \
  --out "$SCRATCH/scenarios/cell21-rtstop-motif-h9/full-retry-1"
```

## Initial failure and root-cause fix

- First attempt: exit `1`, wall `0:18.47`, maximum RSS `122,428 KiB`, with
  `Error: Task reference FASTA lacks 16 requested record(s):
  URS000000A142_9606, URS00000F9D45_9606, URS0000103047_9606,
  URS000032B6B6_9606, URS000035C796_9606`.
- This was not an environment or external-tool gap. Runtime/tool checks
  passed and the tool was not started because package evidence preparation
  failed.
- The Cell21 human repeat FASTA stores one concatenated `Repeat_regions`
  container, while site evidence refers to member RNA IDs. The packaged
  `repeat_segments.tsv` sidecar maps those members to container intervals and
  records source-sequence SHA-256 values. Commit `4c2d99e` resolves member
  windows through this sidecar, validates segment identity, and preserves the
  0-based native reference coordinate contract.
- The fix was installed from the rebuilt `4c2d99e` wheel and one retry was
  run. The failed output directory contains only `.plan` metadata; no windows
  were produced before the fix.

## Successful retry receipt

- Exit `0`; wall `1:06.13`, CPU `122%`, maximum RSS `126,832 KiB`.
- Wheel: commit `4c2d99e`, SHA-256
  `2fbcd299bc94dab2f9301463709b73c36afef435e8b2239c9eaa7c7277b03c08`.
- Source sites in the selected H9 cohort: `33,065`; prepared positive/control
  windows: `500/500`; all window centers are 1-based position `26`.
- Prepared window branches: `genome=545`, `repeat=310`, `trna=145`.
  There are 17 distinct repeat reference IDs in the prepared table, including
  the `Repeat_regions` container and member IDs.
- Motif input summary: 1,000 sequences and 1,000 sites, 0 padded windows,
  89 ambiguous windows omitted from motif analysis, and 431 positive / 469
  control windows analyzed. These are input-processing counts, not a claim of
  biological significance for any motif.
- Tool output summary: AME 0 motifs, FIMO 599 motifs, STREME 4 motifs;
  `hit_total=5403`. AME returning no motifs is a valid native result, not an
  execution failure.
- `sequences.fasta` SHA-256
  `0e8c1c155296ec87279d653e36f2628e3a2b5a05bd7cd563d34db57c66a14eb8`;
  `sites.tsv` SHA-256
  `e348b0c83817b06fc1b61d0a37369f74d5b017b17ff46b866372e99137c6a8a5`;
  `result.json` SHA-256
  `e2094e7e68452a1c552e1bd62067665c31ad38d1417c7cfeacc879b789ce52a2`.
- The machine-readable input summary is preserved as
  `site-motif-summary.json`. The compact result receipt is
  `motif-result-summary.json`; the full per-hit `result.json` and sequence
  files were temporary outputs in scratch and are removed with the scratch
  tree after consolidation.
