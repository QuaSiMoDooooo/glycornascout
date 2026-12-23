# Independent server end-to-end test: standalone rPAL-seq v4 full run

- Date: 2026-12-23 (Asia/Shanghai)
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Package HEAD: `b6bacf7c231cb6a0b156f637013f631b531f0bf4`
- Active packaging fix commit: `311dd8e` (`fix(rpal): bundle cpup native tool for standalone workflows`)
- Installed wheel: `install/dist-wheel-311dd8e/glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl`
  (SHA-256 `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)

## Context

The first installed-wheel C3 rPAL attempt stopped before analysis because `cpup` was
not shipped in the standalone wheel. Commit `311dd8e` packaged the verified Linux
x86-64 `cpup` binary with source, Makefile and MIT notice, registered it in the
native-tool manifest and runtime materialization, and added distribution validation.
The first rerun (`runs/c3-rpal/full-311dd8e`) materialized `cpup`, passed its probe and
quantified all six samples, but stopped in `rpal-enrichment.R` because the fixture only
contained two rRNA features, leaving zero non-rRNA targets for DESeq2. That fixture
design limitation and its logs were retained; it is not a remaining package defect.

## Fixture contract failures retained (not package defects)

- `runs/c3-rpal/full-nonrrna-v2-20261223`: `transcript_family.csv` used
  `transcript_id,family` and lacked the required `biotype` column.
- `runs/c3-rpal/full-nonrrna-v3-20261223`: `rna_coordinates.tsv` lacked the complete
  typed sidecar columns (`rna_name`, `sequence_length`, gene fields).

Both directories and their logs remain unchanged as retained failure evidence.

## v4 fixture

`fixtures/c-stage/rpal-nonrrna-v4` defines assembly `synthetic-rpal-nonrrna-v4` with
two rRNA normalization targets (`TX1`, `TX2`) and twelve non-rRNA lncRNA targets
(`TX3`-`TX14`), all 80 nt. `transcript_family.csv` uses the required
`transcript_id,biotype,family` columns. `rna_coordinates.tsv` uses the complete
22-column typed rPAL sidecar schema. Six samples cover Input x2, IP x2 and Control x2
with explicit 12 nt UMIs.

- Source ZIP SHA-256: `ac733e2207c2b5f36408d936403e27d6199337e55dba8365388571549c255656`
- Config SHA-256: `98d16f06e361f792caf984cd3a655852c20e88155e4e08f6e477973742da968d`

## Single installed-wheel run

Command:

```bash
GLYCORNASCOUT_TOOL_PREFIX=/home/data/t120455/tmp/glycornascout-test/tools \
XDG_CACHE_HOME=/home/data/t120455/tmp/glycornascout-test/cache/xdg \
TMPDIR=/home/data/t120455/tmp/glycornascout-test/tmp \
/home/data/t120455/tmp/glycornascout-test/install/runtime-venv-311dd8e/bin/glycornascout identify \
  --config /home/data/t120455/tmp/glycornascout-test/fixtures/c-stage/rpal-nonrrna-v4/rpal-nonrrna-v4.yml
```

- Output: `runs/c3-rpal/full-nonrrna-v4-20261223`
- Exit code: 0
- Wall time: 0:26.34 (user 79.95 s, sys 9.45 s)
- CPU: 339%
- Maximum RSS: 726,004 KiB
- Threads: 4

## Results

- `glycornascout-run.json`: `status=committed`, `workflow=rPAL-seq`, `species=human`, `route=rna`.
- Candidates: 9, all lncRNA: `TX10`, `TX11`, `TX12`, `TX13`, `TX14`, `TX3`, `TX4`,
  `TX6`, `TX8`.
- Annotation quality: 9 total, 0 multiple primary IDs, 9 with genomic location,
  0 with RNA-reference-only location, 0 without location, 0 alternate names.
- Example annotation `TX10`: `Synthetic_lncRNA_08`, `chr1:900-980(+)`, gene `SYN_TX10`.
- Category distribution: lncRNA = 9; selected total = 2,345.
- Per-sample native/selected totals: `syn_input_1` 308/264, `syn_input_2` 307/239,
  `syn_ip_1` 924/798, `syn_ip_2` 875/765, `syn_control_1` 169/121,
  `syn_control_2` 182/158.
- Public artifacts: `analysis/public/candidates.tsv`, `evidence.tsv`,
  `candidate-annotations.json`, `rna-distribution.json`, `samples.tsv`,
  `alignment.tsv`, `result-sections.json`, `report.html`.
- `result-source-contract.json`: 9 category mappings from `Transcript` to `lncRNA`;
  9/9 coordinate labels matched; 14 source rows, identities, official names and gene IDs.

## Receipts

- Machine-readable server receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-c3-rpal-nonrrna-v4.json`
  (copied here as `audit-receipts/independent-server-e2e-rpal-v4-20261223.json`).
- Resource log: `/home/data/t120455/tmp/glycornascout-test/logs/resource-usage.tsv`.
- Earlier cpup receipt remains `audit-receipts/independent-server-e2e-rpal-cpup-20261223.md`
  and is not overwritten.

This checkpoint changed no package source code; it adds receipts and the PROCESS record
only. No official reference, original FASTQ, formal Web service, database, remote branch,
tag, GitHub Release, package registry, or Pages deployment was modified. No push occurred.