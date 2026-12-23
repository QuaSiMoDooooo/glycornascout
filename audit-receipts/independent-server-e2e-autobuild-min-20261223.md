# Independent server end-to-end test: minimal Auto-build checks

- Date: 2026-12-23 (Asia/Shanghai)
- Server: `biotree_tang_12`
- Test root: `/home/data/t120455/tmp/glycornascout-test`
- Package worktree: `/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
- Package HEAD: `b6bacf7c231cb6a0b156f637013f631b531f0bf4`
- Installed venv: `install/runtime-venv-311dd8e` (wheel SHA-256
  `42910cf7999183dd43132f321cfeba3354ed821e64ed193695edd4361d10e43d`)

No official human/mouse source cache exists in this independent test root, and no
reference download was performed. The checks below are local planning, offline build
and identify-smoke checks; full Human cold-start and dog/chicken/bat Auto-build evidence
remains the package-repository receipts
(`test/auto-build-end-to-end/main/03-end-to-end-execution/result/stage3-summary.md`).

## E1. Human RT-stop reference plan contract dry-run

```bash
glycornascout reference \
  --workflow "GlycoRNA RT-stop mapping" \
  --species human \
  --out /home/data/t120455/tmp/glycornascout-test/runs/e-autobuild-boundary/human-plan-contract-20261223 \
  --spec /home/data/t120455/tmp/glycornascout-test/references/templates/rtstop-human.yml \
  --dry-run
```

- Exit 0, 0:00.33, 100% CPU, 45,152 KiB maximum RSS.
- Wrote only `plan/config.json` and `plan/effective.json`; no network or reference build.

## E2. General Pipeline offline prepared-role reference build

- Spec: `runs/e-autobuild-boundary/general-offline-prepared-role.yml`
  (SHA-256 `4e80f173163b65e81ca1ec27ceaeb674ddc687186e8f890da27baba2d7a612a4`),
  `provider: prepared-role` with five local role sources from the existing synthetic
  General fixture; `--build --offline`.
- Output: `runs/e-autobuild-boundary/general-offline-build`
- Exit 0, 0:00.48, 99% CPU, 49,212 KiB maximum RSS, `allow_network: false`.
- Reference ZIP: `General Pipeline-custom-reference.zip`, 3,510 B, SHA-256
  `876d950b3406da0c8fc4f46368a9fcb32f0d4aaae0b9c69d78fb2eccce152d15`.
- Members: `web-reference.json`, `reference/transcripts.fa`,
  `reference/transcript_family.tsv`, `reference/rna_metadata.tsv`,
  `reference/rna_coordinates.tsv`, `reference/rna_catalog.tsv`.
- Manifest: `workflow_id=General Pipeline`, `pipeline_id=general`,
  `provider=prepared-role`, `assembly=GRCm39`, `source_species=mouse`,
  `species=custom`, `scientific_name=Mus musculus`, `contract_version=3`.
- `zipfile.ZipFile.testzip()` returned `None`; `reference-build.json` and
  `source-download.json` written.

## E3. General Pipeline identify smoke from the offline-built reference

The generated `General Pipeline-custom-reference.zip` was consumed as a custom bundle
by `runs/e-autobuild-boundary/general-offline-build/identify.yml`
(SHA-256 `aecf58f2da51609d1d9512ec95f333d4885e3d5668d9fe7f15f33d991d837ed89`).

- Output: `runs/e-autobuild-boundary/general-offline-build/identify-smoke`
- Exit 0, 0:03.16, 532% CPU, 155,944 KiB maximum RSS, `threads: 4`.
- `status=committed`, `workflow=General Pipeline`, `species=mouse`, 1 candidate `TX1`
  (`Synthetic_TX1`, lncRNA) annotated `chr1:1200-1280(+)` on GRCm39.
- Annotation quality: 1 total, 1 with genomic location, 0 without location.
- Public outputs include `glycornascout-run.json`, `reference-build.json`,
  `analysis/public/candidates.tsv`, `evidence.tsv`, `candidate-annotations.json`,
  `rna-distribution.json`, `report.html`.

## E4. Big brown bat missing-source boundary

`runs/e-autobuild-boundary/bat-reference-dry-run` retains a planning-only result
(`execute: false`). No source resolution was attempted on this server. The
package-repository bat missing-source and RefSeq manual-recovery receipts remain the
separate evidence for that path.

## Receipts

- Machine-readable server receipt:
  `/home/data/t120455/tmp/glycornascout-test/receipts/scenario-e-autobuild-min.json`
  (copied here as `audit-receipts/independent-server-e2e-autobuild-min-20261223.json`).
- No formal Web, database, reference asset, original FASTQ, remote branch, tag, GitHub
  Release, package registry, or Pages deployment was modified. No push occurred.