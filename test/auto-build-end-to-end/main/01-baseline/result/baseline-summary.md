# Stage 1 baseline summary

## Frozen identities and availability

The evaluation starts at package commit
`d4e6c7ddfbbf1f8be357793f936eecac750fddc0` on a clean worktree. The dedicated
scratch tree was created under
`/mnt/tank/wutian/project/glycornascout-autobuild-e2e-20261222T1112+0800`
(logical alias under `/mnt/raid/wutian/mytank/project/`) with the ignored
project mapping `test/auto-build-end-to-end/scratch`.

All twelve frozen Ensembl, NCBI RefSeq and ENA payload URLs returned HTTP 200
on 2026-12-22. Sizes and timestamps are recorded in
`../data/source-probes.json`. ENA metadata fixes the three new run identities:

- dog `SRR3659971`: taxid 9615, single-end RNA-Seq, 2,917,037 reads;
- chicken `SRR10868942`: taxid 9031, single-end miRNA-Seq, 1,396,171 reads;
- bat `SRR36489423`: taxid 29078, paired-end RNA-Seq, 13,059,027 read pairs.

Ensembl REST reports release 116 with dog assembly `ROS_Cfam_1.0`
(`GCA_014441545.1`) and chicken assembly `bGalGal1.mat.broiler.GRCg7b`
(`GCA_016699485.1`). The Ensembl query for bat returns HTTP 400. NCBI RefSeq
`GCF_027574615.1` supplies the same-assembly `DD_ASM_mEF_20220401` genome and
GTF used for manual recovery.

## Implementation audit findings

The baseline wheel exposes these concrete non-core Auto-build gaps to resolve
in stage 2:

1. `AnalysisConfig._workflow_contract` rejects every non-core General species
   before reference planning, while prepared-only species limits belong only
   to prepared references.
2. The bundled General planner and reference resolver validate all species
   against the seven core names. Custom selections therefore cannot carry a
   provider-built species/assembly identity into validation, configuration or
   results.
3. `EnsemblOnlyBuilder` excludes `General Pipeline`; its AMOUR/SCOOPS build
   omits `rna_coordinates.tsv` although the native compiler emits it.
4. General runtime receipts and native configurations overwrite the reference
   snapshot/revision with rPAL core constants, and the engine indexes a
   core-only species-label table.
5. Error categories in normal reference planning do not yet consistently
   distinguish species-resolution failure, missing provider roles, upstream
   availability and assembly/annotation conflicts.

These are implementation gaps, not limitations of external services. The four
data scenarios all have accessible inputs and a valid reference route.

## Budget and acceptance

Scenarios run serially with eight requested threads and an initial 32 GiB
memory allowance. The working scratch has 38.9 TiB available on tank; budget
ceiling is 1 TiB and expected use is below 150 GiB. Estimates are planning
values; actual elapsed time, CPU, peak RSS, storage and download sizes will be
recorded from execution receipts.

Stage 1 is ready for the minimal implementation and focused validation in
stage 2.
