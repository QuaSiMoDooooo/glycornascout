# Auto-build and non-core species end-to-end evaluation design

## Scope

The evaluation verifies the third-party path from an installed wheel and a
normal `identify` request through species resolution, official source
acquisition, reference compilation and binding, FASTQ analysis, annotation,
result reopening and export. The formal Web application, MongoDB, production
references and original FASTQ files are read-only inputs.

The package worktree is
`/mnt/raid/wutian/project/GlycoRNA_webserver/tmp/glycornascout-web-sync-stage2-20261217`
on branch `codex/glycornascout-web-sync-stage2-20261217`. Stage one starts from
commit `d4e6c7ddfbbf1f8be357793f936eecac750fddc0`.

All generated large files are placed under
`/mnt/tank/wutian/project/glycornascout-autobuild-e2e-20261222T1112+0800`.
The project accesses it through the ignored
`test/auto-build-end-to-end/scratch` symbolic link. The dedicated scratch is
reserved for this evaluation and will be removed after consolidation.

## Frozen scenarios

| Scenario | Species and workflow | Input | Reference route | Acceptance |
| --- | --- | --- | --- | --- |
| Human | `Homo sapiens`; GlycoRNA RT-stop mapping | GSE136967 H9: `SRR10075168`, `SRR10075169` Input and `SRR10075170`, `SRR10075171` Enriched | Online core source auto-build into an empty output and source cache | A normal `identify` task resolves sources, builds and consumes the human reference, completes four-run quantification, site candidates and annotation; the retained RT-stop contract keeps the 19-repeat, 393 nt spacer and mature tRNA post-CCA rules. The prior H9 11,927 site-candidate total is an exact comparison only if input, reference and executor contracts match. |
| Dog | `Canis lupus familiaris`; General Pipeline abundance detection | `SRR3659971`, single-end liver small-RNA library | Official Ensembl release 116 sources planned and compiled by the package | Non-core species resolves, reference is built from the same assembly/release and produces usable quantifications, candidates and annotations. |
| Chicken | `Gallus gallus`; General Pipeline abundance detection | `SRR10868942`, single-end small-RNA library | Official Ensembl release 116 sources planned and compiled by the package | Same General path as dog; independently verifies bird species and annotation joins. A small AMOUR/SCOOPS technical check verifies the shared `rna_coordinates.tsv` role. |
| Bat | `Eptesicus fuscus`; MERR HRP-seq | Real paired-end `SRR36489423` technical subset | NCBI RefSeq `GCF_027574615.1` genome and GTF supplied after the automatic missing-source response | The automatic entry fails before indexing with an actionable template. Filling that template from the same RefSeq assembly and submitting it binds, indexes and runs a small real MERR execution. |

Human experiment-to-run relationships are kept explicit:
`SRR10075168` and `SRR10075169` belong to experiment `SRX6808580`;
`SRR10075170` and `SRR10075171` belong to `SRX6808581`. Both groups retain
the technical-run identifiers from GSE136967 rather than relabeling runs as
independent biological replicates.

Dog and chicken runs are General Pipeline abundance engineering evaluations.
Their biological interpretation remains the source experiment's small-RNA
abundance profile; zero candidates, if any, are reported as an outcome after
checking library/reference/parameter compatibility.

## Reference source identities

### Human core RT-stop

The package's frozen source contract resolves the registered official sources
for human. The build receipt, downloaded origin records and compiled method
resources are retained. Prepared references and prior evaluation results are
used only for comparison, not as inputs to this cold-start task.

### Dog and chicken Ensembl

Ensembl REST reports:

- dog: slug `canis_lupus_familiaris`, assembly `ROS_Cfam_1.0`,
  accession `GCA_014441545.1`, release `116`;
- chicken: slug `gallus_gallus`, assembly
  `bGalGal1.mat.broiler.GRCg7b`, accession `GCA_016699485.1`,
  release `116`.

Each General reference is built from the complete same-release Ensembl
`dna.toplevel`, GTF, `cdna.all` and `ncrna` files. This defines an independent
Ensembl transcript-library inclusion rule; it is not presented as the core
rPAL RNAcentral/miRBase source selection.

### Bat RefSeq

Ensembl REST returns HTTP 400 for `eptesicus_fuscus`. NCBI RefSeq is used as
the official manual recovery source:

- assembly `DD_ASM_mEF_20220401`, accession `GCF_027574615.1`;
- annotation release `GCF_027574615.1-RS_2023_03`;
- genome FASTA:
  `GCF_027574615.1_DD_ASM_mEF_20220401_genomic.fna.gz`;
- GTF:
  `GCF_027574615.1_DD_ASM_mEF_20220401_genomic.gtf.gz`.

The technical FASTQ subset comes from `SRR36489423`, a paired-end
`Eptesicus fuscus` RNA-Seq run in `PRJNA1390181` (`SRX31510915`). The subset
is used to prove the MERR execution chain and is not a biological MERR
conclusion for the animal.

## Data probe summary

All source HEAD requests returned HTTP 200 on 2026-12-22. Full URLs, byte
sizes and probe timestamps are in
`../main/01-baseline/data/source-probes.json`.

| Source object | Compressed bytes |
| --- | ---: |
| Dog Ensembl genome | 726,351,326 |
| Dog Ensembl GTF | 16,823,418 |
| Dog Ensembl cDNA | 27,695,406 |
| Dog Ensembl ncRNA | 6,276,102 |
| Chicken Ensembl genome | 318,286,756 |
| Chicken Ensembl GTF | 18,494,869 |
| Chicken Ensembl cDNA | 32,069,590 |
| Chicken Ensembl ncRNA | 17,413,708 |
| Bat RefSeq genome | 636,397,032 |
| Bat RefSeq GTF | 11,769,307 |
| Dog FASTQ `SRR3659971` | 80,129,272 |
| Chicken FASTQ `SRR10868942` | 26,465,866 |
| Bat R1 `SRR36489423_1.fastq.gz` | 555,720,353 |
| Bat R2 `SRR36489423_2.fastq.gz` | 589,950,191 |

Metadata recorded from ENA:

| Run | Taxon | Layout | Reads | Compressed bytes | MD5 |
| --- | ---: | --- | ---: | ---: | --- |
| `SRR3659971` | 9615 | SINGLE | 2,917,037 | 80,129,272 | `6ba0ad07d55fa63c36afcb36288bcbaf` |
| `SRR10868942` | 9031 | SINGLE | 1,396,171 | 26,465,866 | `4d9fc2b647669ecc0b58e63f21cc9484` |
| `SRR36489423` R1 | 29078 | PAIRED | 13,059,027 pairs | 555,720,353 | `6f99db941a6b445597adb876a3808086` |
| `SRR36489423` R2 | 29078 | PAIRED | 13,059,027 pairs | 589,950,191 | `897de47d013087e21a537707a55db2c5` |

Local H9 FASTQ bytes:

- `SRR10075168.fastq.gz`: 1,348,229,826;
- `SRR10075169.fastq.gz`: 877,664,821;
- `SRR10075170.fastq.gz`: 3,431,046,998;
- `SRR10075171.fastq.gz`: 4,401,757,390.

## Resource budget

The tank scratch starts with 38,902,662,430,720 bytes available. The evaluation
runs scenarios serially with at most eight requested analysis threads.
Initial memory allowance is 32 GiB per complete task, raised only with a
recorded reason. The scratch budget is 1 TiB and the estimated use is below
150 GiB.

| Scenario | Download estimate | Generated/reference estimate | Time estimate |
| --- | ---: | ---: | ---: |
| Human cold auto-build and H9 | 10-20 GiB | 20-40 GiB | 1-4 h |
| Dog build and run | 1-2 GiB | 5-15 GiB | 15-60 min |
| Chicken build and run | 1-2 GiB | 5-15 GiB | 15-60 min |
| Bat recovery and technical subset | 2-3 GiB | 5-15 GiB | 15-60 min |

These are planning budgets, not measured limits. Actual time, CPU, peak RSS,
disk and downloaded sizes are recorded per stage.

## Acceptance and evidence rules

Each execution uses a fresh isolated environment installed from the final
candidate wheel, outside the source tree, with `PYTHONPATH` unset. The active
Python import path, wheel SHA-256 and native tool versions are recorded.

Large raw files and generated outputs remain under scratch and are not
committed. Each scenario retains its public configuration, exact command,
source/assembly/release identity, process exit status, resource receipt,
candidate/annotation summary and limitations.

Scientific and engineering evidence are separated: complete real libraries
for dog, chicken and human H9; a real technical read subset for bat; and small
synthetic inputs only for focused missing-source or shared-coordinate tests.
