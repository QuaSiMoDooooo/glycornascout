# Parameters and sample roles

Start with the sample design, then choose workflow parameters.
`glycornascout catalog --json` reports each workflow's stable `public_id`
and display name. The CLI `--workflow` option and the YAML `workflow`
field accept either exact value.

## Sample fields

Each row in `samples` is one independent sequencing library. Technical
runs for the same library belong in that row as a list of FASTQ paths.
They do not add independent replicates.

- `sample_id`: unique, path-safe label for the library.
- `condition`: condition expected by the workflow, such as `Input`, `WGA`,
  `input`, or `enriched`. AMOUR, SPCgRNA, and TnORNA can infer it in some
  cases.
- `group`: comparison unit or independent experimental group. Libraries
  in the same group are compared or normalized together when the native
  workflow operates within groups. `cohort` is a legacy alias.
- `replicate`: biological library label within a group and condition. If
  omitted, the runtime assigns one.
- `fastq1` / `fastq2`: single-end reads or R1/R2 paths. For paired-end
  libraries, keep R1 and R2 lists in matching technical-run order.
- `template_role`: optional when the workflow can infer the role; otherwise
  use the role or `assay` required by that workflow. The tables below list
  the published example roles, not a required sample count for new studies.

See [Input schema](input-schema.md) for all fields and the
[workflow selection guide](workflows/index.md) for each workflow's design.
General Pipeline uses the RNA-level configuration described on the
[General Pipeline](workflows/general-pipeline.md) page.

## Minimal example

This verified two-library WGA configuration shows how the fields relate.
Replace the paths and use the parameters and sample design of your selected
workflow.

```yaml
schema_version: 1
workflow: WGA glycoRNA profiling
species: mouse
reference:
  mode: custom
  bundle: references/mouse-wga/public-reference.zip
samples:
  - sample_id: pMN_Input
    condition: Input
    group: pMN
    replicate: "1"
    fastq1: /data/SRR27034834.fastq.gz
  - sample_id: pMN_WGA
    condition: WGA
    group: pMN
    replicate: "1"
    fastq1: /data/SRR27034830.fastq.gz
parameters:
  counts_per_library: 30
  fdr: 0.05
  rpm_fold: 4
output_dir: results/pmn-wga
threads: 8
execute: true
```

## Workflow tables

The tables below list the published example roles and the accepted
parameter values for each literature workflow. The role names come from
the source studies and are examples, not a universal sample count.
General Pipeline parameters and sample modes are documented on its
workflow page.

## GlycoRNA RT-stop mapping

- Route: `site`
- Example species: `human`

<a id="sample-roles"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `SRR10075164` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075165` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075166` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075167` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075168` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075169` | `Input` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075170` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |
| `SRR10075171` | `Enriched` | GlycoRNA-RT-stop-mapping | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `log2fc_strict_threshold` | number | `1` | [0.0, 20.0] | results | Sets the minimum log₂ enrichment for candidate RT-stop sites. |
| `mapq` | choice | `30` | `30`, `42` | mapping | Sets the minimum mapping quality for reads used to count RT-stops. |
| `pseudocount` | number | `0.001` | [1e-06, 100.0] | statistics | Add this RPM pseudocount to numerator and denominator before log2 fold calculation. |
| `quality_percent` | integer | `80` | [1.0, 100.0] | quality | Percentage of bases that must pass the Phred threshold. |
| `quality_phred` | integer | `25` | [0.0, 40.0] | quality | FASTX base quality threshold before sequence collapsing. |

## Surface-FISHseq

- Route: `rna`
- Example species: `human`

<a id="sample-roles_1"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `PP_1_9799` | `Test` | Surface-FISHseq | paired-end |
| `PN_C2_9799` | `Control` | Surface-FISHseq | paired-end |
| `PN_C1_9799` | `Control` | Surface-FISHseq | paired-end |
| `PN_1_9799` | `Control` | Surface-FISHseq | paired-end |
| `MT_3_730` | `Control` | Surface-FISHseq | paired-end |
| `MT_2_575` | `Control` | Surface-FISHseq | paired-end |
| `MT_1_561` | `Control` | Surface-FISHseq | paired-end |
| `MP_3_730` | `Test` | Surface-FISHseq | paired-end |
| `MP_2_575` | `Test` | Surface-FISHseq | paired-end |
| `MP_1_561` | `Test` | Surface-FISHseq | paired-end |
| `FN_1_561` | `Control` | Surface-FISHseq | paired-end |
| `FP_1_575` | `Test` | Surface-FISHseq | paired-end |
| `FN_2_561` | `Control` | Surface-FISHseq | paired-end |
| `FP_2_575` | `Test` | Surface-FISHseq | paired-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `pbmc_alpha` | number | `0.15` | [1e-06, 1.0] | statistics | Sets the FDR cutoff used for DESeq2 independent filtering and candidate selection. |
| `pbmc_log2fc` | number | `1` | [0.0, 20.0] | results | Sets the minimum log₂ fold change for Test vs Control candidates. |
| `trim_window_quality` | integer | `15` | [0.0, 40.0] | quality | Mean Phred cutoff in a four-base Trimmomatic window. |

## MERR HRP-seq

- Route: `rna`
- Example species: `human`

<a id="sample-roles_2"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `SRR23851082` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851083` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851085` | `label_input` | MERR-HRP-seq | paired-end |
| `SRR23851073` | `label_input` | MERR-HRP-seq | paired-end |
| `SRR23851074` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851075` | `label_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851077` | `control_enriched` | MERR-HRP-seq | paired-end |
| `SRR23851078` | `control_enriched` | MERR-HRP-seq | paired-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | Maximum adapter error fraction on paired reads. |
| `adapter_overlap` | integer | `3` | [1.0, 30.0] | quality | Minimum cutadapt overlap for paired reads. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Sets the FDR cutoff for the total-RNA comparison. |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | Sets the raw P-value cutoff for the small-RNA comparison. |
| `small_log2fc` | number | `2` | [1e-06, 20.0] | results | Sets the log₂ fold change threshold for the small-RNA comparison. |
| `total_log2fc` | number | `4` | [1e-06, 20.0] | results | Sets the log₂ fold change threshold for the total-RNA comparison. |

## SPCgRNA (N-glycoRNA)

- Route: `rna`
- Example species: `human`

<a id="sample-roles_3"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `SRR30750802` | `cancerous` | SPCgRNA-N-glycoRNA | single-end |
| `SRR30750801` | `paracancerous` | SPCgRNA-N-glycoRNA | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | Maximum cutadapt adapter error fraction. |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | Minimum cutadapt adapter overlap. |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | Display RNA identities with a positive count above this threshold in at least one sample. |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Minimum retained read length in Trimmomatic and cutadapt. |

## WGA glycoRNA profiling

- Route: `rna`
- Example species: `mouse`

<a id="sample-roles_4"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `pMN_Input` | `Input` | WGA-glycoRNA-profiling | single-end |
| `pMN_WGA` | `WGA` | WGA-glycoRNA-profiling | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `counts_per_library` | integer | `30` | [0.0, 1000000.0] | statistics | Tests sequences with pooled counts above this value times the number of libraries. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Retains candidate RNAs with BH-adjusted P-values below this cutoff. |
| `rpm_fold` | number | `4` | [1.0, 1000.0] | results | Sets the minimum ratio of capture RPM to Input RPM. |
| `seed_length` | integer | `18` | [4.0, 32.0] | mapping | Seed length for ncRNA and genome alignments. |
| `seed_mismatches` | integer | `0` | [0.0, 1.0] | mapping | Allowed mismatches per Bowtie2 seed. |

## GalNAz-ONT glycoRNA profiling

- Route: `rna`
- Example species: `human`

<a id="sample-roles_5"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `SRR29728903` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728911` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728914` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728918` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728917` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728906` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728915` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728919` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728907` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728920` | `IP` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728912` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |
| `SRR29728916` | `negCtrl` | GalNAz-ONT-glycoRNA-profiling | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Sets the FDR cutoff for enriched transcript candidates. |
| `log2fc` | number | `4` | [0.0, 20.0] | results | Sets the minimum log₂ fold change for enriched transcript candidates. |
| `min_count` | number | `1` | [0.0, 1000.0] | statistics | Sets the minimum read count for the filterByExpr sensitivity analysis. |
| `secondary` | integer | `100` | [1.0, 1000.0] | mapping | Maximum secondary transcript alignments in map-ont. |

## rPAL-seq

- Route: `rna`
- Example species: `human`

<a id="sample-roles_6"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `1i` | `Input` | rPAL-seq | single-end |
| `1p` | `IP` | rPAL-seq | single-end |
| `1h` | `Control` | rPAL-seq | single-end |
| `2i` | `Input` | rPAL-seq | single-end |
| `2p` | `IP` | rPAL-seq | single-end |
| `2h` | `Control` | rPAL-seq | single-end |
| `3i` | `Input` | rPAL-seq | single-end |
| `3p` | `IP` | rPAL-seq | single-end |
| `3h` | `Control` | rPAL-seq | single-end |
| `4i` | `Input` | rPAL-seq | single-end |
| `4p` | `IP` | rPAL-seq | single-end |
| `4h` | `Control` | rPAL-seq | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `12` | [1.0, 30.0] | quality | Overlap for the final adapter clipping pass. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Require adjusted significance in IP/Input and corrected IP/Control contrasts. |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | Require IP/Input log2 fold above this threshold in the dual-contrast candidate call. |
| `umi_iterations` | integer | `30` | [1.0, 200.0] | statistics | Maximum iterations in abundance-weighted UMI assignment. |
| `umi_tolerance` | number | `0.001` | [1e-06, 0.1] | statistics | Convergence tolerance for abundance-weighted UMI assignment. |

## TnORNA (Tn-type O-glycoRNA)

- Route: `rna`
- Example species: `human`

<a id="sample-roles_7"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `SRR30750800` | `cancerous` | TnORNA-Tn-type-O-glycoRNA | single-end |
| `SRR30750799` | `paracancerous` | TnORNA-Tn-type-O-glycoRNA | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | Maximum cutadapt adapter error fraction. |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | Minimum cutadapt adapter overlap. |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | Display RNA identities with a positive count above this threshold in at least one sample. |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Minimum retained read length in Trimmomatic and cutadapt. |

## SCOOPS-seq

- Route: `rna`
- Example species: `human`

<a id="sample-roles_8"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `Input_WT_rep1` | `Input_WT` | SCOOPS-seq | paired-end |
| `Input_WT_rep2` | `Input_WT` | SCOOPS-seq | paired-end |
| `Input_KO_rep1` | `Input_KO` | SCOOPS-seq | paired-end |
| `Input_KO_rep2` | `Input_KO` | SCOOPS-seq | paired-end |
| `SCOOPS_WT_rep1` | `SCOOPS_WT` | SCOOPS-seq | paired-end |
| `SCOOPS_WT_rep2` | `SCOOPS_WT` | SCOOPS-seq | paired-end |
| `SCOOPS_KO_rep1` | `SCOOPS_KO` | SCOOPS-seq | paired-end |
| `SCOOPS_KO_rep2` | `SCOOPS_KO` | SCOOPS-seq | paired-end |

For ordinary submissions, omit `template_role` and assign at least one `Input` and one `SCOOPS` sample to the same `group`. The rows above are the frozen historical example roles. All included task libraries contribute to median-of-ratios normalization; each group applies `log2fc` and `replicate_count` only to its own Input and SCOOPS libraries.

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `log2fc` | number | `2` | [0.0, 20.0] | results | Sets the minimum log₂ enrichment of SCOOPS over Input within each group. |
| `replicate_count` | number | `32` | [0.0, 10000.0] | results | Every SCOOPS library in the group must exceed this normalized count. |

## AMOUR

- Route: `rna`
- Example species: `mouse`

<a id="sample-roles_9"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `SRR27407669` | `surface` | AMOUR | single-end |
| `SRR27407668` | `surface` | AMOUR | single-end |
| `SRR27407672` | `surface` | AMOUR | single-end |
| `SRR27407671` | `surface` | AMOUR | single-end |
| `SRR27407675` | `surface` | AMOUR | single-end |
| `SRR27407674` | `surface` | AMOUR | single-end |
| `SRR27407678` | `surface` | AMOUR | single-end |
| `SRR27407677` | `surface` | AMOUR | single-end |
| `SRR27407681` | `surface` | AMOUR | single-end |
| `SRR27407680` | `surface` | AMOUR | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `fragment_mean` | integer | `30` | [1.0, 1000.0] | mapping | Mean fragment length used by single-end Kallisto quantification. |
| `fragment_sd` | integer | `10` | [1.0, 1000.0] | mapping | Fragment length standard deviation for single-end Kallisto. |
| `tpm` | number | `50` | [0.0, 1000000.0] | results | Select transcripts exceeding this TPM in at least one replicate within a cohort. |

## Large-EV glycoRNA profiling

- Route: `rna`
- Example species: `human`

<a id="sample-roles_10"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `input-1` | `input` | Large-EV-glycoRNA-profiling | single-end |
| `input-2` | `input` | Large-EV-glycoRNA-profiling | single-end |
| `enriched-1` | `enriched` | Large-EV-glycoRNA-profiling | single-end |
| `enriched-2` | `enriched` | Large-EV-glycoRNA-profiling | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `8` | [1.0, 30.0] | quality | Minimum overlap for linker or Illumina adapter matching. |
| `log2fc` | number | `2.5` | [0.0, 20.0] | results | Sets the minimum log₂ fold change for enriched RNA calls. |
| `minimum_length` | integer | `15` | [10.0, 100.0] | quality | Minimum read length after library-specific adapter clipping. |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | Sets the raw P-value cutoff for differential abundance calls. |

## VEGF-A165 RNA capture

- Route: `rna`
- Example species: `human`

<a id="sample-roles_11"></a>

### Historical example roles

| Template role | Condition | Public assay ID | Layout |
| --- | --- | --- | --- |
| `input-1` | `input` | VEGF-A165-RNA-capture | single-end |
| `input-2` | `input` | VEGF-A165-RNA-capture | single-end |
| `input-3` | `input` | VEGF-A165-RNA-capture | single-end |
| `control-1` | `control` | VEGF-A165-RNA-capture | single-end |
| `control-2` | `control` | VEGF-A165-RNA-capture | single-end |
| `control-3` | `control` | VEGF-A165-RNA-capture | single-end |
| `vegf-1` | `vegf` | VEGF-A165-RNA-capture | single-end |
| `vegf-2` | `vegf` | VEGF-A165-RNA-capture | single-end |
| `vegf-3` | `vegf` | VEGF-A165-RNA-capture | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `5` | [1.0, 30.0] | quality | Overlap for the final adapter clipping pass. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Require adjusted significance in IP/Input and corrected IP/Control contrasts. |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | Require IP/Input log2 fold above this threshold in the dual-contrast candidate call. |
