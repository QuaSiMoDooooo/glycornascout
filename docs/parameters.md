# Parameters and sample roles

This reference is generated from the frozen unified Web registry.

- Reference snapshot: `unified-2026-11-07-v1`
- Registered workflows: 12
- Species per prepared workflow: seven

Regenerate with:

```bash
python scripts/render-contract-docs.py
```

## 21-Cell-GSE136967

- Workflow ID: `cell21`
- Route: `site`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `SRR10075164` | `Input` | glycorna-rtstop | single-end |
| `SRR10075165` | `Input` | glycorna-rtstop | single-end |
| `SRR10075166` | `Enriched` | glycorna-rtstop | single-end |
| `SRR10075167` | `Enriched` | glycorna-rtstop | single-end |
| `SRR10075168` | `Input` | glycorna-rtstop | single-end |
| `SRR10075169` | `Input` | glycorna-rtstop | single-end |
| `SRR10075170` | `Enriched` | glycorna-rtstop | single-end |
| `SRR10075171` | `Enriched` | glycorna-rtstop | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `log2fc_strict_threshold` | number | `1` | [0.0, 20.0] | results | Select repeat, tRNA and genome source sites with log2 fold strictly above this threshold. |
| `mapq` | choice | `30` | `30`, `42` | results | Select the MAPQ 30 or MAPQ 42 signal computed by the native cascade, in all three RT-stop branches. |
| `pseudocount` | number | `0.001` | [1e-06, 100.0] | statistics | Add this RPM pseudocount to numerator and denominator before log2 fold calculation. |
| `quality_percent` | integer | `80` | [1.0, 100.0] | quality | Percentage of bases that must pass the Phred threshold. |
| `quality_phred` | integer | `25` | [0.0, 40.0] | quality | FASTX base quality threshold before sequence collapsing. |

## 20 GB Surface-seq

- Workflow ID: `surface`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `PP_1_9799` | `Test` | surface-fishseq | paired-end |
| `PN_C2_9799` | `Control` | surface-fishseq | paired-end |
| `PN_C1_9799` | `Control` | surface-fishseq | paired-end |
| `PN_1_9799` | `Control` | surface-fishseq | paired-end |
| `MT_3_730` | `Control` | surface-fishseq | paired-end |
| `MT_2_575` | `Control` | surface-fishseq | paired-end |
| `MT_1_561` | `Control` | surface-fishseq | paired-end |
| `MP_3_730` | `Test` | surface-fishseq | paired-end |
| `MP_2_575` | `Test` | surface-fishseq | paired-end |
| `MP_1_561` | `Test` | surface-fishseq | paired-end |
| `FN_1_561` | `Control` | surface-fishseq | paired-end |
| `FP_1_575` | `Test` | surface-fishseq | paired-end |
| `FN_2_561` | `Control` | surface-fishseq | paired-end |
| `FP_2_575` | `Test` | surface-fishseq | paired-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `el4_alpha` | number | `0.05` | [1e-06, 1.0] | results | DESeq2 alpha for the corresponding assay contrast and independent filtering. |
| `el4_log2fc` | number | `1` | [0.0, 20.0] | results | Minimum positive log2 fold for the corresponding DESeq2 assay contrast. |
| `pbmc_alpha` | number | `0.15` | [1e-06, 1.0] | results | DESeq2 alpha for the corresponding assay contrast and independent filtering. |
| `pbmc_log2fc` | number | `1` | [0.0, 20.0] | results | Minimum positive log2 fold for the corresponding DESeq2 assay contrast. |
| `trim_window_quality` | integer | `15` | [0.0, 40.0] | quality | Mean Phred cutoff in a four-base Trimmomatic window. |

## 23-AcsBiochem-MERR-HRP-seq

- Workflow ID: `merr`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `SRR23851082` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851083` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851085` | `label_input` | merr-hrp | paired-end |
| `SRR23851073` | `label_input` | merr-hrp | paired-end |
| `SRR23851074` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851075` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851077` | `control_enriched` | merr-hrp | paired-end |
| `SRR23851078` | `control_enriched` | merr-hrp | paired-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | Maximum adapter error fraction on paired reads. |
| `adapter_overlap` | integer | `3` | [1.0, 30.0] | quality | Minimum cutadapt overlap for paired reads. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Apply the source-defined small-RNA or total-RNA diagnostic contrast threshold. |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | Apply the source-defined small-RNA or total-RNA diagnostic contrast threshold. |
| `small_log2fc` | number | `2` | [1e-06, 20.0] | results | Apply the source-defined small-RNA or total-RNA diagnostic contrast threshold. |
| `total_log2fc` | number | `4` | [1e-06, 20.0] | results | Apply the source-defined small-RNA or total-RNA diagnostic contrast threshold. |

## 23-AnalChem-N-glycosylated-SPCgRNA

- Workflow ID: `spcgrna`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `SRR30750802` | `cancerous` | spcgrna | single-end |
| `SRR30750801` | `paracancerous` | spcgrna | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | Maximum cutadapt adapter error fraction. |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | Minimum cutadapt adapter overlap. |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | Display RNA identities with a positive count above this threshold in at least one sample. |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Minimum retained read length in Trimmomatic and cutadapt. |

## 24-Cell-rerun-GSE224128

- Workflow ID: `cell24`
- Route: `rna`
- Example species: `mouse`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `pMN_Input` | `Input` | cell24-small | single-end |
| `pMN_WGA` | `WGA` | cell24-small | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `counts_per_library` | integer | `30` | [0.0, 1000000.0] | results | Retain sequences with total counts strictly greater than this value times the actual number of independent libraries supplied for the same species. Two libraries use >60 by default; technical runs and mates do not add libraries. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Select glycoRNA enrichment candidates using the right-tail Fisher test; BH covers every retained sequence within each matched capture/Input comparison. |
| `rpm_fold` | number | `4` | [1.0, 1000.0] | results | Require capture/Input RPM fold at least this value, including zero-Input sequences that pass the Fisher/BH cutoff. |
| `seed_length` | integer | `18` | [4.0, 32.0] | mapping | Seed length for ncRNA and genome alignments. |
| `seed_mismatches` | integer | `0` | [0.0, 1.0] | mapping | Allowed mismatches per Bowtie2 seed. |

## 25-NCB-GalNAz-seq-exosome-ONT

- Workflow ID: `ont`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `SRR29728903` | `IP` | ont | single-end |
| `SRR29728911` | `negCtrl` | ont | single-end |
| `SRR29728914` | `IP` | ont | single-end |
| `SRR29728918` | `IP` | ont | single-end |
| `SRR29728917` | `negCtrl` | ont | single-end |
| `SRR29728906` | `negCtrl` | ont | single-end |
| `SRR29728915` | `IP` | ont | single-end |
| `SRR29728919` | `IP` | ont | single-end |
| `SRR29728907` | `negCtrl` | ont | single-end |
| `SRR29728920` | `IP` | ont | single-end |
| `SRR29728912` | `negCtrl` | ont | single-end |
| `SRR29728916` | `negCtrl` | ont | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Web candidate cutoff for native edgeR transcript tests. |
| `log2fc` | number | `4` | [0.0, 20.0] | results | Web candidate selection from the native nonzero-filter edgeR transcript results. |
| `min_count` | number | `1` | [0.0, 1000.0] | statistics | Minimum count in the native sensitivity branch. |
| `secondary` | integer | `100` | [1.0, 1000.0] | mapping | Maximum secondary transcript alignments in map-ont. |

## 25-biorixv-rPAL-seq

- Workflow ID: `rpal`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `1i` | `Input` | rpal | single-end |
| `1p` | `IP` | rpal | single-end |
| `1h` | `Control` | rpal | single-end |
| `2i` | `Input` | rpal | single-end |
| `2p` | `IP` | rpal | single-end |
| `2h` | `Control` | rpal | single-end |
| `3i` | `Input` | rpal | single-end |
| `3p` | `IP` | rpal | single-end |
| `3h` | `Control` | rpal | single-end |
| `4i` | `Input` | rpal | single-end |
| `4p` | `IP` | rpal | single-end |
| `4h` | `Control` | rpal | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `12` | [1.0, 30.0] | quality | Overlap for the final adapter clipping pass. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Require adjusted significance in IP/Input and corrected IP/Control contrasts. |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | Require IP/Input log2 fold above this threshold in the dual-contrast candidate call. |
| `umi_iterations` | integer | `30` | [1.0, 200.0] | statistics | Maximum iterations in abundance-weighted UMI assignment. |
| `umi_tolerance` | number | `0.001` | [1e-06, 0.1] | statistics | Convergence tolerance for abundance-weighted UMI assignment. |

## 25-AnalChem-O-Glycosylated-TnORNA

- Workflow ID: `tnorna`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `SRR30750800` | `cancerous` | tnorna | single-end |
| `SRR30750799` | `paracancerous` | tnorna | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | Maximum cutadapt adapter error fraction. |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | Minimum cutadapt adapter overlap. |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | Display RNA identities with a positive count above this threshold in at least one sample. |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Minimum retained read length in Trimmomatic and cutadapt. |

## 25-MolCell-SCOOPS-seq

- Workflow ID: `scoops`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `Input_WT_rep1` | `Input_WT` | scoops | paired-end |
| `Input_WT_rep2` | `Input_WT` | scoops | paired-end |
| `Input_KO_rep1` | `Input_KO` | scoops | paired-end |
| `Input_KO_rep2` | `Input_KO` | scoops | paired-end |
| `SCOOPS_WT_rep1` | `SCOOPS_WT` | scoops | paired-end |
| `SCOOPS_WT_rep2` | `SCOOPS_WT` | scoops | paired-end |
| `SCOOPS_KO_rep1` | `SCOOPS_KO` | scoops | paired-end |
| `SCOOPS_KO_rep2` | `SCOOPS_KO` | scoops | paired-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `background_count` | number | `32` | [1.0, 10000.0] | statistics | All four SCOOPS libraries must meet this abundance for background normalization. |
| `background_ratio` | number | `2` | [1.0, 100.0] | statistics | Require mean WT below mean KO divided by this ratio. |
| `log2fc` | number | `2` | [0.0, 20.0] | results | Require corrected WT/(KO+1) log2 fold above this value. |
| `replicate_count` | number | `32` | [0.0, 10000.0] | results | Both corrected WT replicate abundances must exceed this value. |

## 25-proteincell-AMOUR

- Workflow ID: `amour`
- Route: `rna`
- Example species: `mouse`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `SRR27407669` | `surface` | amour | single-end |
| `SRR27407668` | `surface` | amour | single-end |
| `SRR27407672` | `surface` | amour | single-end |
| `SRR27407671` | `surface` | amour | single-end |
| `SRR27407675` | `surface` | amour | single-end |
| `SRR27407674` | `surface` | amour | single-end |
| `SRR27407678` | `surface` | amour | single-end |
| `SRR27407677` | `surface` | amour | single-end |
| `SRR27407681` | `surface` | amour | single-end |
| `SRR27407680` | `surface` | amour | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `fragment_mean` | integer | `30` | [1.0, 1000.0] | mapping | Mean fragment length used by single-end Kallisto quantification. |
| `fragment_sd` | integer | `10` | [1.0, 1000.0] | mapping | Fragment length standard deviation for single-end Kallisto. |
| `tpm` | number | `50` | [0.0, 1000000.0] | results | Select transcripts exceeding this TPM in at least one replicate within a cohort. |

## 26-NSMB-EV

- Workflow ID: `ev`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `input-1` | `input` | ev | single-end |
| `input-2` | `input` | ev | single-end |
| `enriched-1` | `enriched` | ev | single-end |
| `enriched-2` | `enriched` | ev | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `8` | [1.0, 30.0] | quality | Minimum overlap for linker or Illumina adapter matching. |
| `log2fc` | number | `2.5` | [0.0, 20.0] | results | Positive log2 fold threshold for native edgeR Up calls. |
| `minimum_length` | integer | `15` | [10.0, 100.0] | quality | Minimum read length after library-specific adapter clipping. |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | Raw P-value cutoff for native Up and Down regulation labels. |

## 26-Nature-VEGF

- Workflow ID: `vegf`
- Route: `rna`
- Example species: `human`

### Sample roles

| Template role | Condition | Assay | Layout |
| --- | --- | --- | --- |
| `input-1` | `input` | vegf | single-end |
| `input-2` | `input` | vegf | single-end |
| `input-3` | `input` | vegf | single-end |
| `control-1` | `control` | vegf | single-end |
| `control-2` | `control` | vegf | single-end |
| `control-3` | `control` | vegf | single-end |
| `vegf-1` | `vegf` | vegf | single-end |
| `vegf-2` | `vegf` | vegf | single-end |
| `vegf-3` | `vegf` | vegf | single-end |

### Parameters

| Parameter | Type | Default | Range or choices | Group | Purpose |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `5` | [1.0, 30.0] | quality | Overlap for the final adapter clipping pass. |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | Require adjusted significance in IP/Input and corrected IP/Control contrasts. |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | Require IP/Input log2 fold above this threshold in the dual-contrast candidate call. |
