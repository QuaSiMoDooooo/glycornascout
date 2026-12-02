# 参数与样本角色

本参考由冻结的统一 Web 注册表生成。

- Reference snapshot：`unified-2026-11-07-v1`
- 已登记流程：12
- 每个 prepared 流程的物种数：7

重新生成：

```bash
python scripts/render-contract-docs.py
```

## 21-Cell-GSE136967

- Workflow ID：`cell21`
- Route：`site`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `SRR10075164` | `Input` | glycorna-rtstop | single-end |
| `SRR10075165` | `Input` | glycorna-rtstop | single-end |
| `SRR10075166` | `Enriched` | glycorna-rtstop | single-end |
| `SRR10075167` | `Enriched` | glycorna-rtstop | single-end |
| `SRR10075168` | `Input` | glycorna-rtstop | single-end |
| `SRR10075169` | `Input` | glycorna-rtstop | single-end |
| `SRR10075170` | `Enriched` | glycorna-rtstop | single-end |
| `SRR10075171` | `Enriched` | glycorna-rtstop | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `log2fc_strict_threshold` | number | `1` | [0.0, 20.0] | results | 选择 log2 fold 严格高于该阈值的 repeat、tRNA 和 genome 来源位点。 |
| `mapq` | choice | `30` | `30`、`42` | results | 在三个 RT-stop branch 中选择原生 cascade 计算的 MAPQ 30 或 MAPQ 42 信号。 |
| `pseudocount` | number | `0.001` | [1e-06, 100.0] | statistics | 在 log2 fold 计算前给分子和分母加入该 RPM pseudocount。 |
| `quality_percent` | integer | `80` | [1.0, 100.0] | quality | 必须通过 Phred 阈值的碱基百分比。 |
| `quality_phred` | integer | `25` | [0.0, 40.0] | quality | 序列折叠前的 FASTX 碱基质量阈值。 |

## 20 GB Surface-seq

- Workflow ID：`surface`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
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

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `el4_alpha` | number | `0.05` | [1e-06, 1.0] | results | 对应 assay contrast 和 independent filtering 的 DESeq2 alpha。 |
| `el4_log2fc` | number | `1` | [0.0, 20.0] | results | 对应 DESeq2 assay contrast 的最小正向 log2 fold。 |
| `pbmc_alpha` | number | `0.15` | [1e-06, 1.0] | results | 对应 assay contrast 和 independent filtering 的 DESeq2 alpha。 |
| `pbmc_log2fc` | number | `1` | [0.0, 20.0] | results | 对应 DESeq2 assay contrast 的最小正向 log2 fold。 |
| `trim_window_quality` | integer | `15` | [0.0, 40.0] | quality | Trimmomatic 四碱基窗口的平均 Phred 截断值。 |

## 23-AcsBiochem-MERR-HRP-seq

- Workflow ID：`merr`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `SRR23851082` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851083` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851085` | `label_input` | merr-hrp | paired-end |
| `SRR23851073` | `label_input` | merr-hrp | paired-end |
| `SRR23851074` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851075` | `label_enriched` | merr-hrp | paired-end |
| `SRR23851077` | `control_enriched` | merr-hrp | paired-end |
| `SRR23851078` | `control_enriched` | merr-hrp | paired-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | paired reads 的最大 adapter 错误比例。 |
| `adapter_overlap` | integer | `3` | [1.0, 30.0] | quality | paired reads 的最小 cutadapt overlap。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |
| `small_log2fc` | number | `2` | [1e-06, 20.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |
| `total_log2fc` | number | `4` | [1e-06, 20.0] | results | 应用来源定义的小 RNA 或 total RNA 诊断 contrast 阈值。 |

## 23-AnalChem-N-glycosylated-SPCgRNA

- Workflow ID：`spcgrna`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `SRR30750802` | `cancerous` | spcgrna | single-end |
| `SRR30750801` | `paracancerous` | spcgrna | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | cutadapt adapter 最大错误比例。 |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | cutadapt adapter 最小 overlap。 |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | 展示至少一个样本中高于该阈值的正计数 RNA 身份。 |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Trimmomatic 和 cutadapt 保留的最短 read 长度。 |

## 24-Cell-rerun-GSE224128

- Workflow ID：`cell24`
- Route：`rna`
- 示例物种：`mouse`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `pMN_Input` | `Input` | cell24-small | single-end |
| `pMN_WGA` | `WGA` | cell24-small | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `counts_per_library` | integer | `30` | [0.0, 1000000.0] | results | 保留总 count 严格大于该值与同物种实际独立文库数乘积的序列。两个文库默认使用 >60；技术 run 和配对端不增加文库数。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 使用单侧右尾 Fisher 检验选择 glycoRNA 富集候选；BH 覆盖每个匹配 capture/Input 比较中的全部保留序列。 |
| `rpm_fold` | number | `4` | [1.0, 1000.0] | results | 要求 capture/Input RPM fold 至少达到该值，包括通过 Fisher/BH 的 zero-Input 序列。 |
| `seed_length` | integer | `18` | [4.0, 32.0] | mapping | ncRNA 和 genome alignment 的 seed 长度。 |
| `seed_mismatches` | integer | `0` | [0.0, 1.0] | mapping | 每个 Bowtie2 seed 允许的 mismatch 数。 |

## 25-NCB-GalNAz-seq-exosome-ONT

- Workflow ID：`ont`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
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

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 原生 edgeR transcript 检验的 Web candidate 截断值。 |
| `log2fc` | number | `4` | [0.0, 20.0] | results | 从原生 nonzero-filter edgeR transcript 结果中选择 Web candidate。 |
| `min_count` | number | `1` | [0.0, 1000.0] | statistics | 原生敏感性分支中的最小 count。 |
| `secondary` | integer | `100` | [1.0, 1000.0] | mapping | map-ont 中允许的最大 secondary transcript alignment 数。 |

## 25-biorixv-rPAL-seq

- Workflow ID：`rpal`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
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

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `12` | [1.0, 30.0] | quality | 最终 adapter clipping pass 的 overlap。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 要求 IP/Input 和校正后 IP/Control contrast 达到调整显著性。 |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | 双 contrast candidate call 要求 IP/Input log2 fold 高于该阈值。 |
| `umi_iterations` | integer | `30` | [1.0, 200.0] | statistics | abundance-weighted UMI assignment 的最大迭代数。 |
| `umi_tolerance` | number | `0.001` | [1e-06, 0.1] | statistics | abundance-weighted UMI assignment 的收敛容差。 |

## 25-AnalChem-O-Glycosylated-TnORNA

- Workflow ID：`tnorna`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `SRR30750800` | `cancerous` | tnorna | single-end |
| `SRR30750799` | `paracancerous` | tnorna | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_error` | number | `0.1` | [0.0, 0.5] | quality | cutadapt adapter 最大错误比例。 |
| `adapter_overlap` | integer | `8` | [3.0, 30.0] | quality | cutadapt adapter 最小 overlap。 |
| `minimum_count` | integer | `0` | [0.0, 1000000.0] | results | 展示至少一个样本中高于该阈值的正计数 RNA 身份。 |
| `minimum_length` | integer | `17` | [10.0, 100.0] | quality | Trimmomatic 和 cutadapt 保留的最短 read 长度。 |

## 25-MolCell-SCOOPS-seq

- Workflow ID：`scoops`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `Input_WT_rep1` | `Input_WT` | scoops | paired-end |
| `Input_WT_rep2` | `Input_WT` | scoops | paired-end |
| `Input_KO_rep1` | `Input_KO` | scoops | paired-end |
| `Input_KO_rep2` | `Input_KO` | scoops | paired-end |
| `SCOOPS_WT_rep1` | `SCOOPS_WT` | scoops | paired-end |
| `SCOOPS_WT_rep2` | `SCOOPS_WT` | scoops | paired-end |
| `SCOOPS_KO_rep1` | `SCOOPS_KO` | scoops | paired-end |
| `SCOOPS_KO_rep2` | `SCOOPS_KO` | scoops | paired-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `background_count` | number | `32` | [1.0, 10000.0] | statistics | 四个 SCOOPS 文库都必须达到该丰度才进行背景归一化。 |
| `background_ratio` | number | `2` | [1.0, 100.0] | statistics | 要求 WT 均值低于 KO 均值除以该比例。 |
| `log2fc` | number | `2` | [0.0, 20.0] | results | 要求校正后 WT/(KO+1) log2 fold 高于该值。 |
| `replicate_count` | number | `32` | [0.0, 10000.0] | results | 两个校正后的 WT 重复丰度都必须超过该值。 |

## 25-proteincell-AMOUR

- Workflow ID：`amour`
- Route：`rna`
- 示例物种：`mouse`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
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

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `fragment_mean` | integer | `30` | [1.0, 1000.0] | mapping | single-end Kallisto 定量使用的平均 fragment 长度。 |
| `fragment_sd` | integer | `10` | [1.0, 1000.0] | mapping | single-end Kallisto 的 fragment 长度标准差。 |
| `tpm` | number | `50` | [0.0, 1000000.0] | results | 选择 cohort 内至少一个重复高于该 TPM 的 transcript。 |

## 26-NSMB-EV

- Workflow ID：`ev`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
| --- | --- | --- | --- |
| `input-1` | `input` | ev | single-end |
| `input-2` | `input` | ev | single-end |
| `enriched-1` | `enriched` | ev | single-end |
| `enriched-2` | `enriched` | ev | single-end |

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `8` | [1.0, 30.0] | quality | linker 或 Illumina adapter 匹配的最小 overlap。 |
| `log2fc` | number | `2.5` | [0.0, 20.0] | results | 原生 edgeR Up calls 的正向 log2 fold 阈值。 |
| `minimum_length` | integer | `15` | [10.0, 100.0] | quality | 文库特异 adapter clipping 后的最短 read 长度。 |
| `p_value` | number | `0.05` | [1e-06, 1.0] | results | 原生 Up 和 Down 调控标签的原始 P-value 截断值。 |

## 26-Nature-VEGF

- Workflow ID：`vegf`
- Route：`rna`
- 示例物种：`human`

### 样本角色

| 模板角色 | 条件 | Assay | 布局 |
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

### 参数

| 参数 | 类型 | 默认值 | 范围或选项 | 分组 | 用途 |
| --- | --- | --- | --- | --- | --- |
| `adapter_overlap` | integer | `5` | [1.0, 30.0] | quality | 最终 adapter clipping pass 的 overlap。 |
| `fdr` | number | `0.05` | [1e-06, 1.0] | results | 要求 IP/Input 和校正后 IP/Control contrast 达到调整显著性。 |
| `log2fc` | number | `0.5` | [0.0, 20.0] | results | 双 contrast candidate call 要求 IP/Input log2 fold 高于该阈值。 |
