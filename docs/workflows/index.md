# Workflow selection

The twelve workflows answer different experimental questions. Select the
workflow that matches the capture chemistry, comparison design and native
evidence unit.

| Workflow | Route | Biological object | Primary evidence |
| --- | --- | --- | --- |
| [GlycoRNA RT-stop mapping](glycorna-rt-stop-mapping.md) | site | RT-stop sites on RNA | Single-base RT-stop coordinate and support |
| [Surface-FISHseq](surface-fishseq.md) | RNA | Cell-surface RNA | Membrane-, FACS- or psoralen-associated RNA enrichment |
| [MERR HRP-seq](merr-hrp-seq.md) | RNA | ER-lumen RNA | HRP proximity enrichment |
| [SPCgRNA (N-glycoRNA)](spcgrna-n-glycorna.md) | RNA | N-glycosylated small RNA | Class-specific capture abundance |
| [WGA glycoRNA profiling](wga-glycorna-profiling.md) | RNA | GlycoRNA exact sequence | Purified versus matched Input Fisher/BH enrichment |
| [GalNAz-ONT glycoRNA profiling](galnaz-ont-glycorna-profiling.md) | RNA | Exosomal glycoRNA | Long-read transcript and gene differential abundance |
| [rPAL-seq](rpal-seq.md) | RNA | SialoglycoRNA | UMI-aware RNA/family enrichment |
| [TnORNA (Tn-type O-glycoRNA)](tnorna-tn-type-o-glycorna.md) | RNA | O-glycosylated small RNA | Class-specific capture abundance |
| [SCOOPS-seq](scoops-seq.md) | RNA | Heparan-sulfate-associated surface RNA | Shared all-library normalization and within-group thresholds |
| [AMOUR](amour.md) | RNA | Cell-surface RNA | Native TPM selection by cell type |
| [Large-EV glycoRNA profiling](large-ev-glycorna-profiling.md) | RNA | Extracellular-vesicle glycoRNA | Strand-aware feature and gene enrichment |
| [VEGF-A165 RNA capture](vegf-a165-rna-capture.md) | RNA | VEGFA165-bound RNA | Centered IP-control enrichment |

## Selection rules

1. Match the workflow to the capture method, not only to the sequencing
   platform.
2. Preserve the native conditions and matched controls.
3. Use GlycoRNA RT-stop mapping only when the experiment supports RT-stop site evidence.
4. Use RNA-level workflows for gene, transcript or exact-sequence evidence.
5. Keep cohorts separate when the native method performs within-cohort
   normalization or comparison.

## Core species

The wheel includes planning contracts for:

`human`, `mouse`, `rat`, `zebrafish`, `fruit-fly`, `yeast`,
`arabidopsis`.

All twelve workflows therefore have 84 core workflow/species planning
combinations. The exact assembly and source-role matrix is maintained in
[Supported species and sources](../support-matrix.md).

Other species use `custom` or `auto-build`. Surface-FISHseq, MERR HRP-seq,
AMOUR, SCOOPS-seq and GalNAz-ONT glycoRNA profiling can plan non-core
references from official Ensembl metadata. Cross-database workflows require a
complete explicit source YAML for non-core species.
