# Workflow selection

The twelve workflows answer different experimental questions. Select the
workflow that matches the capture chemistry, comparison design and native
evidence unit.

| Workflow | Route | Biological object | Primary evidence |
| --- | --- | --- | --- |
| [GlycoRNA RT-stop mapping](cell21.md) | site | RT-stop sites on RNA | Single-base RT-stop coordinate and support |
| [Surface-FISHseq](surface.md) | RNA | Cell-surface RNA | Membrane-, FACS- or psoralen-associated RNA enrichment |
| [MERR HRP-seq](merr.md) | RNA | ER-lumen RNA | HRP proximity enrichment |
| [SPCgRNA (N-glycoRNA)](spcgrna.md) | RNA | N-glycosylated small RNA | Class-specific capture abundance |
| [WGA glycoRNA profiling](cell24.md) | RNA | GlycoRNA exact sequence | Purified versus matched Input Fisher/BH enrichment |
| [GalNAz-ONT glycoRNA profiling](ont.md) | RNA | Exosomal glycoRNA | Long-read transcript and gene differential abundance |
| [rPAL-seq](rpal.md) | RNA | SialoglycoRNA | UMI-aware RNA/family enrichment |
| [TnORNA (Tn-type O-glycoRNA)](tnorna.md) | RNA | O-glycosylated small RNA | Class-specific capture abundance |
| [SCOOPS-seq](scoops.md) | RNA | Heparan-sulfate-associated surface RNA | Eight-library normalization and background correction |
| [AMOUR](amour.md) | RNA | Cell-surface RNA | Native TPM selection by cell type |
| [Large-EV glycoRNA profiling](ev.md) | RNA | Extracellular-vesicle glycoRNA | Strand-aware feature and gene enrichment |
| [VEGF-A165 RNA capture](vegf.md) | RNA | VEGFA165-bound RNA | Centered IP-control enrichment |

## Selection rules

1. Match the workflow to the capture method, not only to the sequencing
   platform.
2. Preserve the native conditions and matched controls.
3. Use GlycoRNA RT-stop mapping only when the experiment supports RT-stop site evidence.
4. Use RNA-level workflows for gene, transcript or exact-sequence evidence.
5. Keep cohorts separate when the native method performs within-cohort
   normalization or comparison.

## Core species

The unified references include:

`human`, `mouse`, `rat`, `zebrafish`, `fruit-fly`, `yeast`,
`arabidopsis`.

Other species use `custom` or `auto-build`. Prepared references remain bound to
the seven registered genomes. Surface-FISHseq, MERR HRP-seq, AMOUR, SCOOPS-seq and GalNAz-ONT glycoRNA profiling
can auto-build non-core references from official Ensembl sources.
