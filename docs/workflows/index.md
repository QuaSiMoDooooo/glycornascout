# Workflow selection

Start with the experimental question. Use General Pipeline for new RNA-level
enrichment or abundance studies, or select one of the 12 literature workflows
when the experiment follows its published capture method and native evidence
model.

- **General Pipeline** compares `input` and `enriched` libraries in
  `enrichment_comparison` mode, or measures RNA abundance in Input libraries
  with `abundance_detection`. Its default preprocessing performs no trimming
  and no UMI capture. See [General Pipeline](general-pipeline.md).
- **Literature workflows** preserve workflow-specific preprocessing,
  normalization, statistics, and evidence units. Choose one from the table
  below.

<a id="workflow-table"></a>

| Workflow | Route | Biological object | Primary evidence |
| --- | --- | --- | --- |
| [General Pipeline](general-pipeline.md) | RNA | RNA-level enrichment or abundance | Input/Enriched Fisher/BH comparison or Input-only abundance |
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

## Workflow names

`glycornascout catalog --json` reports both the stable `public_id` and the
human-readable `display_name` for every workflow. The CLI `--workflow` option
and the YAML `workflow` field accept either exact value. Run records use the
public ID. For example, `MERR-HRP-seq` is the public ID and `MERR HRP-seq` is
the display name.

## Sample design and parameters

Each workflow page describes its experimental model and primary evidence. For
the shared [sample fields](../parameters.md#sample-fields), a
[minimal YAML configuration](../parameters.md#minimal-example), and each
workflow's defaults and accepted ranges, see
[Parameters and sample roles](../parameters.md). The SRR roles in those tables
are historical examples from the source studies, not required library counts
for a new experiment.

## Selection rules

1. Match the workflow to the capture method, not only to the sequencing
   platform.
2. Preserve the native conditions and matched controls.
3. Use GlycoRNA RT-stop mapping only when the experiment supports RT-stop site
   evidence.
4. Use RNA-level workflows for gene, transcript, or exact-sequence evidence.
5. Keep groups separate when the native method performs within-group
   normalization or comparison.

## Core species

The 12 literature workflows have planning contracts for seven core species:

`human`, `mouse`, `rat`, `zebrafish`, `fruit-fly`, `yeast`, `arabidopsis`.

This gives 84 core literature workflow/species combinations. General Pipeline
adds the same seven core species, for 91 combinations across the 13 public
workflows. The exact assembly and source-role matrix is in
[Supported species and sources](../support-matrix.md).

Other species use `custom` or `auto-build`. General Pipeline, Surface-FISHseq,
MERR HRP-seq, AMOUR, SCOOPS-seq, and GalNAz-ONT glycoRNA profiling can plan
non-core references from official Ensembl metadata. Cross-database workflows
require a complete explicit source YAML for non-core species.
