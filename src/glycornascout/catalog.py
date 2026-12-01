"""The twelve validated GlycoRNAScout workflows and their literature context."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Literal

from glycornascout.contract import workflow_contract
from glycornascout.errors import ConfigurationError

Route = Literal["site", "rna"]

CORE_SPECIES: tuple[str, ...] = (
    "human",
    "mouse",
    "rat",
    "zebrafish",
    "fruit-fly",
    "yeast",
    "arabidopsis",
)


@dataclass(frozen=True)
class Workflow:
    """Metadata needed to select and explain one native workflow."""

    id: str
    name: str
    route: Route
    target: str
    study_type: str
    library_strategy: str
    analysis: str
    evidence: str
    publication: str
    venue: str
    year: int
    dataset_accessions: tuple[str, ...]
    publication_identifier: str = ""
    source_directory: str = ""

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-serializable catalog record."""
        payload: dict[str, object] = asdict(self)
        contract = workflow_contract(self.id)
        payload.update(
            example_species=contract.example_species,
            species=contract.species,
            sample_roles=[role.model_dump(mode="json") for role in contract.sample_roles],
            parameter_defaults=contract.parameter_defaults,
            parameters={
                name: spec.model_dump(mode="json") for name, spec in contract.parameters.items()
            },
        )
        return payload


WORKFLOWS: tuple[Workflow, ...] = (
    Workflow(
        id="cell21",
        name="21-Cell-GSE136967",
        route="site",
        target="RT-stop sites and their RNA annotations",
        study_type="Site-level glycoRNA evidence",
        library_strategy="ManNAz metabolic labeling with Input and enriched libraries",
        analysis=(
            "Cascade mapping, repeat/tRNA/genome RT-stop calling, source-site aggregation, "
            "and direct RNA reference annotation"
        ),
        evidence="Single-base RT-stop coordinates with RNA identity and support counts",
        publication=(
            "Small RNAs are modified with N-glycans and displayed on the surface of living cells"
        ),
        venue="Cell",
        year=2021,
        dataset_accessions=("GSE136967",),
        source_directory="21-Cell-GSE136967",
    ),
    Workflow(
        id="surface",
        name="20 GB Surface-seq",
        route="rna",
        target="Cell-surface RNA",
        study_type="csRNA",
        library_strategy=(
            "Membrane purification, FACS with antisense probes, or psoralen crosslinking"
        ),
        analysis="STAR, featureCounts and DESeq2 with source-specific EL4 and PBMC contrasts",
        evidence="Condition-level enrichment of surface-associated RNA genes",
        publication=(
            "Natural display of nuclear-encoded RNA on the cell surface and its impact on "
            "cell interaction"
        ),
        venue="Genome Biology",
        year=2020,
        dataset_accessions=("GSE150237",),
        publication_identifier="PMID:32907628",
        source_directory="20 GB Surface-seq",
    ),
    Workflow(
        id="merr",
        name="23-AcsBiochem-MERR-HRP-seq",
        route="rna",
        target="Endoplasmic reticulum lumen RNA",
        study_type="ER-RNA",
        library_strategy="HRP-mediated proximity labeling with matched negative and total controls",
        analysis="HISAT2, HTSeq and DESeq2 with separate small-RNA and total-RNA decisions",
        evidence="ER-proximity enrichment at gene or feature resolution",
        publication=(
            "Enzyme-Mediated Proximity Labeling Identifies Small RNAs in the Endoplasmic "
            "Reticulum Lumen"
        ),
        venue="Biochemistry",
        year=2023,
        dataset_accessions=("GSE227266",),
        source_directory="23-AcsBiochem-MERR-HRP-seq",
    ),
    Workflow(
        id="spcgrna",
        name="23-AnalChem-N-glycosylated-SPCgRNA",
        route="rna",
        target="N-glycosylated small RNA",
        study_type="N-glycoRNA",
        library_strategy="Solid-phase chemoenzymatic capture of N-glycosylated RNA",
        analysis=(
            "Short-RNA alignment, targeted BLAST and class-specific miRNA/snoRNA/tRNA normalization"
        ),
        evidence="Capture-library abundance by native RNA class",
        publication=(
            "Novel Approach to Enriching Glycosylated RNAs: Specific Capture of GlycoRNAs "
            "via Solid-Phase Chemistry"
        ),
        venue="Analytical Chemistry",
        year=2023,
        dataset_accessions=("GSE277697",),
        source_directory="23-AnalChem-N-glycosylated-SPCgRNA",
    ),
    Workflow(
        id="cell24",
        name="24-Cell-rerun-GSE224128",
        route="rna",
        target="GlycoRNA exact-sequence candidates",
        study_type="GlycoRNA",
        library_strategy=(
            "Metabolic labeling followed by Bio, WGA or BioPNG capture with matched Input"
        ),
        analysis=(
            "Exact-sequence collapse, ncRNA/genome mapping, mapped-read RPM, matched "
            "right-tail Fisher testing and within-comparison BH"
        ),
        evidence="Purified versus matched Input enrichment of an exact RNA sequence",
        publication="Cell surface RNAs control neutrophil recruitment",
        venue="Cell",
        year=2024,
        dataset_accessions=("GSE224128",),
        publication_identifier="PMID:38262409",
        source_directory="24-Cell-rerun-GSE224128",
    ),
    Workflow(
        id="ont",
        name="25-NCB-GalNAz-seq-exosome-ONT",
        route="rna",
        target="Exosomal glycoRNA",
        study_type="GlycoRNA",
        library_strategy="GalNAz labeling with Input and negative-control ONT libraries",
        analysis="Minimap2, Salmon ONT and edgeR across transcript, gene and label levels",
        evidence="Differential abundance of glycoRNA-associated transcripts and genes",
        publication="Extracellular exosomal RNAs are glyco-modified",
        venue="Nature Cell Biology",
        year=2025,
        dataset_accessions=("PRJNA1132718",),
        source_directory="25 NCB GalNAz-seq exosome ONT",
    ),
    Workflow(
        id="rpal",
        name="25-biorixv-rPAL-seq",
        route="rna",
        target="SialoglycoRNA",
        study_type="GlycoRNA",
        library_strategy="Catch-and-release sialoglycoRNA sequencing with Input, IP and controls",
        analysis=(
            "UMI-aware mapping and deconvolution, long-rRNA normalization and paired DESeq2 "
            "contrasts"
        ),
        evidence="RNA and family enrichment with a separate site-evidence branch",
        publication=(
            "Catch and release of sialoglycoRNAs enables sequencing-based profiling across "
            "cellular and extracellular material"
        ),
        venue="bioRxiv",
        year=2025,
        dataset_accessions=("GSE308686",),
        publication_identifier="PMID:41256410; DOI:10.1101/2025.10.04.680438",
        source_directory="25 biorixv rPAL-seq",
    ),
    Workflow(
        id="tnorna",
        name="25-AnalChem-O-Glycosylated-TnORNA",
        route="rna",
        target="O-glycosylated small RNA",
        study_type="O-glycoRNA",
        library_strategy="Solid-phase chemoenzymatic capture of O-glycosylated RNA",
        analysis=(
            "Short-RNA alignment, targeted BLAST and class-specific miRNA/snoRNA/tRNA normalization"
        ),
        evidence="Capture-library abundance by native RNA class",
        publication=(
            "O-Glycosylated RNA Identification and Prediction by Solid-Phase Chemoenzymatic "
            "TnORNA Method and PONglyRNA Tool"
        ),
        venue="Analytical Chemistry",
        year=2025,
        dataset_accessions=("GSE277697",),
        source_directory="25-AnalChem-O-Glycosylated-TnORNA",
    ),
    Workflow(
        id="scoops",
        name="25-MolCell-SCOOPS-seq",
        route="rna",
        target="Heparan-sulfate-associated cell-surface RNA",
        study_type="csRNA",
        library_strategy="WT and EXT2-KO Input/SCOOPS libraries with two matched replicates each",
        analysis=(
            "Kallisto quantification, eight-library median-of-ratios normalization, four "
            "SCOOPS background factors and hepRNA gating"
        ),
        evidence="Background-corrected SCOOPS enrichment of cell-surface RNA",
        publication=(
            "Cell-surface RNA forms ternary complex with RNA-binding proteins and heparan "
            "sulfate to recruit immune receptors"
        ),
        venue="Molecular Cell",
        year=2025,
        dataset_accessions=("PRJEB88260",),
        source_directory="25-MolCell-SCOOPS-seq",
    ),
    Workflow(
        id="amour",
        name="25-proteincell-AMOUR",
        route="rna",
        target="Cell-surface RNA",
        study_type="csRNA",
        library_strategy="AMOUR surface-RNA capture across five mouse immune cell types",
        analysis="Clumpify, single-end Kallisto, transcript TPM and per-cohort TPM selection",
        evidence="Transcripts above the native TPM threshold in at least one replicate",
        publication="Deciphering the RNA landscapes on mammalian cell surfaces",
        venue="Protein & Cell",
        year=2025,
        dataset_accessions=("GSE252429",),
        publication_identifier="PMID:40973153",
        source_directory="25-proteincell-AMOUR",
    ),
    Workflow(
        id="ev",
        name="26-NSMB-EV",
        route="rna",
        target="Extracellular-vesicle glycoRNA",
        study_type="GlycoRNA",
        library_strategy=(
            "Metabolic labeling and glycoRNA enrichment of large extracellular vesicles"
        ),
        analysis="Bowtie2, strand-aware feature counting and edgeR",
        evidence="Differential feature and gene abundance between enriched and Input libraries",
        publication=(
            "Profiling extracellular vesicle glycoRNAs defines their function in vesicular "
            "communication"
        ),
        venue="Nature Structural & Molecular Biology",
        year=2026,
        dataset_accessions=("GSE297960",),
        source_directory="26 NSMB EV",
    ),
    Workflow(
        id="vegf",
        name="26-Nature-VEGF",
        route="rna",
        target="VEGFA165-bound RNA",
        study_type="GlycoRNA interaction",
        library_strategy="VEGF-A immunoprecipitation, noVEGF control IP and matched Input",
        analysis=(
            "UMI deduplication, Bowtie2, deterministic tie resolution and paired DESeq2 models"
        ),
        evidence="Centered VEGF-IP enrichment against matched negative and Input libraries",
        publication="GlycoRNA complexed with heparan sulfate regulates VEGF-A signalling",
        venue="Nature",
        year=2025,
        dataset_accessions=("GSE279647",),
        publication_identifier="PMID:41606331",
        source_directory="26 Nature VEGF",
    ),
)

_BY_ID = {workflow.id: workflow for workflow in WORKFLOWS}


def get_workflow(workflow_id: str) -> Workflow:
    """Return a workflow by canonical ID or raise a specific configuration error."""
    try:
        return _BY_ID[workflow_id]
    except KeyError as error:
        choices = ", ".join(_BY_ID)
        raise ConfigurationError(
            f"Unknown workflow {workflow_id!r}. Choose one of: {choices}"
        ) from error


def workflows_for_route(route: Route) -> tuple[Workflow, ...]:
    """Return workflows for a site-level or RNA-level route."""
    if route not in {"site", "rna"}:
        raise ConfigurationError("route must be 'site' or 'rna'")
    return tuple(workflow for workflow in WORKFLOWS if workflow.route == route)


def supported_combinations() -> tuple[tuple[str, str], ...]:
    """Return all 12 by 7 core workflow/species combinations."""
    return tuple((workflow.id, species) for workflow in WORKFLOWS for species in CORE_SPECIES)
