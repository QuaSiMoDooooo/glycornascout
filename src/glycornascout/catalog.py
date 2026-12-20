"""Public GlycoRNAScout workflows and their scientific context."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Literal

from glycornascout.errors import ConfigurationError

Route = Literal["site", "rna"]
RT_STOP = "GlycoRNA-RT-stop-mapping"
WGA = "WGA-glycoRNA-profiling"
GENERAL_PIPELINE = "General Pipeline"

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

    public_id: str
    display_name: str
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

    @property
    def id(self) -> str:
        """Stable public workflow identifier."""
        return self.public_id

    @property
    def name(self) -> str:
        """Display label used by the WebServer catalog."""
        return self.display_name

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-serializable catalog record."""
        from glycornascout.contract import workflow_contract

        payload: dict[str, object] = asdict(self)
        payload["id"] = self.public_id
        payload["name"] = self.name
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


LITERATURE_WORKFLOWS: tuple[Workflow, ...] = (
    Workflow(
        public_id=RT_STOP,
        display_name="GlycoRNA RT-stop mapping",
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
    ),
    Workflow(
        public_id="Surface-FISHseq",
        display_name="Surface-FISHseq",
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
    ),
    Workflow(
        public_id="MERR-HRP-seq",
        display_name="MERR HRP-seq",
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
    ),
    Workflow(
        public_id="SPCgRNA-N-glycoRNA",
        display_name="SPCgRNA (N-glycoRNA)",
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
    ),
    Workflow(
        public_id=WGA,
        display_name="WGA glycoRNA profiling",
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
    ),
    Workflow(
        public_id="GalNAz-ONT-glycoRNA-profiling",
        display_name="GalNAz-ONT glycoRNA profiling",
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
    ),
    Workflow(
        public_id="rPAL-seq",
        display_name="rPAL-seq",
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
    ),
    Workflow(
        public_id="TnORNA-Tn-type-O-glycoRNA",
        display_name="TnORNA (Tn-type O-glycoRNA)",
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
    ),
    Workflow(
        public_id="SCOOPS-seq",
        display_name="SCOOPS-seq",
        route="rna",
        target="Heparan-sulfate-associated cell-surface RNA",
        study_type="csRNA",
        library_strategy=(
            "Input and SCOOPS libraries in independent groups with arbitrary "
            "nonempty library counts"
        ),
        analysis=(
            "Kallisto quantification, shared all-library median-of-ratios normalization "
            "and within-group SCOOPS enrichment thresholds"
        ),
        evidence="Within-group normalized SCOOPS enrichment over Input",
        publication=(
            "Cell-surface RNA forms ternary complex with RNA-binding proteins and heparan "
            "sulfate to recruit immune receptors"
        ),
        venue="Molecular Cell",
        year=2025,
        dataset_accessions=("PRJEB88260",),
    ),
    Workflow(
        public_id="AMOUR",
        display_name="AMOUR",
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
    ),
    Workflow(
        public_id="Large-EV-glycoRNA-profiling",
        display_name="Large-EV glycoRNA profiling",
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
    ),
    Workflow(
        public_id="VEGF-A165-RNA-capture",
        display_name="VEGF-A165 RNA capture",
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
    ),
)


GENERAL_WORKFLOW = Workflow(
    public_id=GENERAL_PIPELINE,
    display_name="General Pipeline",
    route="rna",
    target="RNA-level enrichment and abundance candidates",
    study_type="General RNA enrichment",
    library_strategy=(
        "Input and enriched RNA libraries; abundance detection accepts Input libraries only"
    ),
    analysis=(
        "Cutadapt preprocessing, Bowtie2 alignment, alignment-unit EM quantification "
        "and exact enrichment statistics"
    ),
    evidence=(
        "Enriched RNA features with fractional molecule estimates and exact Fisher/BH statistics"
    ),
    publication="General Pipeline",
    venue="GlycoRNAScout",
    year=2026,
    dataset_accessions=(),
)

NATIVE_TEMPLATE_WORKFLOWS = LITERATURE_WORKFLOWS
WORKFLOWS: tuple[Workflow, ...] = (*LITERATURE_WORKFLOWS, GENERAL_WORKFLOW)

_BY_ID = {workflow.id: workflow for workflow in WORKFLOWS}
_BY_NAME = {workflow.name: workflow for workflow in WORKFLOWS}


def workflow_by_id(workflow_id: str) -> Workflow:
    """Look up a stable public ID."""
    workflow = _BY_ID.get(workflow_id)
    if workflow is None:
        raise ConfigurationError("Unknown public workflow ID. See 'glycornascout catalog'.")
    return workflow


def get_workflow(name: str) -> Workflow:
    """Require the exact public ID or display name at a user-facing entry point."""
    workflow = _BY_ID.get(name) or _BY_NAME.get(name)
    if workflow is None:
        raise ConfigurationError(
            "Use a current workflow name or public ID from 'glycornascout catalog': "
            + "; ".join(item.name for item in WORKFLOWS)
        )
    return workflow


def workflows_for_route(route: Route) -> tuple[Workflow, ...]:
    """Return workflows for a site-level or RNA-level route."""
    if route not in {"site", "rna"}:
        raise ConfigurationError("route must be 'site' or 'rna'")
    return tuple(workflow for workflow in WORKFLOWS if workflow.route == route)


def supported_combinations() -> tuple[tuple[str, str], ...]:
    """Return all public workflow by core-species combinations."""
    return tuple((workflow.id, species) for workflow in WORKFLOWS for species in CORE_SPECIES)


def native_template_combinations() -> tuple[tuple[str, str], ...]:
    """Return the frozen 12 by 7 native-template workflow/species combinations."""
    return tuple(
        (workflow.id, species)
        for workflow in NATIVE_TEMPLATE_WORKFLOWS
        for species in CORE_SPECIES
    )
