"""Build standardized source-role references from explicit auto-build links."""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

from glycornascout.autobuild import AutoBuildPlan
from glycornascout.catalog import GENERAL_PIPELINE, RT_STOP, WGA
from glycornascout.errors import ReferenceError

COORDINATE_REQUIRED = frozenset(
    {"AMOUR", "SCOOPS-seq", "SPCgRNA-N-glycoRNA", "TnORNA-Tn-type-O-glycoRNA"}
)

REQUIRED_ROLES: dict[str, tuple[str, ...]] = {
    RT_STOP: (
        "repeat_fasta",
        "trna_fasta",
        "genome",
        "annotation",
        "metadata",
        "compatible_annotation",
        "reference_loci",
    ),
    WGA: ("adapters_fasta", "ncrna_fasta", "genome"),
    GENERAL_PIPELINE: (
        "transcripts",
        "transcript_family",
        "rna_metadata",
        "rna_coordinates",
        "rna_catalog",
    ),
    "Surface-FISHseq": ("genome", "gtf", "adapter"),
    "MERR-HRP-seq": ("genome", "gtf"),
    "AMOUR": ("transcripts", "tx2gene", "tx2type"),
    "SCOOPS-seq": ("transcripts", "tx2gene", "tx2type"),
    "GalNAz-ONT-glycoRNA-profiling": ("transcripts", "genome", "tx2gene"),
    "SPCgRNA-N-glycoRNA": ("blast_fasta", "blast_metadata", "mature", "hairpin"),
    "TnORNA-Tn-type-O-glycoRNA": ("blast_fasta", "blast_metadata", "mature", "hairpin"),
    "rPAL-seq": ("transcripts", "transcript_family"),
    "VEGF-A165-RNA-capture": ("transcripts", "transcripts_metadata"),
    "Large-EV-glycoRNA-profiling": ("genome", "features", "feature_map", "assembly_report"),
}
for _workflow in COORDINATE_REQUIRED:
    REQUIRED_ROLES[_workflow] += ("rna_coordinates",)

FASTA_ROLES = {
    "genome",
    "transcripts",
    "mature",
    "hairpin",
    "adapter",
    "adapters_fasta",
    "ncrna_fasta",
    "blast_fasta",
    "repeat_fasta",
    "trna_fasta",
}


def output_format(role: str) -> str:
    """Return the native source-only format label for a semantic role."""
    if role in FASTA_ROLES or role.endswith("_fasta"):
        return "FASTA"
    if role in {"gtf", "gene_annotation"}:
        return "GTF"
    if role in {"annotation", "compatible_annotation", "features"}:
        return "BED"
    if role == "transcript_family":
        return "CSV"
    return "TSV"


def template_name(role: str) -> str:
    """Return a conventional source filename for an unresolved role."""
    suffix = {
        "FASTA": ".fa",
        "GTF": ".gtf",
        "BED": ".bed",
        "CSV": ".csv",
        "TSV": ".tsv",
    }[output_format(role)]
    return f"{role}{suffix}"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


class PreparedRoleBuilder:
    """Package explicit source-role files as a task-ready custom reference ZIP."""

    def build(
        self,
        plan: AutoBuildPlan,
        sources: dict[str, Path | list[Path]],
    ) -> Path:
        """Validate all required roles and write a source-only native manifest."""
        required = REQUIRED_ROLES.get(plan.workflow)
        if required is None:
            raise ReferenceError("Unknown prepared-role workflow. See 'glycornascout catalog'.")
        if not plan.assembly.strip():
            raise ReferenceError("Prepared-role auto-build requires an assembly")

        paths: dict[str, Path] = {}
        for item in plan.sources:
            role = item.role.removeprefix("source__")
            if role not in required:
                continue
            selected = sources.get(item.role)
            if selected is None:
                raise ReferenceError(f"Downloaded source is missing for role {role}")
            if isinstance(selected, list):
                if len(selected) != 1:
                    raise ReferenceError(f"Prepared-role source {role} requires exactly one file")
                selected = selected[0]
            if role in paths:
                raise ReferenceError(f"Prepared-role source is duplicated: {role}")
            if not selected.is_file() or not selected.stat().st_size:
                raise ReferenceError(f"Prepared-role source is empty: {role}")
            paths[role] = selected
        missing = sorted(set(required) - set(paths))
        unexpected = sorted(set(paths) - set(required))
        if missing or unexpected:
            raise ReferenceError(
                "Prepared-role source set differs from the workflow: "
                f"missing={missing}, unexpected={unexpected}"
            )

        files = []
        for role in required:
            path = paths[role]
            suffix = "".join(path.suffixes) or ".dat"
            files.append(
                {
                    "role": role,
                    "path": f"{role}{suffix}",
                    "format": output_format(role),
                    "required": True,
                    "sha256": _sha256(path),
                }
            )
        manifest = {
            "contract_version": 3,
            "workflow_id": plan.workflow,
            "species": "custom",
            "assembly": plan.assembly,
            "reference_root": "reference",
            "reference_snapshot": "auto-build-prepared-role-v1",
            "source_species": plan.species.canonical,
            "files": files,
        }
        if plan.workflow == GENERAL_PIPELINE:
            metadata = plan.source_metadata
            manifest.update(
                {
                    "pipeline_id": "general",
                    "reference": "auto-build-prepared-role",
                    "reference_source": "auto-build",
                    "reference_revision": "prepared-role-v1",
                    "scientific_name": str(
                        metadata.get("scientific_name") or plan.species.scientific_name
                    ),
                    "species_label": str(
                        metadata.get("species_label")
                        or metadata.get("scientific_name")
                        or plan.species.scientific_name
                    ),
                    "provider": str(metadata.get("provider") or "prepared-role"),
                }
            )
            for name in ("assembly_accession", "release"):
                value = str(metadata.get(name) or "").strip()
                if value:
                    manifest[name] = value
        output = plan.output_dir / f"{plan.workflow}-custom-reference.zip"
        partial = output.with_suffix(".part")
        output.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(
            partial,
            "w",
            compression=zipfile.ZIP_STORED,
            allowZip64=True,
        ) as archive:
            archive.writestr(
                "web-reference.json",
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
            )
            for row in files:
                archive.write(paths[str(row["role"])], f"reference/{row['path']}")
        partial.replace(output)
        return output
