"""Build standardized source-role references from explicit auto-build links."""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

from glycornascout.autobuild import AutoBuildPlan
from glycornascout.errors import ReferenceError

REQUIRED_ROLES: dict[str, tuple[str, ...]] = {
    "cell21": (
        "repeat_fasta",
        "trna_fasta",
        "genome",
        "annotation",
        "metadata",
        "compatible_annotation",
        "reference_loci",
    ),
    "cell24": ("adapters_fasta", "ncrna_fasta", "genome"),
    "surface": ("genome", "gtf", "adapter"),
    "merr": ("genome", "gtf"),
    "amour": ("transcripts", "tx2gene", "tx2type"),
    "scoops": ("transcripts", "tx2gene", "tx2type"),
    "ont": ("transcripts", "genome", "tx2gene"),
    "spcgrna": ("blast_fasta", "blast_metadata", "mature", "hairpin"),
    "tnorna": ("blast_fasta", "blast_metadata", "mature", "hairpin"),
    "rpal": ("transcripts", "transcript_family"),
    "vegf": ("transcripts", "transcripts_metadata"),
    "ev": ("genome", "features", "feature_map", "assembly_report"),
}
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
            raise ReferenceError(f"Unknown prepared-role workflow: {plan.workflow}")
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
            "pipeline_id": plan.workflow,
            "species": "custom",
            "assembly": plan.assembly,
            "reference_root": "reference",
            "reference_snapshot": "auto-build-prepared-role-v1",
            "source_species": plan.species.canonical,
            "files": files,
        }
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
