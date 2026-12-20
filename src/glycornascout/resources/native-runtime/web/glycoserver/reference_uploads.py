"""Validate and stage source-reference ZIP bundles without external writes."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path, PurePosixPath
import shutil
import stat
import zipfile

MAX_EXPANDED = 128 * 1024**3
MAX_ENTRIES = 50000
INDEX_SUFFIXES = (
    ".bt2",
    ".bt2l",
    ".ebwt",
    ".ht2",
    ".ht2l",
    ".mmi",
    ".idx",
    ".fai",
    ".gzi",
    ".nhr",
    ".nin",
    ".nsq",
    ".ndb",
    ".njs",
    ".not",
    ".ntf",
    ".nto",
)


def safe_relative(value):
    if not isinstance(value, str) or not value or "\\" in value:
        raise ValueError("Reference paths must be relative POSIX paths")
    path = PurePosixPath(value)
    if path.is_absolute() or any(part in ("..", ".") for part in value.split("/")):
        raise ValueError("Reference paths cannot leave the uploaded bundle")
    return path


def inspect_bundle(path, design=None):
    from . import raw_references

    if raw_references.peek(path, design):
        return raw_references.inspect(path, design)
    try:
        with zipfile.ZipFile(path) as archive:
            members = archive.infolist()
            if len(members) > MAX_ENTRIES or sum(m.file_size for m in members) > MAX_EXPANDED:
                raise ValueError("Reference ZIP exceeds the expanded size or file count limit")
            names = set()
            for member in members:
                name = str(safe_relative(member.filename.rstrip("/")))
                if name.lower() in names:
                    raise ValueError("Duplicate reference ZIP path: " + name)
                names.add(name.lower())
                mode = member.external_attr >> 16
                if stat.S_ISLNK(mode) or (stat.S_IFMT(mode) not in (0, stat.S_IFREG, stat.S_IFDIR)):
                    raise ValueError(
                        "Reference ZIP must contain regular files and directories only"
                    )
                if member.flag_bits & 1:
                    raise ValueError("Encrypted reference ZIP files are not supported")
            entry = archive.getinfo("web-reference.json")
            if entry.file_size > 65536:
                raise ValueError("Reference manifest is too large")
            manifest = json.loads(archive.read(entry))
            if not isinstance(manifest, dict):
                raise ValueError("web-reference.json must be an object")
            from .workflow_identity import normalize_reference_manifest

            manifest = normalize_reference_manifest(manifest)
            from .compact_references import is_compact, inspect

            if is_compact(manifest):
                return inspect(path, design)
            from .workflow_identity import IDENTITIES

            pid = manifest.get("pipeline_id")
            species = manifest.get("species")
            if pid not in IDENTITIES or not isinstance(species, str) or not 1 <= len(species) <= 64:
                raise ValueError("Reference manifest must name a supported workflow and species")
            if manifest.get("contract_version") != 3:
                raise ValueError("Reference manifest uses an unsupported contract version")
            from .reference_contracts import (PAPERLIKE_REVISION, PAPERLIKE_SCHEMA,
                reference_schema as normalize_reference_schema)
            selected_schema = normalize_reference_schema(
                pid, species, manifest.get("reference_revision"),
                manifest.get("reference_schema"))
            if selected_schema is not None:
                manifest["reference_schema"] = selected_schema
            if selected_schema == PAPERLIKE_SCHEMA:
                manifest["reference_revision"] = PAPERLIKE_REVISION
            safe_relative(manifest.get("reference_root"))
            if (
                not isinstance(manifest.get("assembly"), str)
                or not 1 <= len(manifest["assembly"]) <= 120
            ):
                raise ValueError("Reference manifest requires an assembly label")
            if design and (
                manifest["pipeline_id"] != design.get("pipeline_id")
                or manifest["assembly"] != design.get("assembly")
                or (
                    design.get("species") != "custom"
                    and manifest["species"] != design.get("species")
                )
            ):
                raise ValueError(
                    "Reference ZIP workflow, species and assembly must match the analysis"
                )
            prefix = manifest["reference_root"].rstrip("/") + "/"
            if not any(m.filename.startswith(prefix) and not m.is_dir() for m in members):
                raise ValueError("Reference root contains no files")
            files = manifest.get("files")
            if not isinstance(files, list) or not files:
                raise ValueError("Reference manifest requires a non-empty files list")
            archive_names = {m.filename for m in members if not m.is_dir()}
            from .reference_contracts import required_roles, optional_roles

            expected_roles = required_roles(
                pid,
                manifest["species"],
                manifest.get("reference_snapshot"),
                manifest.get("reference_revision"),
                reference_schema=manifest.get("reference_schema"),
            )
            declared = {}
            for item in files:
                if not isinstance(item, dict) or not isinstance(item.get("path"), str):
                    raise ValueError("Reference manifest files must declare paths")
                rel = safe_relative(item["path"])
                if rel.suffix.lower() in INDEX_SUFFIXES or any(
                    str(rel).lower().endswith(s) for s in INDEX_SUFFIXES
                ):
                    raise ValueError(
                        "Prepared reference uploads must contain source sequences or annotations, not alignment indexes"
                    )
                if str(rel) in declared:
                    raise ValueError("Reference manifest contains duplicate file paths")
                declared[str(rel)] = item
                archive_path = f"{manifest['reference_root'].rstrip('/')}/{rel}"
                if item.get("required", True) and archive_path not in archive_names:
                    raise ValueError("Missing required reference file: " + str(rel))
            roles = [item.get("role") for item in files]
            if len(roles) != len(set(roles)) or not expected_roles <= set(
                roles
            ) <= expected_roles | optional_roles(pid, manifest.get("reference_snapshot"),
                manifest.get("reference_revision"), manifest.get("reference_schema")):
                raise ValueError(
                    "Reference ZIP must match the selected workflow and species source-file contract"
                )
            for item in files:
                if item.get("required") is not True or item.get("format") not in {
                    "FASTA",
                    "GTF",
                    "BED",
                    "CSV",
                    "TSV",
                }:
                    raise ValueError(
                        "Reference manifest requires valid roles, formats and required files"
                    )
            expected_archive = {
                f"{manifest['reference_root'].rstrip('/')}/{rel}" for rel in declared
            }
            extras = archive_names - {"web-reference.json"} - expected_archive
            if extras:
                extra = sorted(extras)[0]
                if any(extra.lower().endswith(s) for s in INDEX_SUFFIXES):
                    raise ValueError(
                        "Prepared reference uploads must not contain alignment indexes"
                    )
                raise ValueError(
                    "Reference ZIP contains files outside the selected source-file contract"
                )
            return manifest
    except (zipfile.BadZipFile, KeyError, TypeError, UnicodeError, json.JSONDecodeError) as error:
        raise ValueError("Invalid reference ZIP or web-reference.json: " + str(error)) from error


def resolve_assets(pid, species, reference):
    from .literature import root, STUDIES

    path = root(pid) / "main/src/workflow-runtime.py"
    spec = importlib.util.spec_from_file_location("custom_reference_" + pid, path)
    module = importlib.util.module_from_spec(spec)
    from .reference_builders import patch_runtime

    exec(compile(patch_runtime(path.read_text(), pid), str(path), "exec"), module.__dict__)
    return module, module.resolve_assets(STUDIES[pid], str(reference), species)


def stage_bundle(directory, design, path):
    from .compact_references import normalize_archive

    path, _ = normalize_archive(path, directory, design)
    manifest = inspect_bundle(path, design)
    target = Path(directory) / "custom-reference"
    if target.exists():
        # Worker retries must not discard an already unpacked bundle or its
        # expensive task-local indexes. Reuse it only when the source archive
        # is byte-identical and the recorded manifest still matches the upload.
        report_path = target / "validated-reference.json"
        if not report_path.is_file():
            raise ValueError(
                "Custom reference staging is incomplete; remove the staging directory before retrying"
            )
        from .workflow import sha256

        report = json.loads(report_path.read_text())
        if report.get("archive_sha256") != sha256(path) or report.get("manifest") != manifest:
            raise ValueError("A different reference bundle is already staged for this analysis")
        reference = target / manifest["reference_root"]
        assets = report.get("assets", {})
        if not reference.is_dir() or any(not Path(value).is_file() for value in assets.values()):
            raise ValueError(
                "Staged reference sources are incomplete; remove the staging directory before retrying"
            )
        return reference, report
    target.mkdir()
    try:
        with zipfile.ZipFile(path) as archive:
            for entry in archive.infolist():
                destination = target / entry.filename
                if entry.is_dir():
                    destination.mkdir(parents=True, exist_ok=True)
                else:
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    with archive.open(entry) as source, destination.open("xb") as out:
                        shutil.copyfileobj(source, out, 8 * 1024 * 1024)
        for bundle_path in target.rglob("bundle.json"):
            data = json.loads(bundle_path.read_text())
            for key in (
                "reference_loci",
                "annotation_bed12",
                "annotation_metadata",
                "annotation_genome_compatible_bed12",
            ):
                if data.get(key):
                    safe_relative(data[key])
            for layer in data.get("cascade", []):
                safe_relative(layer["fasta"])
                safe_relative(layer["bowtie2_index"])
        reference = target / manifest["reference_root"]
        # Preserve the source-only bundle and its role mapping for downstream builders.
        assets = {item["role"]: str(reference / item["path"]) for item in manifest["files"]}
        if any(
            not Path(value).is_file()
            or (
                Path(value).stat().st_size == 0
                and not (
                    design["pipeline_id"] in {"spcgrna", "tnorna"}
                    and design["species"] == "yeast"
                    and key in {"mature", "hairpin"}
                )
            )
            for key, value in assets.items()
        ):
            raise ValueError("Reference source files must be non-empty")
        from .workflow import sha256

        report = dict(
            manifest=manifest,
            archive_sha256=sha256(path),
            assets=assets,
            index_policy="source-only; index construction is workflow-specific",
        )
        (target / "validated-reference.json").write_text(json.dumps(report, indent=2) + "\n")
        return reference, report
    except Exception:
        shutil.rmtree(target)
        raise
