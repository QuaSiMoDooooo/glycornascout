#!/usr/bin/env python3
# Purpose: Freeze the validated Web scientific modules and unified templates
# into the package runtime.
# Created: 2026-12-11
# Creator: Quasimodo
# Last modified: 2026-12-11
"""Create the self-contained GlycoRNAScout native runtime resource tree."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import tarfile
import tempfile
from pathlib import Path
from typing import Any


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json_bytes(value: object) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode("utf-8")


def _safe_relative(value: str) -> Path:
    path = Path(value)
    if (
        not value
        or path.is_absolute()
        or "\\" in value
        or any(part in {"", ".", ".."} for part in path.parts)
    ):
        raise ValueError(f"Unsafe bundled runtime path: {value!r}")
    return path


def _copy_file(source: Path, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    if _sha256(source) != _sha256(target):
        raise ValueError(f"Runtime copy changed bytes: {source}")


def _copy_web_modules(source: Path, target: Path) -> int:
    copied = 0
    for path in sorted(source.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix == ".pyc":
            continue
        _copy_file(path, target / path.relative_to(source))
        copied += 1
    return copied


def _copy_unified_sources(source: Path, target: Path) -> int:
    copied = 0
    if not source.is_dir():
        raise FileNotFoundError(source)
    for path in sorted(source.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix in {".pyc", ".pyo"}:
            continue
        _copy_file(path, target / path.relative_to(source))
        copied += 1
    return copied


def _copy_web_support(source: Path, target: Path) -> int:
    copied = 0
    if not source.is_dir():
        raise FileNotFoundError(source)
    for path in sorted(source.rglob("*")):
        if (
            not path.is_file()
            or "__pycache__" in path.parts
            or ".snakemake" in path.parts
            or path.suffix in {".pyc", ".pyo"}
        ):
            continue
        _copy_file(path, target / path.relative_to(source))
        copied += 1
    return copied


def _write_motif_resources_archive(source: Path, target: Path) -> int:
    """Package the read-only motif catalogue and libraries reproducibly."""
    if not source.is_dir():
        raise FileNotFoundError(source)
    files = sorted(
        path
        for path in source.rglob("*")
        if path.is_file()
        and (
            path.relative_to(source).as_posix() == "catalog.json"
            or path.relative_to(source).parts[0] == "libraries"
        )
    )
    if not files or not (source / "catalog.json").is_file():
        raise ValueError("Motif resources require catalog.json and library files")
    target.parent.mkdir(parents=True, exist_ok=True)
    with (
        target.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed,
        tarfile.open(fileobj=compressed, mode="w", format=tarfile.PAX_FORMAT) as archive,
    ):
        for path in files:
            relative = path.relative_to(source).as_posix()
            info = tarfile.TarInfo(relative)
            info.size = path.stat().st_size
            info.mode = 0o644
            info.mtime = 0
            info.uid = 0
            info.gid = 0
            info.uname = ""
            info.gname = ""
            with path.open("rb") as stream:
                archive.addfile(info, stream)
    return len(files)


def _write_scientific_package_init(destination: Path) -> None:
    """Avoid importing the Web application and its service dependencies."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        '"""Scientific GlycoRNA modules bundled for standalone execution."""\n',
        encoding="utf-8",
    )


def _copy_template(
    source: Path,
    target: Path,
) -> tuple[str, int, list[dict[str, object]]]:
    provenance_path = source / "snapshot-provenance.json"
    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    payload = provenance.get("payload")
    if payload is None and isinstance(provenance.get("files"), list):
        payload = []
        seen: set[str] = set()
        for row in provenance["files"]:
            if not isinstance(row, dict) or not isinstance(row.get("snapshot"), str):
                raise ValueError(f"Legacy template file row is malformed: {source}")
            relative = _safe_relative(row["snapshot"])
            path = source / relative
            if not path.is_file():
                raise FileNotFoundError(path)
            payload.append(
                {
                    "path": relative.as_posix(),
                    "bytes": path.stat().st_size,
                    "executable": bool(path.stat().st_mode & 0o111),
                    "sha256": _sha256(path),
                }
            )
            seen.add(relative.as_posix())
        samples = source / "main/config/samples.tsv"
        if "main/config/samples.tsv" not in seen:
            payload.append(
                {
                    "path": "main/config/samples.tsv",
                    "bytes": samples.stat().st_size,
                    "executable": bool(samples.stat().st_mode & 0o111),
                    "sha256": _sha256(samples),
                }
            )
        provenance["schema_version"] = 2
    if not isinstance(payload, list):
        raise ValueError(f"Template has no sealed payload: {source}")

    included: list[dict[str, Any]] = []
    external: list[dict[str, object]] = []
    for row in payload:
        if not isinstance(row, dict) or not isinstance(row.get("path"), str):
            raise ValueError(f"Template payload row is malformed: {source}")
        relative = _safe_relative(row["path"])
        source_file = source / relative
        if not source_file.is_file():
            raise FileNotFoundError(source_file)
        if relative.parts and relative.parts[0] == "software":
            external.append(
                {
                    "path": relative.as_posix(),
                    "bytes": source_file.stat().st_size,
                    "executable": bool(source_file.stat().st_mode & 0o111),
                    "sha256": _sha256(source_file),
                    "reason": "Platform native artifact prepared by the bootstrap layer",
                }
            )
            continue
        _copy_file(source_file, target / relative)
        included.append(row)

    generated = dict(provenance)
    generated["payload"] = included
    if external:
        generated["external_payload"] = external
    target.mkdir(parents=True, exist_ok=True)
    staged_provenance = target / "snapshot-provenance.json"
    staged_provenance.write_bytes(_json_bytes(generated))
    return _sha256(staged_provenance), len(included), external


def _copy_registry(
    unified_root: Path,
    registry_directory: Path,
    target_unified: Path,
    target_registry: Path,
) -> tuple[dict[str, object], dict[str, list[dict[str, object]]]]:
    registry = json.loads((registry_directory / "registry.json").read_text(encoding="utf-8"))
    complete = json.loads((registry_directory / "complete.json").read_text(encoding="utf-8"))
    rows = registry.get("workflows")
    if not isinstance(rows, list) or len(rows) != 12:
        raise ValueError("Selected registry does not contain the twelve unified workflows")

    external: dict[str, list[dict[str, object]]] = {}
    staged: set[str] = set()
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError("Unified registry workflow row is malformed")
        pipeline_id = row.get("pipeline_id")
        if not isinstance(pipeline_id, str):
            raise ValueError("Unified registry workflow has no pipeline ID")
        for field in ("delivery_template", "execution_template"):
            binding = row.get(field)
            if not isinstance(binding, dict) or not isinstance(binding.get("path"), str):
                raise ValueError(f"{pipeline_id}:{field} is malformed")
            relative = _safe_relative(binding["path"])
            if relative.as_posix() in staged:
                continue
            source = unified_root / relative
            provenance_sha, payload_files, omitted = _copy_template(
                source,
                target_unified / relative,
            )
            binding["provenance_sha256"] = provenance_sha
            binding["payload_files"] = payload_files
            staged.add(relative.as_posix())
            if omitted:
                external[relative.as_posix()] = omitted

    registry_bytes = _json_bytes(registry)
    target_registry.mkdir(parents=True, exist_ok=True)
    (target_registry / "registry.json").write_bytes(registry_bytes)
    complete["registry_sha256"] = hashlib.sha256(registry_bytes).hexdigest()
    (target_registry / "complete.json").write_bytes(_json_bytes(complete))
    for name in ("launch.json",):
        source = registry_directory / name
        if source.is_file():
            _copy_file(source, target_registry / name)
    return registry, external


def _inventory(root: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for path in sorted(root.rglob("*")):
        relative = path.relative_to(root).as_posix()
        if (
            path.is_file()
            and path.name != "manifest.json"
            and relative not in {"registry/registry.json", "registry/complete.json"}
        ):
            result[relative] = _sha256(path)
    return result


def sync(
    *,
    project_root: Path,
    webserver_module_root: Path,
    unified_root: Path,
    registry_directory: Path,
    destination: Path,
) -> None:
    project_root = project_root.resolve()
    destination = destination.resolve()
    allowed = (project_root / "src" / "glycornascout").resolve()
    if not destination.is_relative_to(allowed):
        raise ValueError("Runtime destination must stay inside the package resources")

    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f".{destination.name}.", dir=destination.parent))
    try:
        web_count = _copy_web_modules(
            webserver_module_root,
            temporary / "web/glycoserver",
        )
        web_root = webserver_module_root.parent
        _write_scientific_package_init(temporary / "web/glycoserver/__init__.py")
        workflow_count = _copy_web_support(
            web_root / "workflow",
            temporary / "web/workflow",
        )
        support_paths = (
            ("config", web_root / "config", temporary / "web/config"),
            ("scripts", web_root / "scripts", temporary / "web/scripts"),
            (
                "rna_modifications",
                web_root / "runtime/rna-modifications",
                temporary / "web/runtime/rna-modifications",
            ),
            (
                "workflow_identities",
                web_root / "quasar-project/src/utils/workflow-public-identities.json",
                temporary / "web/quasar-project/src/utils/workflow-public-identities.json",
            ),
        )
        support_counts: dict[str, int] = {}
        for name, source, target in support_paths:
            if source.is_dir():
                copied = _copy_web_support(source, target)
            elif source.is_file():
                _copy_file(source, target)
                copied = 1
            else:
                raise FileNotFoundError(source)
            support_counts[name] = copied
        support_counts["motif_resources_archive_files"] = _write_motif_resources_archive(
            web_root / "runtime/motif-resources",
            temporary / "web/runtime/motif-resources.tar.gz",
        )
        unified_count = _copy_unified_sources(
            unified_root / "03-workflow-templates/main/src",
            temporary / "unified/03-workflow-templates/main/src",
        )
        inventory_source = unified_root / "03-workflow-templates/main/config/workflows.json"
        if not inventory_source.is_file():
            raise FileNotFoundError(inventory_source)
        _copy_file(
            inventory_source,
            temporary / "unified/03-workflow-templates/main/config/workflows.json",
        )
        registry, external = _copy_registry(
            unified_root,
            registry_directory,
            temporary / "unified",
            temporary / "registry",
        )
        manifest = {
            "schema_version": 1,
            "reference_snapshot": registry.get("reference_snapshot"),
            "source_roots": {
                "web_modules": str(webserver_module_root.resolve()),
                "unified_root": str(unified_root.resolve()),
                "registry_directory": str(registry_directory.resolve()),
            },
            "copied_files": {
                "web_modules": web_count,
                "workflow_support_files": workflow_count,
                "web_support_files": support_counts,
                "unified_helper_files": unified_count + 1,
                "registry_workflows": 12,
            },
            "external_payload": external,
            "files": _inventory(temporary),
        }
        (temporary / "manifest.json").write_bytes(_json_bytes(manifest))

        if destination.exists():
            resolved = destination.resolve()
            if not resolved.is_relative_to(allowed):
                raise ValueError("Refusing to replace a runtime outside the package")
            shutil.rmtree(resolved)
        temporary.replace(destination)
    except Exception:
        shutil.rmtree(temporary, ignore_errors=True)
        raise


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument(
        "--webserver-module-root",
        type=Path,
        required=True,
        help="Directory containing the glycoserver package.",
    )
    parser.add_argument("--unified-root", type=Path, required=True)
    parser.add_argument("--registry-directory", type=Path, required=True)
    parser.add_argument("--destination", type=Path)
    args = parser.parse_args()
    destination = args.destination or (
        args.project_root / "src/glycornascout/resources/native-runtime"
    )
    sync(
        project_root=args.project_root,
        webserver_module_root=args.webserver_module_root,
        unified_root=args.unified_root,
        registry_directory=args.registry_directory,
        destination=destination,
    )


if __name__ == "__main__":
    main()
