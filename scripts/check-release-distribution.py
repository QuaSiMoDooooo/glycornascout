#!/usr/bin/env python3
# Purpose: Gate public GitHub Release publication on recorded redistribution evidence
# Created: 2026-12-23
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Check third-party distribution decisions and reject external CISBP-RNA payloads."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import tarfile
import tomllib
import zipfile
from collections.abc import Iterator
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
CONTRACT = Path("contracts/release-distribution.json")
_HISTORICAL_PAGES_RELEASE_PREFIX = "assets/dist/0.1.0/"
_OFFICIAL_CISBP_PWM = re.compile(r"^m[0-9]+_2[.]00[.]txt$", re.IGNORECASE)


class DistributionAuthorizationError(RuntimeError):
    """Report an unresolved third-party redistribution decision."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_contract(root: Path = ROOT) -> dict[str, object]:
    """Load and verify the machine-readable distribution authorization record."""
    path = root / CONTRACT
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict) or payload.get("schema_version") != 1:
        raise DistributionAuthorizationError(f"{path} must be a schema_version=1 object")
    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    if payload.get("version") != project.get("version"):
        raise DistributionAuthorizationError(
            f"{path} version {payload.get('version')!r} does not match package version "
            f"{project.get('version')!r}"
        )
    components = payload.get("components")
    if not isinstance(components, list) or not components:
        raise DistributionAuthorizationError(f"{path} has no component records")
    seen: set[str] = set()
    for component in components:
        if not isinstance(component, dict):
            raise DistributionAuthorizationError(f"{path} has a non-object component")
        identifier = component.get("id")
        status = component.get("status")
        if not isinstance(identifier, str) or not identifier or identifier in seen:
            raise DistributionAuthorizationError(
                f"invalid or duplicate component id: {identifier!r}"
            )
        seen.add(identifier)
        if status not in {"approved", "blocked", "external"}:
            raise DistributionAuthorizationError(
                f"component {identifier} has invalid status {status!r}"
            )
        if status == "approved":
            for field in ("license", "basis"):
                if not isinstance(component.get(field), str) or not component[field].strip():
                    raise DistributionAuthorizationError(
                        f"approved component {identifier} lacks {field}"
                    )
        elif status == "blocked":
            if not isinstance(component.get("decision"), str) or not component["decision"].strip():
                raise DistributionAuthorizationError(
                    f"blocked component {identifier} lacks a required decision"
                )
        else:
            for field in ("license", "basis", "decision"):
                if not isinstance(component.get(field), str) or not component[field].strip():
                    raise DistributionAuthorizationError(
                        f"external component {identifier} lacks {field}"
                    )
            if component.get("redistribution") != "forbidden":
                raise DistributionAuthorizationError(
                    f"external component {identifier} must forbid bundled redistribution"
                )
            previous = component.get("previous_bundled_review")
            if not isinstance(previous, dict) or previous.get("status") != "blocked":
                raise DistributionAuthorizationError(
                    f"external component {identifier} must retain its historical blocked review"
                )
        evidence = component.get("evidence")
        if not isinstance(evidence, list) or not evidence:
            raise DistributionAuthorizationError(f"component {identifier} has no evidence files")
        for relative in evidence:
            if not isinstance(relative, str) or not (root / relative).is_file():
                raise DistributionAuthorizationError(
                    f"component {identifier} evidence file is missing: {relative!r}"
                )
        files = component.get("files", [])
        if status in {"approved", "blocked"} and (not isinstance(files, list) or not files):
            raise DistributionAuthorizationError(f"component {identifier} has no bound files")
        if not isinstance(files, list):
            raise DistributionAuthorizationError(f"component {identifier} has invalid files")
        for record in files:
            if not isinstance(record, dict):
                raise DistributionAuthorizationError(
                    f"component {identifier} has invalid file record"
                )
            relative = record.get("path")
            expected = record.get("sha256")
            if not isinstance(relative, str) or not isinstance(expected, str):
                raise DistributionAuthorizationError(
                    f"component {identifier} file record lacks path or sha256"
                )
            file_path = root / relative
            if not file_path.is_file():
                raise DistributionAuthorizationError(
                    f"component {identifier} file is missing: {relative}"
                )
            if _sha256(file_path) != expected:
                raise DistributionAuthorizationError(
                    f"component {identifier} file digest changed: {relative}"
                )
    return payload


def _normalized_member(name: str) -> str:
    value = name.replace("\\", "/")
    while value.startswith("./"):
        value = value[2:]
    return value


def _forbidden_cisbp_member(name: str) -> bool:
    relative = _normalized_member(name)
    parts = [part for part in PurePosixPath(relative).parts if part not in {"", "."}]
    if not parts:
        return False
    folded = [part.casefold() for part in parts]
    basename = folded[-1]
    if basename == "motif-resources.tar.gz":
        return True
    folded_joined = "/".join(folded)
    if "motif-resources/" in folded_joined:
        return True
    if basename.startswith("rbp_information") and basename.endswith(".txt"):
        return True
    if "pwms" in folded[:-1] and basename.endswith(".txt"):
        return True
    if _OFFICIAL_CISBP_PWM.fullmatch(basename):
        return True
    if ("cisbp-rna" in basename or "cisbprna" in basename) and basename.endswith(
        (".zip", ".tar", ".tar.gz", ".tgz", ".gz")
    ):
        return True
    if basename.endswith(".meme") and (
        "glycornascout/resources" in folded_joined or "motif-resources" in folded
    ):
        return True
    return bool(
        "glycornascout/resources" in folded_joined
        and "libraries" in parts
        and basename.endswith(".json")
    )


def _archive_members(path: Path) -> Iterator[str]:
    if path.suffix in {".whl", ".zip"}:
        with zipfile.ZipFile(path) as archive:
            yield from archive.namelist()
        return
    if path.name.endswith((".tar.gz", ".tgz")):
        with tarfile.open(path, mode="r:gz") as archive:
            for member in archive.getmembers():
                yield member.name
        return
    raise DistributionAuthorizationError(f"unsupported distribution artifact: {path}")


def _historical_pages_assets(payload: dict[str, object]) -> dict[str, str]:
    """Return immutable public Pages files carried forward from an earlier release."""
    components = payload.get("components")
    if not isinstance(components, list):
        raise DistributionAuthorizationError("distribution contract has invalid components")
    historical: dict[str, str] = {}
    for component in components:
        if not isinstance(component, dict):
            continue
        record = component.get("historical_pages_assets")
        if record is None:
            continue
        identifier = component.get("id")
        if component.get("status") != "external":
            raise DistributionAuthorizationError(
                f"component {identifier!r} cannot declare historical Pages assets unless external"
            )
        if not isinstance(record, dict):
            raise DistributionAuthorizationError(
                f"component {identifier!r} has invalid historical_pages_assets"
            )
        basis = record.get("basis")
        if not isinstance(basis, str) or not basis.strip():
            raise DistributionAuthorizationError(
                f"component {identifier!r} historical_pages_assets lacks a basis"
            )
        files = record.get("files")
        if not isinstance(files, list) or not files:
            raise DistributionAuthorizationError(
                f"component {identifier!r} historical_pages_assets lacks a file list"
            )
        for item in files:
            if not isinstance(item, dict):
                raise DistributionAuthorizationError("historical Pages asset record is invalid")
            relative = item.get("path")
            digest = item.get("sha256")
            if not isinstance(relative, str) or not isinstance(digest, str):
                raise DistributionAuthorizationError(
                    "historical Pages asset record lacks path or sha256"
                )
            pure = PurePosixPath(relative)
            if (
                pure.is_absolute()
                or ".." in pure.parts
                or relative != pure.as_posix()
                or not relative.startswith(_HISTORICAL_PAGES_RELEASE_PREFIX)
            ):
                raise DistributionAuthorizationError(
                    f"invalid historical Pages asset path: {relative!r}"
                )
            if re.fullmatch(r"[0-9a-f]{64}", digest) is None:
                raise DistributionAuthorizationError(
                    f"invalid historical Pages asset digest: {relative!r}"
                )
            if relative in historical:
                raise DistributionAuthorizationError(
                    f"duplicate historical Pages asset path: {relative!r}"
                )
            historical[relative] = digest
    return historical


_GENERATED_DIRECTORIES = frozenset(
    {
        ".git",
        ".mypy_cache",
        ".pages-artifact",
        ".pytest_cache",
        ".ruff_cache",
        ".venv",
        "__pycache__",
        "build",
        "dist",
        "node_modules",
        "site",
        "tmp",
        "venv",
    }
)


def _scan_target(
    target: Path,
    *,
    ignore_generated: bool = False,
    historical_pages_assets: dict[str, str] | None = None,
) -> list[str]:
    if not target.exists():
        return []
    if target.is_file():
        return [name for name in _archive_members(target) if _forbidden_cisbp_member(name)]
    if target.is_dir():
        findings: list[str] = []
        for current, directories, filenames in os.walk(target, followlinks=False):
            current_path = Path(current)
            if ignore_generated:
                directories[:] = [
                    name
                    for name in sorted(directories)
                    if name not in _GENERATED_DIRECTORIES and not name.endswith(".egg-info")
                ]
            else:
                directories.sort()
            for filename in sorted(filenames):
                path = current_path / filename
                if path.is_symlink() or not path.is_file():
                    continue
                relative = path.relative_to(target).as_posix()
                if historical_pages_assets is not None and relative in historical_pages_assets:
                    if _sha256(path) != historical_pages_assets[relative]:
                        raise DistributionAuthorizationError(
                            f"historical Pages asset changed: {relative}"
                        )
                    continue
                if _forbidden_cisbp_member(relative):
                    findings.append(relative)
                    continue
                if path.name.endswith((".whl", ".zip", ".tar.gz", ".tgz")):
                    findings.extend(
                        f"{relative}!{member}"
                        for member in _archive_members(path)
                        if _forbidden_cisbp_member(member)
                    )
        return findings
    raise DistributionAuthorizationError(
        f"distribution target is not a file or directory: {target}"
    )


def _external_payload_violations(
    *,
    root: Path,
    dist: Path | None,
    site: Path | None,
    historical_pages_assets: dict[str, str],
) -> list[str]:
    targets: list[tuple[str, Path]] = []
    if root.is_dir():
        targets.append(("candidate source tree", root))
    package_resources = root / "src/glycornascout/resources"
    if package_resources.is_dir():
        targets.append(("package resources", package_resources))
    if dist is not None:
        targets.append(("distribution output", dist))
    if site is not None:
        targets.append(("documentation site", site))
    violations: list[str] = []
    for label, target in targets:
        findings = _scan_target(
            target,
            ignore_generated=label == "candidate source tree",
            historical_pages_assets=historical_pages_assets
            if label == "documentation site"
            else None,
        )
        for finding in findings:
            violations.append(f"{label} contains forbidden external CISBP-RNA payload: {finding}")
    return violations


def enforce(
    mode: str,
    *,
    root: Path = ROOT,
    dist: Path | None = None,
    site: Path | None = None,
) -> dict[str, object]:
    """Reject blocked components and any bundled external motif payload."""
    payload = load_contract(root)
    components = payload["components"]
    blocked = [
        component
        for component in components
        if isinstance(component, dict) and component.get("status") == "blocked"
    ]
    external = [
        component
        for component in components
        if isinstance(component, dict) and component.get("status") == "external"
    ]
    if mode == "publish" and blocked:
        details = "; ".join(
            f"{item['id']}: {item['decision']}" for item in blocked if isinstance(item, dict)
        )
        raise DistributionAuthorizationError(f"public release is blocked: {details}")
    historical_pages_assets = _historical_pages_assets(payload)
    violations = _external_payload_violations(
        root=root,
        dist=dist,
        site=site,
        historical_pages_assets=historical_pages_assets,
    )
    if violations:
        raise DistributionAuthorizationError("; ".join(violations))
    return {
        "mode": mode,
        "components": len(components),
        "blocked": [item["id"] for item in blocked if isinstance(item, dict)],
        "external": [item["id"] for item in external if isinstance(item, dict)],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--mode", choices=("staging", "publish"), default="staging")
    parser.add_argument("--dist", type=Path, help="Distribution directory or archive to scan")
    parser.add_argument("--site", type=Path, help="Rendered documentation site to scan")
    args = parser.parse_args(argv)
    try:
        result = enforce(
            args.mode,
            root=args.root.resolve(),
            dist=args.dist.resolve() if args.dist is not None else None,
            site=args.site.resolve() if args.site is not None else None,
        )
    except (
        OSError,
        ValueError,
        tarfile.TarError,
        zipfile.BadZipFile,
        DistributionAuthorizationError,
    ) as error:
        print(f"distribution authorization check failed: {error}")
        return 1
    blocked = ", ".join(str(item) for item in result["blocked"]) or "none"
    external = ", ".join(str(item) for item in result["external"]) or "none"
    print(
        f"checked {result['components']} distribution components in {result['mode']} mode; "
        f"blocked={blocked}; external={external}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
