#!/usr/bin/env python3
# Purpose: Freeze upstream source metadata and content digests into a reproducible lock
# Created: 2026-12-12
# Creator: Quasimodo
# Last modified: 2026-12-12
"""Generate the packaged reference-source lock from an immutable upstream cache."""

from __future__ import annotations

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

CONFIGURATION_FILES = (
    "sources.json",
    "rfam-sources.json",
    "ncbi-gene-sources.json",
    "cell24-precursor-sources.json",
    "species.json",
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _canonical_page_sha256(path: Path) -> tuple[str, int]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    encoded = json.dumps(
        payload,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest(), len(encoded)


def _source_rows(config_root: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for name in (
        "sources.json",
        "rfam-sources.json",
        "ncbi-gene-sources.json",
        "cell24-precursor-sources.json",
    ):
        payload = json.loads((config_root / name).read_text(encoding="utf-8"))
        rows.extend(payload["sources"])
    return rows


def _hash_rows(rows: list[dict[str, Any]], source_root: Path) -> dict[str, dict[str, Any]]:
    indexed = {str(row["id"]): row for row in rows}
    if len(indexed) != len(rows):
        raise ValueError("source configuration contains duplicate source IDs")
    paths = {identifier: source_root / str(row["path"]) for identifier, row in indexed.items()}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise ValueError("source cache is missing files: " + ", ".join(missing[:10]))

    result: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        futures = {pool.submit(_sha256, path): identifier for identifier, path in paths.items()}
        for future in as_completed(futures):
            identifier = futures[future]
            row = indexed[identifier]
            digest = future.result()
            declared = str(row.get("sha256") or "").casefold()
            if declared and declared != digest:
                raise ValueError(f"declared checksum differs for {identifier}")
            record: dict[str, Any] = {
                "sha256": digest,
                "filename": Path(str(row["path"])).name,
                "path": str(row["path"]),
                "format": row.get("format", ""),
                "database": row.get("database", ""),
                "release": row.get("release", ""),
                "assembly": row.get("assembly", ""),
                "accession": row.get("accession", ""),
                "species": row.get("species", ""),
                "role": row.get("role", ""),
            }
            result[identifier] = {key: value for key, value in record.items() if value != ""}
    return result


def _rpal_snapshots(root: Path) -> dict[str, dict[str, Any]]:
    snapshots: dict[str, dict[str, Any]] = {}
    for directory in sorted(path for path in root.iterdir() if path.is_dir()):
        complete = directory / "complete.json"
        if not complete.is_file():
            continue
        payload = json.loads(complete.read_text(encoding="utf-8"))
        identity = payload.get("identity")
        artifacts = payload.get("artifacts")
        if not isinstance(identity, dict) or not isinstance(artifacts, dict):
            raise ValueError(f"invalid rPAL snapshot: {complete}")
        pages: list[dict[str, Any]] = []
        for name, artifact in sorted(artifacts.items()):
            if not isinstance(name, str) or not name.startswith("ebi-") or name == "complete.json":
                continue
            if not isinstance(artifact, dict):
                raise ValueError(f"invalid artifact record: {complete}/{name}")
            page_path = directory / name
            if not page_path.is_file():
                raise ValueError(f"rPAL snapshot page is missing: {page_path}")
            canonical_sha, canonical_bytes = _canonical_page_sha256(page_path)
            pages.append(
                {
                    "file": name,
                    "url": artifact.get("url", ""),
                    "sha256": str(artifact.get("sha256") or ""),
                    "canonical_sha256": canonical_sha,
                    "canonical_bytes": canonical_bytes,
                }
            )
        if not pages:
            raise ValueError(f"rPAL snapshot has no pages: {complete}")
        snapshots[str(identity["species"])] = {
            "snapshot": "ebi-2026-11-07-v1",
            "revision": identity.get("revision", ""),
            "taxid": identity.get("taxid"),
            "query": identity.get("query", ""),
            "fields": identity.get("fields", ""),
            "records": int(payload["records"]),
            "page_count": len(pages),
            "pages": pages,
        }
    return snapshots


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config-root", required=True, type=Path)
    parser.add_argument("--source-root", required=True, type=Path)
    parser.add_argument("--rpal-root", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    config_root = args.config_root.resolve()
    source_root = args.source_root.resolve()
    sources_meta = json.loads((config_root / "sources.json").read_text(encoding="utf-8"))
    rows = _source_rows(config_root)
    sources = _hash_rows(rows, source_root)
    rfam = json.loads((config_root / "rfam-sources.json").read_text(encoding="utf-8"))
    family_rows = {
        identifier: record
        for identifier, record in sources.items()
        if identifier.startswith("rfam-RF")
    }
    expected_families = int(rfam.get("families", 0))
    if len(family_rows) != expected_families:
        raise ValueError(
            f"Rfam family count differs: expected {expected_families}, got {len(family_rows)}"
        )
    payload = {
        "schema_version": 2,
        "source_snapshot": sources_meta.get("snapshot", ""),
        "verification_date": sources_meta.get("verification_date", ""),
        "configuration": {name: _sha256(config_root / name) for name in CONFIGURATION_FILES},
        "policy": {
            "static_sources": "sha256-fixed",
            "dynamic_rpal": "immutable-pages+canonical-page-sha256",
            "missing_digest": "fail-closed",
        },
        "rfam": {
            "release": rfam.get("release", ""),
            "index_url": rfam.get("index_url", ""),
            "index_sha256": rfam.get("index_sha256", ""),
            "families": {record["filename"]: record["sha256"] for record in family_rows.values()},
        },
        "sources": sources,
        "dynamic_sources": {"rnacentral-metadata-pages": _rpal_snapshots(args.rpal_root.resolve())},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
