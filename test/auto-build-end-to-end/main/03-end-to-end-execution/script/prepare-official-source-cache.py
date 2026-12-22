#!/usr/bin/env python3
"""Purpose: Download pinned official sources with resume and emit a local-source YAML.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import yaml


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def download(
    url: str,
    target: Path,
    expected_sha256: str,
    *,
    max_outer_attempts: int = 20,
) -> dict[str, Any]:
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_file():
        observed = sha256(target)
        if observed != expected_sha256:
            raise RuntimeError(
                f"Existing file hash mismatch for {target.name}: "
                f"expected {expected_sha256}, observed {observed}"
            )
        return {
            "status": "reused",
            "bytes": target.stat().st_size,
            "sha256": observed,
            "attempts": 0,
        }
    partial = target.with_name(f".{target.name}.part")
    tool = shutil.which("aria2c")
    if tool is None:
        raise RuntimeError("aria2c is required for resumable official-source downloads")
    for attempt in range(1, max_outer_attempts + 1):
        command = [
            tool,
            "--continue=true",
            "--allow-overwrite=true",
            "--auto-file-renaming=false",
            "--max-connection-per-server=2",
            "--split=2",
            "--min-split-size=64M",
            "--max-tries=10",
            "--retry-wait=5",
            "--connect-timeout=20",
            "--timeout=60",
            "--summary-interval=60",
            "--console-log-level=notice",
            "--dir",
            str(target.parent),
            "--out",
            partial.name,
            url,
        ]
        completed = subprocess.run(command, check=False)
        if completed.returncode == 0 and partial.is_file():
            observed = sha256(partial)
            if observed != expected_sha256:
                raise RuntimeError(
                    f"SHA-256 mismatch for {target.name}: "
                    f"expected {expected_sha256}, observed {observed}"
                )
            partial.replace(target)
            return {
                "status": "downloaded",
                "bytes": target.stat().st_size,
                "sha256": observed,
                "attempts": attempt,
            }
        print(
            f"[download-retry] {target.name}: outer attempt {attempt} "
            f"exited {completed.returncode}",
            file=sys.stderr,
            flush=True,
        )
    raise RuntimeError(
        f"Failed to download {target.name} after {max_outer_attempts} outer attempts"
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--local-spec", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()

    payload = yaml.safe_load(args.plan.read_text(encoding="utf-8"))
    if not isinstance(payload, dict) or not isinstance(payload.get("sources"), list):
        raise RuntimeError("Source plan must contain a sources list")
    records: list[dict[str, Any]] = []
    local_sources: list[dict[str, Any]] = []
    for source in payload["sources"]:
        if not isinstance(source, dict):
            raise RuntimeError("Source plan row must be an object")
        filename = str(source["filenames"][0])
        url = str(source["urls"][0])
        expected = str(source["sha256"]).casefold()
        target = args.cache_dir / filename
        print(f"[download] {source['source_id']} -> {target}", flush=True)
        result = download(url, target, expected)
        record = {
            "source_id": source["source_id"],
            "url": url,
            "filename": filename,
            "local_path": str(target),
            **result,
        }
        records.append(record)
        updated = dict(source)
        updated["provider"] = "local"
        updated["local_source"] = str(target)
        local_sources.append(updated)

    local_payload = dict(payload)
    local_payload["sources"] = local_sources
    args.local_spec.parent.mkdir(parents=True, exist_ok=True)
    args.local_spec.write_text(
        yaml.safe_dump(local_payload, sort_keys=False),
        encoding="utf-8",
    )
    receipt = {
        "schema_version": 1,
        "plan": str(args.plan),
        "cache_dir": str(args.cache_dir),
        "local_spec": str(args.local_spec),
        "source_count": len(records),
        "sources": records,
    }
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    args.receipt.write_text(
        json.dumps(receipt, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
