#!/usr/bin/env python3
"""Purpose: Stream the first N paired records from public FASTQ URLs into local gzip files.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import Request, urlopen


def _stream_prefix(url: str, destination: Path, records: int) -> dict[str, object]:
    destination.parent.mkdir(parents=True, exist_ok=True)
    partial = destination.with_name(f".{destination.name}.part")
    digest = hashlib.sha256()
    lines = records * 4
    with urlopen(Request(url, headers={"User-Agent": "GlycoRNAScout-e2e/1"}), timeout=120) as response:
        with gzip.GzipFile(fileobj=response) as source:
            with partial.open("wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as target:
                    for index in range(lines):
                        line = source.readline()
                        if not line:
                            raise RuntimeError(
                                f"{url}: ended after {index} lines before {lines} requested"
                            )
                        target.write(line)
                        digest.update(line)
    partial.replace(destination)
    return {
        "url": url,
        "records": records,
        "path": str(destination),
        "bytes": destination.stat().st_size,
        "uncompressed_sha256": digest.hexdigest(),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--r1-url", required=True)
    parser.add_argument("--r2-url", required=True)
    parser.add_argument("--records", type=int, required=True)
    parser.add_argument("--r1-out", type=Path, required=True)
    parser.add_argument("--r2-out", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    receipt = {
        "schema_version": 1,
        "records": args.records,
        "r1": _stream_prefix(args.r1_url, args.r1_out, args.records),
        "r2": _stream_prefix(args.r2_url, args.r2_out, args.records),
    }
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    args.receipt.write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
