#!/usr/bin/env python
"""Compare the isolated EV(4) outputs with the EV(3) reference run."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path

BASE = Path("/mnt/raid/wutian/project/GlycoRNA_pipeline/tmp")
A = BASE / "ds1017 - 26 NSMB EV(3)"
B = BASE / "ds1017 - 26 NSMB EV(4)"

PATTERNS = [
    "main/02-align-count/data/annotation-locus/*",
    "main/02-align-count/result/position-locus-qc-summary.tsv",
    "main/02-align-count/result/position-locus/*",
    "main/03-differential-compare/result/position-locus-full/*",
    "main/03-differential-compare/result/position-locus-full/comparison/*",
    "main/03-differential-compare/result/position-locus-author-shared/*",
    "main/03-differential-compare/result/position-locus-author-shared/comparison/*",
    "main/03-differential-compare/result/position-locus-author-normalized-shared/*",
    "main/03-differential-compare/result/position-locus-author-normalized-shared/comparison/*",
    "main/03-differential-compare/result/position-locus-reproduction-summary.json",
    "main/config/author-effective-norm-factors-scheme4-locus.tsv",
]


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    files = []
    for pat in PATTERNS:
        files.extend(p for p in B.glob(pat) if p.is_file())
    same, missing, diff = [], [], []
    for b in sorted(files):
        rel = b.relative_to(B)
        a = A / rel
        if not a.exists():
            missing.append(str(rel))
            continue
        if b.suffix == ".json":
            import json
            try:
                same_json = json.load(open(a)) == json.load(open(b))
            except Exception:
                same_json = False
            if same_json:
                same.append(str(rel) + " (json content)")
            else:
                diff.append(str(rel))
        elif sha(a) == sha(b):
            same.append(str(rel))
        else:
            diff.append(str(rel))
    print(f"files compared: {len(files)}")
    print(f"identical: {len(same)}")
    print(f"missing in EV(3): {len(missing)}")
    print(f"different: {len(diff)}")
    for x in missing:
        print("  MISSING", x)
    for x in diff:
        print("  DIFF", x)
    return 0 if not missing and not diff else 1


if __name__ == "__main__":
    raise SystemExit(main())
