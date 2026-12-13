#!/usr/bin/env python
"""Convert author TMM effective library sizes to fixed norm factors.

The author count matrix has a different RNA composition from the reproduced
author-shared matrix (notably the rRNA/snoRNA counts removed by the XS
filter).  For a fair DE comparison we transplant the author's effective
library size, ``lib.size * norm.factor``, onto the reproduced matrix:

    norm_factor(sample) = author_effective(author_column) / reproduced_lib_size

Usage:
  make-author-norm-factors.py --author-tmm FILE --column-map FILE \
      --model-summary FILE --out FILE
"""
from __future__ import annotations

import argparse
import csv
import sys


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--author-tmm", required=True)
    ap.add_argument("--column-map", required=True)
    ap.add_argument("--model-summary", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    author = {row["sample"]: row for row in read_table(args.author_tmm)}
    model = {row["sample"]: row for row in read_table(args.model_summary)}
    rows = []
    for row in read_table(args.column_map):
        sample = row["sample"]
        author_col = row["author_column"]
        if author_col not in author or sample not in model:
            raise SystemExit(f"missing {author_col!r} or {sample!r}")
        effective = float(author[author_col]["lib_size"]) * float(
            author[author_col]["norm_factor"]
        )
        lib_size = int(model[sample]["lib_size"])
        rows.append(
            {
                "sample": sample,
                "norm_factor": effective / lib_size,
                "note": (
                    f"author {author_col} effective {effective:.0f} / "
                    f"reproduced lib {lib_size}"
                ),
            }
        )

    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sample", "norm_factor", "note"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {args.out}: {len(rows)} samples")
    return 0


if __name__ == "__main__":
    sys.exit(main())
