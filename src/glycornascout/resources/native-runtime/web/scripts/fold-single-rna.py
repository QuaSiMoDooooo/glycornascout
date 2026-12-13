#!/usr/bin/env python3
# Purpose: Fold one uploaded-reference RNA in an isolated process
# Created: 2026-10-16
# Creator: Quasimodo
# Last modified: 2026-10-16
"""Read one RNA from stdin and write its ViennaRNA structure to a task directory."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from glycoserver.structures import predict_rnafold


def main() -> int:
    if len(sys.argv) != 2:
        raise SystemExit('Usage: fold-single-rna.py OUTPUT_DIRECTORY < RNA_SEQUENCE')
    sequence = sys.stdin.read().strip()
    predict_rnafold(sequence, Path(sys.argv[1]))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
