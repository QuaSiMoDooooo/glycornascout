#!/usr/bin/env python3
# Purpose: Verify the expanded release and install the RNA modification lookup index
# Created: 2026-11-22
# Creator: Quasimodo
# Last modified: 2026-11-22
"""Index the sealed RNA modification table without copying the source data."""
import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from glycoserver.rna_modifications import DATA, EXPANDED_MANIFEST, build_expanded_index


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, default=EXPANDED_MANIFEST)
    parser.add_argument('--output-directory', type=Path, default=DATA)
    args = parser.parse_args()
    try:
        print(json.dumps(build_expanded_index(args.manifest, args.output_directory), indent=2))
    except (OSError, KeyError, TypeError, ValueError, csv.Error) as error:
        parser.exit(1, f'RNA modification indexing failed: {error}\n')


if __name__ == '__main__':
    main()
