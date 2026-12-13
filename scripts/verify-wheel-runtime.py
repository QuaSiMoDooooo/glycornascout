#!/usr/bin/env python3
# Purpose: Verify every manifest-backed runtime file and platform label in a built wheel
# Created: 2026-12-12
# Creator: Quasimodo
# Last modified: 2026-12-12
"""Verify bundled runtime completeness and integrity in built wheels."""

from __future__ import annotations

import argparse
from pathlib import Path

from glycornascout.distribution import verify_wheel_runtime


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("wheels", nargs="+", type=Path)
    args = parser.parse_args()
    for wheel in args.wheels:
        result = verify_wheel_runtime(wheel)
        print(
            f"verified={result.wheel.name} "
            f"runtime_files={result.runtime_files} "
            f"native_environments={result.native_environments} "
            f"manifest_sha256={result.manifest_sha256} "
            f"wheel_tag={result.wheel_tag} "
            f"root_is_purelib={str(result.root_is_purelib).lower()} "
            f"elf_files={result.elf_files} "
            f"max_glibc={result.max_glibc}"
        )


if __name__ == "__main__":
    main()
