#!/usr/bin/env python3
# Purpose: Block release publication while repository or package metadata is still a placeholder
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-02
"""Validate release metadata before build, tag or PyPI publication."""

from __future__ import annotations

import argparse
from pathlib import Path

PLACEHOLDERS = (
    "example.invalid",
    "github.com/example/",
    "TO_BE_FILLED_AT_RELEASE",
)
DEFAULT_FILES = (
    "pyproject.toml",
    "CITATION.cff",
    "recipes/meta.yaml",
)


def findings(root: Path, files: tuple[str, ...] = DEFAULT_FILES) -> list[dict[str, object]]:
    """Return placeholder metadata occurrences in release-facing files."""
    result: list[dict[str, object]] = []
    for relative in files:
        path = root / relative
        if not path.is_file():
            result.append({"path": relative, "line": 0, "placeholder": "<missing file>"})
            continue
        for line_number, line in enumerate(
            path.read_text(encoding="utf-8").splitlines(),
            start=1,
        ):
            for placeholder in PLACEHOLDERS:
                if placeholder in line:
                    result.append(
                        {
                            "path": relative,
                            "line": line_number,
                            "placeholder": placeholder,
                        }
                    )
    return result


def main() -> int:
    """Validate release metadata and fail with actionable locations."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    args = parser.parse_args()
    issues = findings(args.root.resolve())
    if not issues:
        print("Release metadata is ready.")
        return 0
    print("Release metadata still contains placeholders:")
    for issue in issues:
        print(f"{issue['path']}:{issue['line']}: {issue['placeholder']}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
