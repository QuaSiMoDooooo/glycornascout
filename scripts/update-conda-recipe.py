#!/usr/bin/env python3
# Purpose: Bind a built source distribution to the Conda recipe URL and checksum
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-02
"""Update the Conda recipe source URL and SHA-256 from one built sdist."""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path
from urllib.parse import urlsplit


def sha256(path: Path) -> str:
    """Hash one release source distribution."""
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_distribution(distribution_dir: Path) -> Path:
    """Return the single matching source archive."""
    candidates = sorted(distribution_dir.glob("glycornascout-*.tar.gz"))
    if len(candidates) != 1:
        raise ValueError(
            f"Expected one glycornascout sdist in {distribution_dir}, found {len(candidates)}"
        )
    return candidates[0]


def update_recipe(recipe: Path, url: str, digest: str) -> None:
    """Replace only source URL and checksum while retaining the Jinja recipe."""
    parsed = urlsplit(url)
    if parsed.scheme != "https" or not parsed.netloc or parsed.username or parsed.password:
        raise ValueError("Conda source URL must be a credential-free HTTPS URL")
    text = recipe.read_text(encoding="utf-8")
    match = re.search(r"(?ms)^source:\s*\n(.*?)(?=^build:)", text)
    if match is None:
        raise ValueError("Conda recipe has no source block before build")
    block = match.group(1)
    block, url_count = re.subn(
        r"(?m)^  url: .*$",
        f"  url: {url}",
        block,
        count=1,
    )
    block, sha_count = re.subn(
        r"(?m)^  sha256: .*$",
        f"  sha256: {digest}",
        block,
        count=1,
    )
    if url_count != 1 or sha_count != 1:
        raise ValueError("Conda source block must contain one URL and one SHA-256 field")
    updated = text[: match.start(1)] + block + text[match.end(1) :]
    temporary = recipe.with_suffix(recipe.suffix + ".part")
    temporary.write_text(updated, encoding="utf-8")
    temporary.replace(recipe)


def main() -> int:
    """Update a recipe from the current release build."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dist", type=Path, default=Path("dist"))
    parser.add_argument("--recipe", type=Path, default=Path("recipes/meta.yaml"))
    parser.add_argument("--url", required=True)
    args = parser.parse_args()
    archive = source_distribution(args.dist)
    digest = sha256(archive)
    update_recipe(args.recipe, args.url, digest)
    print(f"{archive}\n{args.url}\nsha256:{digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
