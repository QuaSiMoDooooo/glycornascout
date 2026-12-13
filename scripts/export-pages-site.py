#!/usr/bin/env python3
# Purpose: Export the Mike data branch into a secure GitHub Pages deployment artifact
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Export a Git documentation branch without retaining repository metadata."""

from __future__ import annotations

import argparse
import io
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]


class PagesExportError(RuntimeError):
    """Report an unsafe or incomplete Pages artifact."""


def _member_path(member: tarfile.TarInfo) -> PurePosixPath:
    path = PurePosixPath(member.name)
    if path.is_absolute() or ".." in path.parts or not path.parts:
        raise PagesExportError(f"unsafe archive member: {member.name!r}")
    if not (member.isfile() or member.isdir()):
        raise PagesExportError(
            f"archive member is not a regular file or directory: {member.name!r}"
        )
    return path


def extract_archive(payload: bytes, destination: Path) -> None:
    """Extract regular files and directories while rejecting traversal and links."""
    destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(payload), mode="r:") as archive:
        for member in archive:
            relative = _member_path(member)
            target = destination.joinpath(*relative.parts)
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            stream = archive.extractfile(member)
            if stream is None:
                raise PagesExportError(f"could not read archive member: {member.name!r}")
            target.write_bytes(stream.read())


def _archive(ref: str, *, root: Path) -> bytes:
    completed = subprocess.run(
        ("git", "archive", "--format=tar", ref),
        cwd=root,
        check=False,
        capture_output=True,
    )
    if completed.returncode != 0:
        message = completed.stderr.decode("utf-8", errors="replace").strip()
        raise PagesExportError(f"git archive failed for {ref}: {message}")
    return completed.stdout


def export_ref(ref: str, output: Path, *, root: Path = ROOT) -> None:
    """Materialize one documentation ref as a clean Pages artifact directory."""
    root = root.resolve()
    output = output.resolve()
    try:
        output.relative_to(root)
    except ValueError as error:
        raise PagesExportError(f"Pages output must stay inside {root}: {output}") from error
    output.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(
            prefix=f".{output.name}.",
            dir=output.parent,
        )
    )
    try:
        extract_archive(_archive(ref, root=root), staging)
        for relative in (
            "index.html",
            "versions.json",
            "dev/index.html",
            "0.1.0/index.html",
            "latest/index.html",
            "0.1.0/zh/index.html",
            "latest/zh/index.html",
        ):
            if not (staging / relative).is_file():
                raise PagesExportError(f"Pages artifact is missing {relative}")
        (staging / ".nojekyll").touch()
        if output.exists():
            shutil.rmtree(output)
        staging.replace(output)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--branch", default="gh-pages")
    parser.add_argument("--remote", default="origin")
    parser.add_argument(
        "--revision",
        help="Export this exact commit instead of resolving the remote branch alias.",
    )
    parser.add_argument("--output", type=Path, default=Path(".pages-artifact"))
    args = parser.parse_args(argv)
    if args.revision:
        completed = subprocess.run(
            ("git", "rev-parse", "--verify", f"{args.revision}^{{commit}}"),
            cwd=ROOT,
            check=False,
            capture_output=True,
            text=True,
        )
        if completed.returncode != 0:
            message = completed.stderr.strip()
            raise SystemExit(f"could not resolve Pages revision {args.revision!r}: {message}")
        ref = completed.stdout.strip()
    else:
        completed = subprocess.run(
            ("git", "fetch", args.remote, args.branch),
            cwd=ROOT,
            check=False,
            capture_output=True,
        )
        if completed.returncode != 0:
            message = completed.stderr.decode("utf-8", errors="replace").strip()
            raise SystemExit(f"could not fetch {args.remote}/{args.branch}: {message}")
        ref = f"{args.remote}/{args.branch}"
    export_ref(ref, args.output, root=ROOT)
    print(f"exported Pages artifact {ref} to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
