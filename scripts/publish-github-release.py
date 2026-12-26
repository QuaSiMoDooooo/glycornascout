#!/usr/bin/env python3
# Purpose: Publish verified GitHub Release assets without clobbering an existing release
# Created: 2026-12-23
# Creator: Quasimodo
# Last modified: 2026-12-23
"""Stage a draft release, download and verify every asset, then publish it."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any, cast

ROOT = Path(__file__).resolve().parents[1]
PACKAGE_NAME = "glycornascout"
SHA_LINE = re.compile(r"^([0-9a-f]{64})  ([^/]+)$")
RELEASE_PAGE_SIZE = 100
MAX_RELEASE_PAGES = 20


class GitHubReleasePublicationError(RuntimeError):
    """Report an inconsistent release asset or release state."""


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _run_gh(arguments: list[str], *, cwd: Path | None = None) -> str:
    try:
        completed = subprocess.run(
            ["gh", *arguments],
            cwd=cwd,
            check=True,
            text=True,
            capture_output=True,
        )
    except subprocess.CalledProcessError as error:
        detail = (error.stderr or error.stdout or "").strip()
        raise GitHubReleasePublicationError(
            f"gh {' '.join(arguments)} failed with exit code {error.returncode}: {detail}"
        ) from error
    return completed.stdout.strip()


def validate_release_assets(
    assets: Path,
    *,
    tag: str,
    source_commit: str,
) -> dict[str, object]:
    """Return expected asset hashes after checking manifests and source binding."""
    if not assets.is_dir():
        raise GitHubReleasePublicationError(f"release asset directory does not exist: {assets}")
    sums_files = sorted(assets.glob(f"{PACKAGE_NAME}-*-SHA256SUMS"))
    receipts = sorted(assets.glob(f"{PACKAGE_NAME}-*-release-receipt.json"))
    if len(sums_files) != 1 or len(receipts) != 1:
        raise GitHubReleasePublicationError(
            "release assets must contain exactly one SHA256SUMS and one versioned receipt"
        )
    sums_path = sums_files[0]
    receipt_path = receipts[0]
    match = re.fullmatch(rf"{PACKAGE_NAME}-([0-9A-Za-z.+-]+)-SHA256SUMS", sums_path.name)
    if match is None:
        raise GitHubReleasePublicationError(f"invalid checksum filename: {sums_path.name}")
    version = match.group(1)
    if tag != f"v{version}":
        raise GitHubReleasePublicationError(
            f"release tag {tag!r} does not match asset version {version!r}"
        )
    if receipt_path.name != f"{PACKAGE_NAME}-{version}-release-receipt.json":
        raise GitHubReleasePublicationError("release receipt filename does not match the version")

    expected_sums: dict[str, str] = {}
    for line_number, line in enumerate(sums_path.read_text(encoding="ascii").splitlines(), start=1):
        item = SHA_LINE.fullmatch(line)
        if item is None:
            raise GitHubReleasePublicationError(f"malformed SHA256SUMS line {line_number}")
        filename = item.group(2)
        if filename in expected_sums:
            raise GitHubReleasePublicationError(f"duplicate SHA256SUMS entry for {filename}")
        expected_sums[filename] = item.group(1)

    expected_artifacts = {
        f"{PACKAGE_NAME}-{version}-py3-none-manylinux_2_39_x86_64.whl",
        f"{PACKAGE_NAME}-{version}.tar.gz",
    }
    if set(expected_sums) != expected_artifacts:
        raise GitHubReleasePublicationError(
            f"SHA256SUMS lists {sorted(expected_sums)}, expected {sorted(expected_artifacts)}"
        )

    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    if not isinstance(receipt, dict):
        raise GitHubReleasePublicationError("release receipt must be a JSON object")
    if receipt.get("package") != PACKAGE_NAME or receipt.get("version") != version:
        raise GitHubReleasePublicationError("release receipt package or version is invalid")
    if receipt.get("source_commit") != source_commit:
        raise GitHubReleasePublicationError("release receipt source commit does not match")
    receipt_artifacts = receipt.get("artifacts")
    if not isinstance(receipt_artifacts, list) or len(receipt_artifacts) != len(expected_artifacts):
        raise GitHubReleasePublicationError("release receipt has an invalid artifact list")
    receipt_sums: dict[str, str] = {}
    for item in receipt_artifacts:
        if not isinstance(item, dict):
            raise GitHubReleasePublicationError("release receipt contains a non-object artifact")
        filename = item.get("filename")
        digest = item.get("sha256")
        if not isinstance(filename, str) or not isinstance(digest, str):
            raise GitHubReleasePublicationError("release receipt artifact lacks filename or sha256")
        if filename in receipt_sums:
            raise GitHubReleasePublicationError(f"duplicate receipt artifact: {filename}")
        receipt_sums[filename] = digest
    if receipt_sums != expected_sums:
        raise GitHubReleasePublicationError("SHA256SUMS and release receipt disagree")

    expected_files = set(expected_artifacts) | {
        sums_path.name,
        receipt_path.name,
        "RELEASE_NOTES.md",
    }
    actual_files = {path.name for path in assets.iterdir() if path.is_file()}
    if actual_files != expected_files:
        raise GitHubReleasePublicationError(
            f"release asset names are {sorted(actual_files)}, expected {sorted(expected_files)}"
        )
    hashes = {name: _sha256(assets / name) for name in sorted(actual_files)}
    for name, digest in expected_sums.items():
        if hashes[name] != digest:
            raise GitHubReleasePublicationError(f"local artifact digest differs for {name}")
    for name in sorted(actual_files - expected_artifacts):
        if not (assets / name).stat().st_size:
            raise GitHubReleasePublicationError(f"release metadata asset is empty: {name}")
    return {
        "version": version,
        "tag": tag,
        "source_commit": source_commit,
        "hashes": hashes,
    }


def _release_state(repository: str, tag: str) -> dict[str, object] | None:
    """Find one release by tag, including drafts omitted from the tag endpoint."""
    matches: list[dict[str, object]] = []
    for page in range(1, MAX_RELEASE_PAGES + 1):
        output = _run_gh(
            [
                "api",
                f"repos/{repository}/releases?per_page={RELEASE_PAGE_SIZE}&page={page}",
            ]
        )
        try:
            payload = json.loads(output)
        except json.JSONDecodeError as error:
            raise GitHubReleasePublicationError(
                f"GitHub Release list for {repository} is not valid JSON"
            ) from error
        if not isinstance(payload, list) or not all(isinstance(item, dict) for item in payload):
            raise GitHubReleasePublicationError(
                f"GitHub Release list for {repository} is not a JSON object list"
            )
        page_matches = [item for item in payload if item.get("tag_name") == tag]
        matches.extend(page_matches)
        if len(matches) > 1:
            raise GitHubReleasePublicationError(f"multiple GitHub Releases use tag {tag}")
        if len(payload) < RELEASE_PAGE_SIZE:
            break
    if not matches:
        return None
    state = matches[0]
    if state.get("tag_name") != tag:
        raise GitHubReleasePublicationError(f"GitHub Release identity does not match {tag}")
    if not isinstance(state.get("draft"), bool):
        raise GitHubReleasePublicationError("GitHub Release response lacks a boolean draft field")
    if not isinstance(state.get("assets"), list):
        raise GitHubReleasePublicationError("GitHub Release response has no asset list")
    return state


def _download_asset(api_url: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("wb") as stream:
        try:
            completed = subprocess.run(
                ["gh", "api", "-H", "Accept: application/octet-stream", api_url],
                stdout=stream,
                stderr=subprocess.PIPE,
                check=False,
            )
        except OSError as error:
            raise GitHubReleasePublicationError(f"could not download {api_url}: {error}") from error
    if completed.returncode != 0:
        detail = completed.stderr.decode("utf-8", errors="replace").strip()
        raise GitHubReleasePublicationError(f"could not download {api_url}: {detail}")


def _verify_remote_assets(
    *,
    state: dict[str, object],
    expected_hashes: dict[str, str],
) -> set[str]:
    raw_assets = state.get("assets")
    if not isinstance(raw_assets, list):
        raise GitHubReleasePublicationError("GitHub Release response has no asset list")
    by_name: dict[str, dict[str, object]] = {}
    for item in raw_assets:
        if not isinstance(item, dict) or not isinstance(item.get("name"), str):
            raise GitHubReleasePublicationError("GitHub Release asset record is invalid")
        name = item["name"]
        if name in by_name:
            raise GitHubReleasePublicationError(f"duplicate GitHub Release asset: {name}")
        by_name[name] = item
    unexpected = set(by_name) - set(expected_hashes)
    if unexpected:
        raise GitHubReleasePublicationError(
            f"GitHub Release contains unexpected assets: {sorted(unexpected)}"
        )
    with tempfile.TemporaryDirectory(prefix="glycornascout-release-verify-") as temporary:
        for name, item in sorted(by_name.items()):
            url = item.get("url")
            if not isinstance(url, str):
                raise GitHubReleasePublicationError(f"asset {name} has no API URL")
            destination = Path(temporary) / name
            _download_asset(url, destination)
            if _sha256(destination) != expected_hashes[name]:
                raise GitHubReleasePublicationError(f"remote asset digest differs for {name}")
    return set(by_name)


def _enforce_distribution_contract(root: Path, assets: Path) -> None:
    """Run the package's own publication gate before any GitHub API mutation."""
    path = root / "scripts" / "check-release-distribution.py"
    if not path.is_file():
        raise GitHubReleasePublicationError(
            f"release distribution gate is missing from the source tree: {path}"
        )
    spec = importlib.util.spec_from_file_location(
        "glycornascout_release_distribution_gate",
        path,
    )
    if spec is None or spec.loader is None:
        raise GitHubReleasePublicationError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    cast(Any, module).enforce("publish", root=root, dist=assets)


def _require_exact_release_tag(*, root: Path, tag: str, source_commit: str) -> None:
    completed = subprocess.run(
        ["git", "rev-parse", "--verify", f"refs/tags/{tag}^{{commit}}"],
        cwd=root,
        text=True,
        capture_output=True,
        check=False,
    )
    if completed.returncode != 0 or completed.stdout.strip() != source_commit:
        raise GitHubReleasePublicationError(
            f"tag {tag} does not resolve to source commit {source_commit}"
        )


def publish_release(
    *,
    assets: Path,
    tag: str,
    source_commit: str,
    repository: str,
    root: Path = ROOT,
) -> dict[str, object]:
    """Create or reuse a draft, verify it fully, then publish without overwriting."""
    verified = validate_materialized_release(
        root=root,
        assets=assets,
        tag=tag,
        source_commit=source_commit,
    )
    hashes = cast(dict[str, str], verified["hashes"])
    expected_hashes = dict(hashes.items())

    state = _release_state(repository, tag)
    if state is None:
        _run_gh(
            [
                "release",
                "create",
                tag,
                "--draft",
                "--verify-tag",
                "--repo",
                repository,
                "--title",
                f"GlycoRNAScout {tag}",
                "--notes-file",
                str(assets / "RELEASE_NOTES.md"),
            ],
            cwd=root,
        )
        state = _release_state(repository, tag)
        if state is None or state.get("draft") is not True:
            raise GitHubReleasePublicationError("new GitHub Release draft could not be verified")
    if state.get("tag_name") != tag:
        raise GitHubReleasePublicationError("GitHub Release tag identity changed")
    draft = state.get("draft")
    if not isinstance(draft, bool):
        raise GitHubReleasePublicationError("GitHub Release has no valid draft state")

    if not draft:
        complete = _verify_remote_assets(state=state, expected_hashes=expected_hashes)
        if complete != set(expected_hashes):
            raise GitHubReleasePublicationError("published GitHub Release assets are incomplete")
        return {
            "tag": tag,
            "source_commit": source_commit,
            "assets": sorted(expected_hashes),
            "reused_published": True,
        }

    existing = _verify_remote_assets(state=state, expected_hashes=expected_hashes)
    missing = sorted(set(expected_hashes) - existing)
    if missing:
        _run_gh(
            [
                "release",
                "upload",
                tag,
                *[str(assets / name) for name in missing],
                "--repo",
                repository,
            ],
            cwd=root,
        )
    final_draft = _release_state(repository, tag)
    if final_draft is None or final_draft.get("draft") is not True:
        raise GitHubReleasePublicationError("GitHub Release draft disappeared before final check")
    complete = _verify_remote_assets(state=final_draft, expected_hashes=expected_hashes)
    if complete != set(expected_hashes):
        raise GitHubReleasePublicationError(
            f"draft assets are incomplete: {sorted(set(expected_hashes) - complete)}"
        )
    if final_draft.get("tag_name") != tag:
        raise GitHubReleasePublicationError("GitHub Release draft tag identity changed")
    _run_gh(["release", "edit", tag, "--draft=false", "--repo", repository], cwd=root)

    published = _release_state(repository, tag)
    if published is None or published.get("draft") is not False:
        raise GitHubReleasePublicationError("GitHub Release did not become public")
    published_assets = _verify_remote_assets(state=published, expected_hashes=expected_hashes)
    if published_assets != set(expected_hashes):
        raise GitHubReleasePublicationError("published GitHub Release assets are incomplete")
    return {
        "tag": tag,
        "source_commit": source_commit,
        "assets": sorted(expected_hashes),
        "reused_published": False,
    }


def validate_materialized_release(
    *,
    root: Path,
    assets: Path,
    tag: str,
    source_commit: str,
) -> dict[str, object]:
    """Validate downloaded release assets without mutating GitHub state."""
    _enforce_distribution_contract(root, assets)
    verified = validate_release_assets(assets, tag=tag, source_commit=source_commit)
    _require_exact_release_tag(root=root, tag=tag, source_commit=source_commit)
    return verified


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--repository", required=True)
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="validate the materialized asset directory without GitHub API or mutations",
    )
    args = parser.parse_args(argv)
    try:
        if args.validate_only:
            verified = validate_materialized_release(
                root=args.root.resolve(),
                assets=args.assets.resolve(),
                tag=args.tag,
                source_commit=args.source_commit,
            )
            print(
                f"validated GitHub Release {verified['tag']} for {verified['source_commit']}: "
                + ", ".join(sorted(cast(dict[str, str], verified["hashes"])))
            )
            return 0
        result = publish_release(
            assets=args.assets.resolve(),
            tag=args.tag,
            source_commit=args.source_commit,
            repository=args.repository,
            root=args.root.resolve(),
        )
    except (OSError, ValueError, RuntimeError) as error:
        print(f"GitHub Release publication failed: {error}")
        return 1
    action = "verified existing" if result["reused_published"] else "published"
    published_assets = cast(list[str], result["assets"])
    print(
        f"{action} GitHub Release {result['tag']} for {result['source_commit']}: "
        + ", ".join(published_assets)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
