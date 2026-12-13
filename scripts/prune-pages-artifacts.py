#!/usr/bin/env python3
# Purpose: Remove stale Pages artifacts before a workflow attempt uploads its own
# Created: 2026-12-13
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Remove stale Pages artifacts before a workflow attempt uploads its own."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from collections.abc import Sequence
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

API_ROOT = "https://api.github.com"
PAGES_ARTIFACT_NAME = "github-pages"


class PagesArtifactPruneError(RuntimeError):
    """Raised when the Pages artifact cannot be made unique."""


def _api_request(
    method: str,
    url: str,
    *,
    token: str,
    timeout_seconds: float = 30,
) -> dict[str, Any]:
    request = Request(
        url,
        method=method,
        headers={
            "Accept": "application/vnd.github+json",
            "Authorization": f"Bearer {token}",
            "X-GitHub-Api-Version": "2022-11-28",
        },
    )
    try:
        with urlopen(request, timeout=timeout_seconds) as response:
            payload = response.read()
    except HTTPError as error:
        if method == "DELETE" and error.code == 404:
            return {}
        detail = error.read().decode("utf-8", errors="replace")
        raise PagesArtifactPruneError(
            f"GitHub API {method} {url} failed with HTTP {error.code}: {detail}"
        ) from error
    except URLError as error:
        raise PagesArtifactPruneError(
            f"GitHub API {method} {url} failed: {error.reason}"
        ) from error
    if not payload:
        return {}
    try:
        decoded = json.loads(payload)
    except json.JSONDecodeError as error:
        raise PagesArtifactPruneError(f"GitHub API {method} {url} returned invalid JSON") from error
    if not isinstance(decoded, dict):
        raise PagesArtifactPruneError(f"GitHub API {method} {url} returned a non-object payload")
    return decoded


def list_artifacts(
    *,
    repository: str,
    run_id: str,
    token: str,
) -> list[dict[str, Any]]:
    artifacts: list[dict[str, Any]] = []
    page = 1
    while True:
        payload = _api_request(
            "GET",
            (
                f"{API_ROOT}/repos/{repository}/actions/runs/{run_id}/artifacts"
                f"?per_page=100&page={page}"
            ),
            token=token,
        )
        page_artifacts = payload.get("artifacts")
        total_count = payload.get("total_count")
        if not isinstance(page_artifacts, list) or not isinstance(total_count, int):
            raise PagesArtifactPruneError(
                "GitHub artifacts response is missing artifacts or total_count"
            )
        artifacts.extend(item for item in page_artifacts if isinstance(item, dict))
        if not page_artifacts or len(artifacts) >= total_count:
            return artifacts
        page += 1


def delete_artifact(
    *,
    repository: str,
    artifact_id: int,
    token: str,
) -> None:
    _api_request(
        "DELETE",
        (f"{API_ROOT}/repos/{repository}/actions/artifacts/{artifact_id}"),
        token=token,
    )


def prune_artifact_name(
    *,
    repository: str,
    run_id: str,
    token: str,
    name: str = PAGES_ARTIFACT_NAME,
    max_attempts: int = 20,
    poll_interval_seconds: float = 0.5,
) -> list[int]:
    if max_attempts < 1:
        raise ValueError("max_attempts must be positive")
    deleted: list[int] = []
    for attempt in range(max_attempts):
        artifacts = list_artifacts(
            repository=repository,
            run_id=run_id,
            token=token,
        )
        matching = [
            artifact
            for artifact in artifacts
            if artifact.get("name") == name and isinstance(artifact.get("id"), int)
        ]
        if not matching:
            return deleted
        for artifact in matching:
            artifact_id = artifact["id"]
            assert isinstance(artifact_id, int)
            delete_artifact(
                repository=repository,
                artifact_id=artifact_id,
                token=token,
            )
            if artifact_id not in deleted:
                deleted.append(artifact_id)
        if attempt + 1 < max_attempts:
            time.sleep(poll_interval_seconds)
    raise PagesArtifactPruneError(f"artifact {name!r} still exists after {max_attempts} attempts")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Delete stale github-pages artifacts from the current run."
    )
    parser.add_argument(
        "--repository",
        default=os.environ.get("GITHUB_REPOSITORY"),
        help="owner/repository; defaults to GITHUB_REPOSITORY",
    )
    parser.add_argument(
        "--run-id",
        default=os.environ.get("GITHUB_RUN_ID"),
        help="workflow run ID; defaults to GITHUB_RUN_ID",
    )
    parser.add_argument(
        "--name",
        default=PAGES_ARTIFACT_NAME,
        help="artifact name to remove (default: github-pages)",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    arguments = _parser().parse_args(argv)
    repository = arguments.repository
    run_id = arguments.run_id
    token = os.environ.get("GITHUB_TOKEN")
    try:
        if not repository:
            raise PagesArtifactPruneError("GITHUB_REPOSITORY or --repository is required")
        if not run_id:
            raise PagesArtifactPruneError("GITHUB_RUN_ID or --run-id is required")
        if not token:
            raise PagesArtifactPruneError("GITHUB_TOKEN is required")
        deleted = prune_artifact_name(
            repository=repository,
            run_id=run_id,
            token=token,
            name=arguments.name,
        )
    except (PagesArtifactPruneError, ValueError) as error:
        print(f"pages artifact prune failed: {error}", file=sys.stderr)
        return 1
    print(
        f"pruned_artifacts={len(deleted)} ids={','.join(str(item) for item in deleted) or 'none'}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
