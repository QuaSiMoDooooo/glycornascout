#!/usr/bin/env python3
# Purpose: Wait until the uploaded Pages artifact is visible to the deployment API
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-14
"""Fail closed until the current run exposes exactly one uploaded Pages artifact."""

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


class PagesArtifactVisibilityError(RuntimeError):
    """Raised when a Pages artifact is not safely visible for deployment."""


def _api_request(
    url: str,
    *,
    token: str,
    timeout_seconds: float = 30,
) -> dict[str, Any]:
    request = Request(
        url,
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
        detail = error.read().decode("utf-8", errors="replace")
        raise PagesArtifactVisibilityError(
            f"GitHub API GET {url} failed with HTTP {error.code}: {detail}"
        ) from error
    except URLError as error:
        raise PagesArtifactVisibilityError(
            f"GitHub API GET {url} failed: {error.reason}"
        ) from error
    try:
        decoded = json.loads(payload)
    except json.JSONDecodeError as error:
        raise PagesArtifactVisibilityError(f"GitHub API GET {url} returned invalid JSON") from error
    if not isinstance(decoded, dict):
        raise PagesArtifactVisibilityError(f"GitHub API GET {url} returned a non-object payload")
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
            (
                f"{API_ROOT}/repos/{repository}/actions/runs/{run_id}/artifacts"
                f"?per_page=100&page={page}"
            ),
            token=token,
        )
        page_artifacts = payload.get("artifacts")
        total_count = payload.get("total_count")
        if not isinstance(page_artifacts, list) or not isinstance(total_count, int):
            raise PagesArtifactVisibilityError(
                "GitHub artifacts response is missing artifacts or total_count"
            )
        artifacts.extend(item for item in page_artifacts if isinstance(item, dict))
        if not page_artifacts or len(artifacts) >= total_count:
            return artifacts
        page += 1


def _workflow_run_id(artifact: dict[str, Any]) -> int | None:
    workflow_run = artifact.get("workflow_run")
    if not isinstance(workflow_run, dict):
        return None
    run_id = workflow_run.get("id")
    return run_id if isinstance(run_id, int) else None


def wait_for_pages_artifact(
    *,
    repository: str,
    run_id: str,
    artifact_id: int,
    token: str,
    name: str = PAGES_ARTIFACT_NAME,
    max_attempts: int = 60,
    poll_interval_seconds: float = 1.0,
) -> dict[str, Any]:
    if max_attempts < 1:
        raise ValueError("max_attempts must be positive")
    if poll_interval_seconds < 0:
        raise ValueError("poll_interval_seconds must not be negative")
    parsed_run_id = int(run_id)
    for attempt in range(1, max_attempts + 1):
        matching = [
            artifact
            for artifact in list_artifacts(
                repository=repository,
                run_id=run_id,
                token=token,
            )
            if artifact.get("name") == name
        ]
        if len(matching) > 1:
            ids = [artifact.get("id") for artifact in matching]
            raise PagesArtifactVisibilityError(
                f"artifact {name!r} is duplicated in run {run_id}: ids={ids}"
            )
        if matching:
            artifact = matching[0]
            visible_id = artifact.get("id")
            visible_run_id = _workflow_run_id(artifact)
            if visible_id != artifact_id:
                raise PagesArtifactVisibilityError(
                    f"artifact {name!r} has id {visible_id!r}, expected {artifact_id}"
                )
            if visible_run_id != parsed_run_id:
                raise PagesArtifactVisibilityError(
                    f"artifact {artifact_id} belongs to run {visible_run_id!r}, "
                    f"expected {parsed_run_id}"
                )
            if artifact.get("expired") is not False:
                raise PagesArtifactVisibilityError(
                    f"artifact {artifact_id} is expired or has no active status"
                )
            return artifact
        if attempt < max_attempts:
            time.sleep(poll_interval_seconds)
    raise PagesArtifactVisibilityError(
        f"artifact {name!r} id {artifact_id} did not become visible in run {run_id} "
        f"after {max_attempts} attempts"
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Wait until the uploaded Pages artifact is visible and unique."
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
    parser.add_argument("--artifact-id", type=int, required=True)
    parser.add_argument("--name", default=PAGES_ARTIFACT_NAME)
    parser.add_argument("--max-attempts", type=int, default=60)
    parser.add_argument("--poll-interval-seconds", type=float, default=1.0)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    arguments = _parser().parse_args(argv)
    token = os.environ.get("GITHUB_TOKEN")
    try:
        if not arguments.repository:
            raise PagesArtifactVisibilityError("GITHUB_REPOSITORY or --repository is required")
        if not arguments.run_id:
            raise PagesArtifactVisibilityError("GITHUB_RUN_ID or --run-id is required")
        if not token:
            raise PagesArtifactVisibilityError("GITHUB_TOKEN is required")
        artifact = wait_for_pages_artifact(
            repository=arguments.repository,
            run_id=arguments.run_id,
            artifact_id=arguments.artifact_id,
            token=token,
            name=arguments.name,
            max_attempts=arguments.max_attempts,
            poll_interval_seconds=arguments.poll_interval_seconds,
        )
    except (PagesArtifactVisibilityError, ValueError) as error:
        print(f"pages artifact visibility check failed: {error}", file=sys.stderr)
        return 1
    print(
        "pages_artifact_ready=true "
        f"id={artifact['id']} run_id={artifact['workflow_run']['id']} "
        f"name={artifact['name']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
