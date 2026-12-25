#!/usr/bin/env python3
# Purpose: Dispatch stable Pages documentation from a unique workflow commit
# Created: 2026-12-25
# Creator: Quasimodo
# Last modified: 2026-12-25
"""Dispatch the Documentation workflow and wait for its exact run."""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from collections.abc import Callable, Sequence
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

API_ROOT = "https://api.github.com"
SHA = re.compile(r"^[0-9a-f]{40}$")


class PagesWorkflowDispatchError(RuntimeError):
    """Report a Documentation workflow dispatch or wait failure."""


def _api_request(
    method: str,
    url: str,
    *,
    token: str,
    payload: dict[str, object] | None = None,
    timeout_seconds: float = 30,
) -> dict[str, Any]:
    data = None
    if payload is not None:
        data = json.dumps(payload).encode("utf-8")
    request = Request(
        url,
        data=data,
        method=method,
        headers={
            "Accept": "application/vnd.github+json",
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/json",
            "User-Agent": "glycornascout-pages-dispatch",
            "X-GitHub-Api-Version": "2022-11-28",
        },
    )
    try:
        with urlopen(request, timeout=timeout_seconds) as response:
            raw = response.read()
    except HTTPError as error:
        detail = error.read().decode("utf-8", errors="replace")
        raise PagesWorkflowDispatchError(
            f"GitHub API {method} {url} failed with HTTP {error.code}: {detail}"
        ) from error
    except URLError as error:
        raise PagesWorkflowDispatchError(
            f"GitHub API {method} {url} failed: {error.reason}"
        ) from error
    if not raw:
        return {}
    try:
        decoded = json.loads(raw)
    except json.JSONDecodeError as error:
        raise PagesWorkflowDispatchError(
            f"GitHub API {method} {url} returned invalid JSON"
        ) from error
    if not isinstance(decoded, dict):
        raise PagesWorkflowDispatchError(f"GitHub API {method} {url} returned a non-object payload")
    return decoded


def dispatch_and_wait(
    *,
    repository: str,
    workflow: str,
    ref: str,
    release_tag: str,
    head_sha: str,
    token: str,
    timeout_seconds: float = 3600,
    poll_interval_seconds: float = 10,
    request: Callable[..., dict[str, Any]] = _api_request,
    sleep: Callable[[float], None] = time.sleep,
    monotonic: Callable[[], float] = time.monotonic,
) -> dict[str, Any]:
    if not SHA.fullmatch(head_sha):
        raise PagesWorkflowDispatchError(
            f"head SHA must be a lowercase 40-character commit SHA: {head_sha!r}"
        )
    if timeout_seconds <= 0 or poll_interval_seconds <= 0:
        raise PagesWorkflowDispatchError("timeout and poll interval must be positive")
    workflow_path = quote(workflow, safe="")
    dispatch_url = f"{API_ROOT}/repos/{repository}/actions/workflows/{workflow_path}/dispatches"
    request(
        "POST",
        dispatch_url,
        token=token,
        payload={"ref": ref, "inputs": {"release_tag": release_tag}},
    )
    runs_url = f"{API_ROOT}/repos/{repository}/actions/workflows/{workflow_path}/runs?" + urlencode(
        {
            "event": "workflow_dispatch",
            "branch": ref,
            "per_page": 100,
        }
    )
    deadline = monotonic() + timeout_seconds
    run_id: int | None = None
    while run_id is None:
        listing = request("GET", runs_url, token=token)
        runs = listing.get("workflow_runs")
        if not isinstance(runs, list):
            raise PagesWorkflowDispatchError(
                "GitHub workflow runs response is missing workflow_runs"
            )
        matches = [
            item
            for item in runs
            if isinstance(item, dict)
            and item.get("head_sha") == head_sha
            and item.get("event") == "workflow_dispatch"
        ]
        if len(matches) > 1:
            raise PagesWorkflowDispatchError(
                f"multiple Documentation workflow runs use dispatch commit {head_sha}"
            )
        if matches:
            candidate = matches[0].get("id")
            if not isinstance(candidate, int):
                raise PagesWorkflowDispatchError("dispatched workflow run has no integer id")
            run_id = candidate
            break
        if monotonic() >= deadline:
            raise PagesWorkflowDispatchError(
                f"Documentation workflow did not appear for dispatch commit {head_sha} "
                f"within {timeout_seconds:g} seconds"
            )
        sleep(poll_interval_seconds)

    run_url = f"{API_ROOT}/repos/{repository}/actions/runs/{run_id}"
    while True:
        run = request("GET", run_url, token=token)
        status = run.get("status")
        conclusion = run.get("conclusion")
        if status == "completed":
            html_url = run.get("html_url")
            if conclusion != "success":
                raise PagesWorkflowDispatchError(
                    f"Documentation run {run_id} completed with {conclusion!r}: {html_url}"
                )
            return run
        if monotonic() >= deadline:
            raise PagesWorkflowDispatchError(
                f"Documentation run {run_id} did not complete within {timeout_seconds:g} seconds"
            )
        sleep(poll_interval_seconds)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True)
    parser.add_argument("--workflow", default="docs.yml")
    parser.add_argument("--ref", default="release/pages")
    parser.add_argument("--release-tag", required=True)
    parser.add_argument("--head-sha", required=True)
    parser.add_argument("--token", default=os.environ.get("GITHUB_TOKEN"))
    parser.add_argument("--timeout-seconds", type=float, default=3600)
    parser.add_argument("--poll-interval-seconds", type=float, default=10)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if not args.token:
        print("pages workflow dispatch failed: GITHUB_TOKEN or --token is required")
        return 1
    try:
        run = dispatch_and_wait(
            repository=args.repository,
            workflow=args.workflow,
            ref=args.ref,
            release_tag=args.release_tag,
            head_sha=args.head_sha,
            token=args.token,
            timeout_seconds=args.timeout_seconds,
            poll_interval_seconds=args.poll_interval_seconds,
        )
    except (PagesWorkflowDispatchError, ValueError) as error:
        print(f"pages workflow dispatch failed: {error}", file=sys.stderr)
        return 1
    print(
        f"pages_dispatch_run={run.get('id')} conclusion={run.get('conclusion')} "
        f"url={run.get('html_url')}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
