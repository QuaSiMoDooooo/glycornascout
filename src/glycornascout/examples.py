# Purpose: Materialize the checksum-pinned public quick-start result from the wheel
# Created: 2026-12-12
# Creator: Quasimodo
# Last modified: 2026-12-13
"""Checksum-pinned public examples shipped without Web runtime dependencies."""

from __future__ import annotations

import hashlib
import json
from importlib.resources import files
from pathlib import Path

from glycornascout.errors import ResultError
from glycornascout.execution import (
    OutputDirectoryTransaction,
    normalize_absolute_path,
    raise_domain_error,
)
from glycornascout.result_contract import (
    COMPATIBILITY_MARKER,
    packaged_example_compatibility_marker,
)
from glycornascout.runtime import public_native_label

EXAMPLE_ID = "wga-pmn-real-subset"
EXAMPLE_FILES = {
    "README.md": "42410930573fd26015c1cef2d74a37d47cd99c32289ced7a2cc0a5a90eeb8762",
    "analysis/result/candidate-annotations.json": (
        "a856391160d73df66b8e8a5b9bb4d76cdb049a8fce805395445b780fd07d8acd"
    ),
    "analysis/result/candidates.tsv": (
        "45a92c071590badf8dd035bacf8b4f4f9d31eba7392b4c43f4086315e5087405"
    ),
    "analysis/result/evidence.tsv": (
        "5f946c58fc27d0d091e7a6e81defe6e20064d67bf2262f6edc38efbd670f37c6"
    ),
}


def _example_payload() -> dict[str, bytes]:
    payload: dict[str, bytes] = {}
    root = files("glycornascout")
    for part in ("resources", "examples", EXAMPLE_ID):
        root = root.joinpath(part)
    for relative, expected in EXAMPLE_FILES.items():
        resource = root
        for part in relative.split("/"):
            resource = resource.joinpath(part)
        try:
            data = resource.read_bytes()
        except (OSError, RuntimeError, ValueError) as error:
            raise_domain_error(
                ResultError,
                f"Could not read packaged quick-start example {relative}",
                error,
            )
        if hashlib.sha256(data).hexdigest() != expected:
            raise ResultError(f"Packaged quick-start example failed validation: {relative}")
        payload[relative] = data
    return payload


def materialize_example(output_dir: str | Path) -> Path:
    """Create the public WGA result in a new or empty destination."""
    selected = normalize_absolute_path(
        output_dir,
        error_type=ResultError,
        context="example output directory",
    )
    payload = _example_payload()
    try:
        if selected.is_symlink():
            raise ResultError(f"Example output must not be a symlink: {selected}")
        if selected.exists() and (not selected.is_dir() or any(selected.iterdir())):
            raise ResultError(f"Example output must be new or an empty directory: {selected}")
    except ResultError:
        raise
    except (OSError, RuntimeError, ValueError) as error:
        raise_domain_error(ResultError, "Could not inspect example output", error)

    try:
        with OutputDirectoryTransaction(selected, error_type=ResultError):
            for relative, data in payload.items():
                target = selected.joinpath(*relative.split("/"))
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(data)
            marker = selected / COMPATIBILITY_MARKER
            marker.write_text(
                json.dumps(
                    packaged_example_compatibility_marker(EXAMPLE_ID),
                    indent=2,
                    sort_keys=True,
                )
                + "\n",
                encoding="utf-8",
            )
    except ResultError:
        raise
    except (OSError, RuntimeError, ValueError) as error:
        message = public_native_label(str(error))
        raise ResultError(f"Could not materialize the quick-start example: {message}") from None
    return selected
