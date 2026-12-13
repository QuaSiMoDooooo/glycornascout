"""Shared path contracts for planning and execution boundaries."""

from __future__ import annotations

import os
from collections.abc import Mapping
from pathlib import Path

from glycornascout.errors import WorkflowError

_OPERATION_PATH_FIELDS = frozenset(
    {
        "bundle",
        "control_fasta",
        "fastq1",
        "fastq2",
        "motif_annotations",
        "motif_resource_directory",
        "output",
        "output_dir",
        "plan_dir",
        "positive_fasta",
        "query",
        "reference_bundle",
        "reference_cache",
        "result",
        "result_dir",
        "root",
        "sequences",
        "sites",
        "site_result",
        "spec_file",
        "target_fasta",
        "write_template",
    }
)


def normalize_lexical_path(path: str | Path) -> Path:
    """Return an absolute path without following symlinks or touching the filesystem."""
    return Path(os.path.abspath(Path(path).expanduser()))  # noqa: PTH100


def lexical_paths_overlap(first: str | Path, second: str | Path) -> bool:
    """Return whether two lexically normalized paths contain one another."""
    left = normalize_lexical_path(first)
    right = normalize_lexical_path(second)
    return left == right or left in right.parents or right in left.parents


def assert_physical_paths_disjoint(reference_root: str | Path, output_dir: str | Path) -> None:
    """Reject symlink-mediated overlap before any execution-side filesystem write."""
    root = Path(reference_root).expanduser().resolve()
    output = Path(output_dir).expanduser().resolve()
    if root == output or root in output.parents or output in root.parents:
        raise WorkflowError(
            "output_dir must be outside custom reference root so task files "
            "cannot be archived into the reference bundle"
        )


def normalize_operation_payload(payload: Mapping[str, object]) -> dict[str, object]:
    """Return JSON-safe operation fields with all path values lexically absolute."""
    return {str(key): _normalize_operation_value(str(key), value) for key, value in payload.items()}


def _normalize_operation_value(key: str, value: object) -> object:
    if key in _OPERATION_PATH_FIELDS and value is not None:
        if isinstance(value, list):
            return [_normalize_path_item(item) for item in value]
        return _normalize_path_item(value)
    if isinstance(value, Mapping):
        return normalize_operation_payload({str(name): item for name, item in value.items()})
    if isinstance(value, list):
        return [_normalize_operation_value("", item) for item in value]
    return value


def _normalize_path_item(item: object) -> object:
    """Apply one lexical-path rule to a scalar or to a list element."""
    if isinstance(item, str) and _is_inline_fasta(item):
        return item
    if isinstance(item, (str, Path)):
        return str(normalize_lexical_path(item))
    return item


def _is_inline_fasta(value: str) -> bool:
    return "\n" in value or value.lstrip().startswith(">")
