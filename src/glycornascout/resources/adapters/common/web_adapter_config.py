# Purpose: Read task-effective adapter parameters inside a sealed native workflow
# Created: 2026-12-10
# Creator: Quasimodo
# Last modified: 2026-12-10
"""Task-local access to versioned adapter parameters without source rewriting."""

from __future__ import annotations

import json
import os
from functools import lru_cache
from pathlib import Path
import math
from typing import Any


def _effective_path(start: Path | None = None) -> Path:
    configured = os.environ.get("GLYCORNASCOUT_EFFECTIVE_CONFIG")
    if configured:
        return Path(configured).resolve()
    current = (start or Path(__file__)).resolve()
    for directory in (current, *current.parents):
        candidate = directory / "effective.json"
        if candidate.is_file():
            return candidate
    raise FileNotFoundError("Task effective.json was not found")


@lru_cache(maxsize=1)
def _document() -> dict[str, Any]:
    payload = json.loads(_effective_path().read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError("Task effective.json must contain an object")
    return payload


def parameters() -> dict[str, int | float]:
    """Return native adapter parameters from the bound effective contract."""
    values = _document().get("adapter_parameters")
    if not isinstance(values, dict):
        raise ValueError("Task adapter parameters must be an object")
    result: dict[str, int | float] = {}
    for name, value in values.items():
        if not isinstance(name, str) or not name:
            raise ValueError("Task adapter parameter names must be nonempty strings")
        if type(value) not in {int, float} or not math.isfinite(value):
            raise ValueError(f"Task adapter parameter must be finite numeric: {name}")
        result[name] = value
    return result


def parameter(name: str) -> int | float:
    """Return one required numeric adapter parameter."""
    values = parameters()
    if name not in values:
        raise ValueError(f"Task adapter parameter is missing: {name}")
    return values[name]


def number(name: str) -> float:
    """Return one required finite numeric adapter parameter."""
    return float(parameter(name))


def integer(name: str) -> int:
    """Return one required integer adapter parameter without coercion."""
    value = parameter(name)
    if type(value) is not int:
        raise ValueError(f"Task adapter parameter must be an integer: {name}")
    return value


def replicate_mode() -> str:
    """Return the declared statistical replication mode."""
    value = _document().get("replicate_mode")
    if not isinstance(value, str) or not value:
        raise ValueError("Task replicate mode is missing")
    return value


def target_rna_types() -> list[str] | None:
    """Return an explicit RNA type subset, or None when all types are retained."""
    value = _document().get("target_rna_types")
    if value is None:
        return None
    if (
        not isinstance(value, list)
        or not value
        or any(not isinstance(item, str) or not item for item in value)
    ):
        raise ValueError("Task target RNA types must be a nonempty string list")
    return list(value)
