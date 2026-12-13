"""Load the package-owned public result schema used across readers and exports."""

from __future__ import annotations

import json
import re
from functools import lru_cache
from importlib.resources import files
from typing import Any, cast


@lru_cache(maxsize=1)
def public_result_contract() -> dict[str, Any]:
    """Return the validated package result contract."""
    resource = files("glycornascout").joinpath("resources", "result-contract.json")
    payload = json.loads(resource.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise RuntimeError("Packaged result contract must be a JSON object")
    namespace = payload.get("candidate_namespace")
    if not isinstance(namespace, dict) or not isinstance(namespace.get("pattern"), str):
        raise RuntimeError("Packaged result contract has no candidate ID pattern")
    return cast(dict[str, Any], payload)


def candidate_id_regex() -> re.Pattern[str]:
    """Compile the candidate namespace expression once."""
    return re.compile(str(public_result_contract()["candidate_namespace"]["pattern"]))


CANDIDATE_ID_PATTERN = candidate_id_regex()
