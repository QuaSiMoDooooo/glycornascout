"""Validate the task-local configuration reader installed with every adapter."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest


@pytest.fixture()
def helper():
    path = (
        Path(__file__).parents[1]
        / "src/glycornascout/resources/adapters/common/web_adapter_config.py"
    )
    spec = importlib.util.spec_from_file_location("test_web_adapter_config", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    yield module
    module._document.cache_clear()
    sys.modules.pop(spec.name, None)


def _write(path: Path, payload: object) -> Path:
    path.write_text(json.dumps(payload) + "\n", encoding="utf-8")
    return path


def test_reads_all_structured_fields_and_rejects_missing_parameters(
    tmp_path: Path, monkeypatch, helper
) -> None:
    path = _write(
        tmp_path / "effective.json",
        {
            "adapter_parameters": {"count": 3, "rate": 0.25},
            "replicate_mode": "synthetic-mode",
            "target_rna_types": ["tRNA"],
        },
    )
    monkeypatch.setenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", str(path))
    helper._document.cache_clear()

    assert helper.parameters() == {"count": 3, "rate": 0.25}
    assert helper.parameter("rate") == 0.25
    assert helper.integer("count") == 3
    assert helper.replicate_mode() == "synthetic-mode"
    assert helper.target_rna_types() == ["tRNA"]
    with pytest.raises(ValueError, match="missing"):
        helper.parameter("absent")
    with pytest.raises(ValueError, match="must be an integer"):
        helper.integer("rate")


@pytest.mark.parametrize(
    ("payload", "message"),
    [
        ([], "must contain an object"),
        ({"adapter_parameters": []}, "adapter parameters must be an object"),
        ({"adapter_parameters": {"": 1}}, "names must be nonempty"),
        ({"adapter_parameters": {"value": "1"}}, "finite numeric"),
        ({"adapter_parameters": {"value": float("nan")}}, "finite numeric"),
        ({"adapter_parameters": {"value": 1}, "replicate_mode": ""}, "mode is missing"),
        (
            {"adapter_parameters": {"value": 1}, "target_rna_types": []},
            "nonempty string list",
        ),
    ],
)
def test_malformed_effective_fields_fail_loudly(
    tmp_path: Path, monkeypatch, helper, payload: object, message: str
) -> None:
    path = _write(tmp_path / "effective.json", payload)
    monkeypatch.setenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", str(path))
    helper._document.cache_clear()
    with pytest.raises(ValueError, match=message):
        if message == "mode is missing":
            helper.replicate_mode()
        elif message == "nonempty string list":
            helper.target_rna_types()
        else:
            helper.parameters()


def test_effective_configuration_can_be_found_from_a_task_subdirectory(
    tmp_path: Path, monkeypatch, helper
) -> None:
    path = _write(
        tmp_path / "effective.json",
        {"adapter_parameters": {"value": 1}},
    )
    monkeypatch.delenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", raising=False)
    nested = tmp_path / "native-template/main/src"
    nested.mkdir(parents=True)
    assert helper._effective_path(nested / "workflow-runtime.py") == path.resolve()


def test_missing_effective_configuration_is_explicit(tmp_path: Path, monkeypatch, helper) -> None:
    monkeypatch.delenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", raising=False)
    with pytest.raises(FileNotFoundError, match=r"effective\.json was not found"):
        helper._effective_path(tmp_path / "missing.py")
