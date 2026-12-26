from __future__ import annotations

import importlib.util
import json
import tomllib
from pathlib import Path
from types import ModuleType
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[1]


def _container_helper() -> ModuleType:
    path = ROOT / "docker/verify_container.py"
    spec = importlib.util.spec_from_file_location("verify_container", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_container_baseline_matches_release_metadata() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    baseline = json.loads((ROOT / "docker/package-baseline.json").read_text(encoding="utf-8"))

    assert baseline["package"] == project["name"] == "glycornascout"
    assert baseline["version"] == project["version"]
    assert baseline["python_requires"] == project["requires-python"]
    assert baseline["release_tag"] == f"v{project['version']}"
    assert baseline["source_commit"] == "19bd7e24d3d215db6e266361413a5a1da710d702"
    assert baseline["wheel"] == {
        "filename": "glycornascout-0.1.1-py3-none-manylinux_2_39_x86_64.whl",
        "bytes": 5927781,
        "sha256": "2913629bca8755ac2c3c18450bacd32d14bac90599260107ea779b675df02475",
    }
    assert baseline["sdist"] == {
        "filename": "glycornascout-0.1.1.tar.gz",
        "bytes": 17015381,
        "sha256": "53548f28e367528fe5826f55fe7b46c0bf01eaad818865ca6665de1767340e1d",
    }


def test_docker_context_is_non_root_and_excludes_data_and_caches() -> None:
    dockerfile = (ROOT / "Dockerfile").read_text(encoding="utf-8")
    ignored = (ROOT / ".dockerignore").read_text(encoding="utf-8").splitlines()

    assert "\nUSER 10001:10001\n" in dockerfile
    assert "glycornascout bootstrap --execute" in dockerfile
    assert (
        'org.opencontainers.image.source="https://github.com/QuaSiMoDooooo/glycornascout"'
        in dockerfile
    )
    lowered = dockerfile.casefold()
    for token in ("cisbp-rna", "rbp_information", "motif-resources"):
        assert token not in lowered
    for entry in (
        ".git",
        ".github",
        "audit-receipts",
        "tests",
        "tmp",
        "site",
        "dist",
        "*.fastq",
        "*.bam",
    ):
        assert entry in ignored


def test_container_workflow_publishes_only_verified_ghcr_images() -> None:
    payload = yaml.safe_load((ROOT / ".github/workflows/container.yml").read_text(encoding="utf-8"))
    assert isinstance(payload, dict)
    triggers: dict[str, Any] = payload.get("on", payload.get(True))
    assert set(triggers) == {"workflow_dispatch", "push"}
    assert triggers["push"] == {"tags": ["docker-v*"]}
    assert triggers["workflow_dispatch"]["inputs"]["publish"]["default"] is False

    job = payload["jobs"]["container"]
    assert job["permissions"] == {"contents": "read", "packages": "write"}
    steps = job["steps"]
    names = [step.get("name", step.get("uses")) for step in steps]
    required_order = (
        "Download the official release wheel",
        "Verify the official wheel baseline",
        "Build image from source",
        "Run container smoke checks",
        "Compare installed package with the official wheel",
        "Verify CLI, Python API and reference planning",
        "Save image inventory",
        "Log in to GHCR",
        "Publish version, latest and commit tags",
    )
    positions = [names.index(name) for name in required_order]
    assert positions == sorted(positions)

    publish_gate = "${{ github.event_name == 'push' || inputs.publish }}"
    publish_steps = steps[positions[-2] :]
    assert all(step.get("if") == publish_gate for step in publish_steps)
    earlier = "\n".join(str(step.get("run", "")) for step in steps[: positions[-2]])
    assert "docker push" not in earlier
    assert "docker/login-action" not in earlier
    workflow = (ROOT / ".github/workflows/container.yml").read_text(encoding="utf-8").casefold()
    for token in ("pypi", "twine", "bioconda"):
        assert token not in workflow


def test_container_helper_normalizes_json_sequences_for_comparison() -> None:
    normalized = _container_helper()._normalize(
        {"dataset_accessions": ("GSE136967",)},
        {},
    )
    assert normalized == {"dataset_accessions": ["GSE136967"]}
