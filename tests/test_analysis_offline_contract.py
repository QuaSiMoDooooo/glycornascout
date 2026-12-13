"""Exercise the analysis entry points without permitting hidden network access."""

from __future__ import annotations

from contextlib import nullcontext
from pathlib import Path

import httpx
import pytest
from typer.testing import CliRunner

from glycornascout.api import GlycoRNAScout
from glycornascout.autobuild import AutoBuildManager
from glycornascout.cli import app
from glycornascout.config import AnalysisConfig, ReferenceConfig
from glycornascout.engine import WebserverEngine
from glycornascout.errors import ReferenceError, WorkflowError
from glycornascout.runtime import discover_runtime


def _analysis_config(tmp_path: Path, *, workflow: str, species: str) -> AnalysisConfig:
    output = tmp_path / "analysis"
    reference_output = tmp_path / "reference"
    return AnalysisConfig(
        workflow=workflow,
        species=species,
        reference=ReferenceConfig.model_validate(
            {
                "mode": "auto-build",
                "auto_build": {
                    "output_dir": reference_output,
                    "allow_network": False,
                    "execute": True,
                },
            }
        ),
        samples=[
            {
                "sample_id": "input",
                "condition": "Input",
                "group": "fixture",
                "fastq1": tmp_path / "input.fastq.gz",
            },
            {
                "sample_id": "enriched",
                "condition": "Enriched",
                "group": "fixture",
                "fastq1": tmp_path / "enriched.fastq.gz",
            },
        ],
        output_dir=output,
        validate_fastq=False,
        execute=True,
    )


def _forbid_network(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    requests: list[str] = []
    real_client = httpx.Client

    def handler(request: httpx.Request) -> httpx.Response:
        requests.append(str(request.url))
        raise AssertionError(f"unexpected network request: {request.url}")

    def client(*args: object, **kwargs: object) -> httpx.Client:
        kwargs.pop("transport", None)
        return real_client(*args, transport=httpx.MockTransport(handler), **kwargs)

    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", client)
    monkeypatch.setattr("glycornascout.ensembl_autobuild.httpx.Client", client)
    return requests


def _engine(tmp_path: Path) -> WebserverEngine:
    del tmp_path
    return WebserverEngine(discover_runtime(), runtime_context=nullcontext)


@pytest.mark.parametrize("entrypoint", ["api", "cli"])
def test_offline_core_analysis_reaches_runtime_without_network(
    entrypoint: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    requests = _forbid_network(monkeypatch)
    config = _analysis_config(
        tmp_path,
        workflow="WGA glycoRNA profiling",
        species="mouse",
    )
    observed: dict[str, object] = {}

    def build(
        self: AutoBuildManager,
        plan: object,
        *,
        overwrite: bool = False,
        allow_network: bool = True,
    ) -> Path:
        del self
        observed["plan"] = plan
        observed["overwrite"] = overwrite
        observed["allow_network"] = allow_network
        return tmp_path / "reference.zip"

    def stop_before_runtime(
        self: WebserverEngine,
        config: AnalysisConfig,
        workflow: object,
        output: Path,
        reference_bundle: Path | None,
        source_species: str,
        *,
        runtime: object,
    ) -> object:
        del self, config, workflow, output, reference_bundle, source_species, runtime
        raise WorkflowError("offline plan reached runtime")

    monkeypatch.setattr(AutoBuildManager, "build", build)
    monkeypatch.setattr(WebserverEngine, "_run_in_runtime", stop_before_runtime)

    if entrypoint == "api":
        with pytest.raises(WorkflowError, match="offline plan reached runtime"):
            GlycoRNAScout(engine=_engine(tmp_path)).identify(config)
    else:
        config_path = tmp_path / "analysis.yml"
        config_path.write_text(
            __import__("yaml").safe_dump(config.model_dump(mode="json")),
            encoding="utf-8",
        )
        result = CliRunner().invoke(app, ["identify", "--config", str(config_path)])
        assert result.exit_code == 1, result.output
        assert isinstance(result.exception, WorkflowError)
        assert "offline plan reached runtime" in str(result.exception)

    plan = observed["plan"]
    assert plan.integrity["unpinned_count"] == 0
    assert observed["overwrite"] is False
    assert observed["allow_network"] is False
    assert requests == []


@pytest.mark.parametrize("entrypoint", ["api", "cli"])
def test_offline_non_core_analysis_fails_before_network(
    entrypoint: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    requests = _forbid_network(monkeypatch)
    config = _analysis_config(
        tmp_path,
        workflow="MERR HRP-seq",
        species="Canis lupus familiaris",
    )

    if entrypoint == "api":
        with pytest.raises(ReferenceError, match=r"Offline .* planning"):
            GlycoRNAScout(engine=_engine(tmp_path)).identify(config)
    else:
        config_path = tmp_path / "analysis.yml"
        config_path.write_text(
            __import__("yaml").safe_dump(config.model_dump(mode="json")),
            encoding="utf-8",
        )
        result = CliRunner().invoke(app, ["identify", "--config", str(config_path)])
        assert result.exit_code == 1, result.output
        assert isinstance(result.exception, ReferenceError)
        assert "Offline" in str(result.exception)
        assert "planning" in str(result.exception)

    assert requests == []
