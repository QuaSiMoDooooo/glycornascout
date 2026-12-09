from pathlib import Path
from types import SimpleNamespace

import pytest

from glycornascout import MotifConfig as PublicMotifConfig
from glycornascout import ReferenceConfig as PublicReferenceConfig
from glycornascout import SampleConfig as PublicSampleConfig
from glycornascout.api import GlycoRNAScout
from glycornascout.config import AnalysisConfig, ReferenceConfig, SampleConfig
from glycornascout.engine import AnalysisResult


class FakeEngine:
    def __init__(self) -> None:
        self.config: AnalysisConfig | None = None

    def run(self, config: AnalysisConfig) -> AnalysisResult:
        self.config = config
        return AnalysisResult(
            job_directory=Path("/tmp/job"),
            workflow=config.workflow_id,
            species=config.species,
            route="site",
            candidates=Path("/tmp/job/candidates.tsv"),
            evidence=Path("/tmp/job/evidence.tsv"),
            annotations=Path("/tmp/job/annotations.json"),
            configuration=Path("/tmp/job/config.yaml"),
        )


def _config() -> AnalysisConfig:
    return AnalysisConfig(
        workflow="MERR HRP-seq",
        species="human",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            SampleConfig(
                sample_id="input",
                condition="label_enriched",
                cohort="cohort",
                replicate="1",
                template_role="SRR23851082",
                fastq1=Path("/data/input.fastq.gz"),
                fastq2=Path("/data/input_2.fastq.gz"),
            )
        ],
        output_dir=Path("/tmp/job"),
    )


def _runtime() -> SimpleNamespace:
    return SimpleNamespace(
        runtime_directory=Path("/tmp/runtime"),
        metadata=lambda: {"runtime": "test"},
    )


def test_client_exposes_catalog_and_identify(monkeypatch) -> None:
    engine = FakeEngine()
    client = GlycoRNAScout(_runtime(), engine=engine)
    assert len(client.workflows()) == 12
    assert len(client.workflows("site")) == 1
    with pytest.raises(ValueError, match="route"):
        client.workflows("bad")
    result = client.identify(_config())
    assert result.workflow == "merr"
    assert engine.config is not None
    assert client.workflow("WGA glycoRNA profiling").route == "rna"


def test_client_delegates_tools_and_doctor(monkeypatch) -> None:
    client = GlycoRNAScout(_runtime(), engine=FakeEngine())

    class FakeBlast:
        def __init__(self, runtime) -> None:
            self.runtime = runtime

        def run(self, **kwargs):
            return {"tool": "blast", **kwargs}

    class FakeSecondary:
        def __init__(self, runtime) -> None:
            self.runtime = runtime

        def run(self, **kwargs):
            return {"tool": "secondary", **kwargs}

    class FakeMotif:
        def __init__(self, runtime) -> None:
            self.runtime = runtime

        def run(self, **kwargs):
            return {"tool": "motif", **kwargs}

    monkeypatch.setattr("glycornascout.api.BlastTool", FakeBlast)
    monkeypatch.setattr("glycornascout.api.SecondaryStructureTool", FakeSecondary)
    monkeypatch.setattr("glycornascout.api.MotifTool", FakeMotif)
    monkeypatch.setattr("glycornascout.api.doctor", lambda runtime: [{"status": "ok"}])
    assert (
        client.blast(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir="/tmp/blast",
        )["tool"]
        == "blast"
    )
    assert (
        client.secondary_structure(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir="/tmp/structure",
        )["tool"]
        == "secondary"
    )
    assert (
        client.motif(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences="/tmp/sequences.fa",
            sites="/tmp/sites.tsv",
            output_dir="/tmp/motif",
        )["tool"]
        == "motif"
    )
    assert client.doctor() == [{"status": "ok"}]


def test_reference_plan_delegates(monkeypatch) -> None:
    client = GlycoRNAScout(_runtime(), engine=FakeEngine())

    class FakeManager:
        def __init__(self, runtime) -> None:
            self.runtime = runtime

        def plan(self, *args, **kwargs):
            return ("plan", args, kwargs)

    monkeypatch.setattr("glycornascout.api.AutoBuildManager", FakeManager)
    assert client.reference_plan("MERR HRP-seq", "human", "/tmp/ref")[0] == "plan"


def test_public_api_exports_configuration_models() -> None:
    assert PublicReferenceConfig(mode="prepared").mode == "prepared"
    assert PublicMotifConfig(methods=["ame"]).methods == ["ame"]
    assert (
        PublicSampleConfig(
            sample_id="input",
            condition="Input",
            template_role="role",
            fastq1=Path("/data/input.fastq.gz"),
        ).sample_id
        == "input"
    )
