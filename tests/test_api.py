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
    assert len(client.workflows()) == 13
    assert len(client.workflows("rna")) == 12
    assert len(client.workflows("site")) == 1
    with pytest.raises(ValueError, match="route"):
        client.workflows("bad")
    result = client.identify(_config())
    assert result.workflow == "MERR-HRP-seq"
    assert engine.config is not None
    assert client.workflow("WGA glycoRNA profiling").route == "rna"


def test_client_delegates_tools_and_doctor(monkeypatch, tmp_path: Path) -> None:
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
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    positive.write_text(">p1\nACGT\n", encoding="utf-8")
    control.write_text(">c1\nTGCA\n", encoding="utf-8")
    annotations.write_text("label\tsequence_id\npositive\tp1\n", encoding="utf-8")
    assert (
        client.blast(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=tmp_path / "blast",
        )["tool"]
        == "blast"
    )
    assert (
        client.secondary_structure(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=tmp_path / "structure",
        )["tool"]
        == "secondary"
    )
    site_motif = client.motif(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=tmp_path / "motif",
    )
    assert site_motif["tool"] == "motif"
    assert site_motif["motif_mode"] == "site"
    rna_motif = client.motif(
        motif_mode="rna",
        species="human",
        positive_fasta=positive,
        control_fasta=control,
        motif_annotations=annotations,
        output_dir=tmp_path / "motif-rna",
    )
    assert rna_motif["tool"] == "motif"
    assert rna_motif["motif_mode"] == "rna"
    assert rna_motif["workflow"] is None
    assert rna_motif["positive_fasta"] == positive
    assert rna_motif["control_fasta"] == control
    assert rna_motif["motif_annotations"] == annotations
    assert client.doctor() == [{"status": "ok"}]


def test_reference_plan_delegates(monkeypatch, tmp_path: Path) -> None:
    client = GlycoRNAScout(_runtime(), engine=FakeEngine())

    class FakeManager:
        def __init__(self, runtime) -> None:
            self.runtime = runtime

        def plan(self, *args, **kwargs):
            return ("plan", args, kwargs)

    monkeypatch.setattr("glycornascout.api.AutoBuildManager", FakeManager)
    operation = client.reference_plan(
        "MERR HRP-seq",
        "human",
        tmp_path / "ref",
        allow_network=False,
    )
    assert operation.as_dict()["execute"] is False
    assert (tmp_path / "ref/plan/config.json").is_file()
    assert (tmp_path / "ref/plan/effective.json").is_file()
    effective = (tmp_path / "ref/plan/effective.json").read_text(encoding="utf-8")
    assert '"allow_network": false' in effective


def test_reference_build_forwards_offline_policy(monkeypatch, tmp_path: Path) -> None:
    calls: dict[str, object] = {}

    class FakePlan:
        def as_dict(self) -> dict[str, object]:
            return {"workflow": "MERR-HRP-seq"}

    class FakeManager:
        def __init__(self, runtime) -> None:
            calls["runtime"] = runtime

        def plan(self, *args, **kwargs):
            calls["plan_kwargs"] = kwargs
            return FakePlan()

        def write_spec(self, plan, destination):
            return destination

        def build(self, plan, **kwargs):
            calls["build_kwargs"] = kwargs
            return tmp_path / "native-reference"

    monkeypatch.setattr("glycornascout.api.AutoBuildManager", FakeManager)
    client = GlycoRNAScout(_runtime(), engine=FakeEngine())
    result = client.reference_build(
        "MERR HRP-seq",
        "human",
        tmp_path / "reference",
        action="build",
        allow_network=False,
    )
    assert calls["plan_kwargs"] == {"spec_file": None, "allow_network": False}
    assert calls["build_kwargs"] == {"allow_network": False}
    assert result["native_reference"] == str(tmp_path / "native-reference")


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
