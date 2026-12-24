"""Regression gates for configuration/engine parity and side-effect-free planning."""

from __future__ import annotations

import json
import os
import re
import sys
import zipfile
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import pytest
from pydantic import ValidationError
from typer.testing import CliRunner

from glycornascout import cli
from glycornascout.api import GlycoRNAScout
from glycornascout.cli import app
from glycornascout.config import (
    AnalysisConfig,
    ReferenceBuildConfig,
    ReferenceConfig,
    SampleConfig,
    ToolConfig,
)
from glycornascout.contract import workflow_contract
from glycornascout.engine import WebserverEngine
from glycornascout.errors import ConfigurationError, ResultError, ToolError, WorkflowError
from glycornascout.result_contract import COMPATIBILITY_MARKER
from glycornascout.task_plan import (
    ANALYSIS_RUN_LOCK,
    ANALYSIS_RUN_STATE,
    OperationPlan,
    TaskPlan,
    analysis_contract_sha256,
    analysis_input_signatures,
    save_bound_effective,
)


def _plain_output(value: str) -> str:
    without_ansi = re.sub(r"\x1b\[[0-?]*[ -/]*[@-~]", "", value)
    return " ".join(without_ansi.split())


def _analysis(tmp_path: Path, *, execute: bool = False) -> AnalysisConfig:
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
                fastq1=tmp_path / "input.fastq.gz",
                fastq2=tmp_path / "input_2.fastq.gz",
            )
        ],
        output_dir=tmp_path / "job",
        validate_fastq=False,
        execute=execute,
    )


def _custom_zip(path: Path, *, member: str = "genome.fa") -> Path:
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("web-reference.json", "{}\n")
        archive.writestr(member, ">chr1\nACGT\n")
    return path


def _custom_root(path: Path) -> Path:
    path.mkdir()
    (path / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (path / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
    return path


def test_custom_reference_root_and_zip_share_the_same_contract(tmp_path: Path) -> None:
    root = _custom_root(tmp_path / "root")
    bundle = _custom_zip(tmp_path / "bundle.zip")

    assert ReferenceConfig(mode="custom", root=root).root == root
    assert ReferenceConfig(mode="custom", bundle=bundle).bundle == bundle
    assert ReferenceConfig.model_validate({"mode": "custom", "zip": bundle}).bundle == bundle

    with pytest.raises(ValidationError, match="exactly one of bundle or root"):
        ReferenceConfig(mode="custom")
    with pytest.raises(ValidationError, match="exactly one of bundle or root"):
        ReferenceConfig(mode="custom", root=root, bundle=bundle)
    with pytest.raises(ValidationError, match="existing directory"):
        ReferenceConfig(mode="custom", root=tmp_path / "missing-root")
    with pytest.raises(ValidationError, match="existing regular file"):
        ReferenceConfig(mode="custom", bundle=tmp_path / "missing.zip")
    (tmp_path / "manifest-missing").mkdir()
    with pytest.raises(ValidationError, match=r"web-reference\.json"):
        ReferenceConfig(mode="custom", root=tmp_path / "manifest-missing")


def test_custom_reference_rejects_unsafe_archives_and_directory_links(
    tmp_path: Path,
) -> None:
    unsafe = tmp_path / "unsafe.zip"
    with zipfile.ZipFile(unsafe, "w") as archive:
        archive.writestr("web-reference.json", "{}\n")
        archive.writestr("../escape.fa", ">chr1\nACGT\n")
    with pytest.raises(ValidationError, match="unsafe member"):
        ReferenceConfig(mode="custom", bundle=unsafe)

    windows_absolute = tmp_path / "windows-absolute.zip"
    with zipfile.ZipFile(windows_absolute, "w") as archive:
        archive.writestr("web-reference.json", "{}\n")
        archive.writestr("C:/escape.fa", ">chr1\nACGT\n")
    with pytest.raises(ValidationError, match="unsafe member"):
        ReferenceConfig(mode="custom", bundle=windows_absolute)

    normalized_duplicate = tmp_path / "normalized-duplicate.zip"
    with zipfile.ZipFile(normalized_duplicate, "w") as archive:
        archive.writestr("web-reference.json", "{}\n")
        archive.writestr("payload\\genome.fa", ">chr1\nACGT\n")
        archive.writestr("payload/genome.fa", ">chr1\nACGT\n")
    with pytest.raises(ValidationError, match="duplicate member"):
        ReferenceConfig(mode="custom", bundle=normalized_duplicate)

    invalid_manifest = tmp_path / "invalid-manifest.zip"
    with zipfile.ZipFile(invalid_manifest, "w") as archive:
        archive.writestr("web-reference.json", "[]\n")
        archive.writestr("genome.fa", ">chr1\nACGT\n")
    with pytest.raises(ValidationError, match="must contain a JSON object"):
        ReferenceConfig(mode="custom", bundle=invalid_manifest)

    root = _custom_root(tmp_path / "root")
    try:
        (root / "linked.fa").symlink_to(root / "genome.fa")
    except (OSError, NotImplementedError):
        pytest.skip("symlinks are unavailable on this platform")
    with pytest.raises(ValidationError, match="contains a symlink"):
        ReferenceConfig(mode="custom", root=root)

    if hasattr(os, "mkfifo"):
        fifo_root = _custom_root(tmp_path / "fifo-root")
        os.mkfifo(fifo_root / "stream.fa")
        with pytest.raises(ValidationError, match="non-regular entry"):
            ReferenceConfig(mode="custom", root=fifo_root)


@pytest.mark.parametrize(
    "relative",
    [
        "validated-reference.json",
        "built/index.1.bt2",
        "downloads/source.part",
        "cache/source.tmp",
    ],
)
def test_custom_reference_root_rejects_build_and_intermediate_artifacts(
    tmp_path: Path, relative: str
) -> None:
    root = _custom_root(tmp_path / "root")
    target = root / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("pollution\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="build or intermediate"):
        ReferenceConfig(mode="custom", root=root)


def test_custom_reference_root_requires_exact_manifest_inventory(tmp_path: Path) -> None:
    root = tmp_path / "root"
    payload = root / "reference"
    payload.mkdir(parents=True)
    (payload / "genome.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
    manifest = {
        "reference_root": "reference",
        "files": [{"role": "genome", "path": "genome.fa"}],
    }
    (root / "web-reference.json").write_text(json.dumps(manifest), encoding="utf-8")
    assert ReferenceConfig(mode="custom", root=root).root == root

    (root / "task-output.json").write_text("{}\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="undeclared file"):
        ReferenceConfig(mode="custom", root=root)


def test_custom_reference_archive_rejects_build_and_undeclared_members(tmp_path: Path) -> None:
    polluted = tmp_path / "polluted.zip"
    with zipfile.ZipFile(polluted, "w") as archive:
        archive.writestr("web-reference.json", "{}\n")
        archive.writestr("genome.fa", ">chr1\nACGT\n")
        archive.writestr("built/genome.1.bt2", "index")
    with pytest.raises(ValidationError, match="build or intermediate"):
        ReferenceConfig(mode="custom", bundle=polluted)

    manifest = {
        "reference_root": "reference",
        "files": [{"role": "genome", "path": "genome.fa"}],
    }
    undeclared = tmp_path / "undeclared.zip"
    with zipfile.ZipFile(undeclared, "w") as archive:
        archive.writestr("web-reference.json", json.dumps(manifest))
        archive.writestr("reference/genome.fa", ">chr1\nACGT\n")
        archive.writestr("reference/extra.fa", ">chr2\nACGT\n")
    with pytest.raises(ValidationError, match="undeclared member"):
        ReferenceConfig(mode="custom", bundle=undeclared)


def test_engine_plan_and_render_never_discover_runtime(tmp_path: Path, monkeypatch) -> None:
    config = _analysis(tmp_path)
    root = _custom_root(tmp_path / "reference")
    config.reference = ReferenceConfig(mode="custom", root=root)

    def unexpected(*args, **kwargs):
        pytest.fail("plan/render discovered or activated the native runtime")

    monkeypatch.setattr("glycornascout.engine._runtime_for", unexpected)
    monkeypatch.setattr("glycornascout.engine.discover_runtime", unexpected)
    monkeypatch.setattr("glycornascout.engine.activated_runtime", unexpected)

    engine = WebserverEngine()
    task = engine.plan(config)
    result = engine.render_config(task)
    repeated = engine.render_config(task)
    assert result.candidates is None
    assert repeated.configuration == result.configuration
    assert {path.name for path in config.output_dir.iterdir()} == {
        "config.json",
        "effective.json",
    }


def test_custom_reference_root_executes_without_a_bundle(
    tmp_path: Path,
    monkeypatch,
) -> None:
    config = _analysis(tmp_path, execute=True)
    root = _custom_root(tmp_path / "reference")
    config.reference = ReferenceConfig(mode="custom", root=root)
    runtime = SimpleNamespace()
    captured: dict[str, object] = {}

    monkeypatch.setattr("glycornascout.engine._runtime_for", lambda selected: runtime)
    monkeypatch.setattr(
        "glycornascout.engine.activated_runtime",
        lambda selected: nullcontext(selected),
    )

    def execute_in_runtime(
        self,
        selected_config,
        workflow,
        output,
        reference_bundle,
        source_species,
        *,
        runtime,
    ):
        captured["reference_bundle"] = reference_bundle
        captured["runtime"] = runtime
        return "executed"

    monkeypatch.setattr(
        "glycornascout.engine.WebserverEngine._run_in_runtime",
        execute_in_runtime,
    )

    engine = WebserverEngine()
    task = engine.plan(config)
    engine.render_config(task)
    assert engine.execute(task) == "executed"

    archived = (
        config.output_dir / "analysis/reference-source/reference-root.zip"
    )
    assert captured == {"reference_bundle": archived, "runtime": runtime}
    with zipfile.ZipFile(archived) as archive:
        assert archive.namelist() == ["genome.fa", "web-reference.json"]


def test_operation_plan_is_idempotent_and_rejects_foreign_files(tmp_path: Path) -> None:
    config = {"execute": False, "operation": "tool"}
    effective = {"execute": False, "status": "planned", "operation": "tool"}
    plan = OperationPlan.build("tool", tmp_path / "plan", config, effective)
    plan.materialize()
    plan.materialize()
    assert {path.name for path in plan.output.iterdir()} == {"config.json", "effective.json"}

    (plan.output / "foreign.txt").write_text("keep\n", encoding="utf-8")
    with pytest.raises(Exception, match="outside the plan contract"):
        plan.materialize()


def test_operation_plan_rolls_back_partial_materialization(tmp_path: Path) -> None:
    plan = OperationPlan.build(
        "tool",
        tmp_path / "plan",
        {"execute": False, "operation": "tool"},
        {"execute": False, "status": "planned", "operation": "tool"},
    )
    plan.output.mkdir()
    (plan.output / "effective.json").mkdir()

    with pytest.raises(WorkflowError, match="regular file"):
        plan.materialize()

    assert not (plan.output / "config.json").exists()
    assert (plan.output / "effective.json").is_dir()


def test_operation_plan_normalizes_every_path_field(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    inline = ">query\nACGT\n"
    plan = OperationPlan.build(
        "tool",
        "plans/run",
        {
            "execute": False,
            "output_dir": "results/run",
            "result": "results/source",
            "output": "results/export.json",
            "query": inline,
            "target_fasta": "inputs/target.fa",
            "sites": "inputs/sites.tsv",
            "sequences": "inputs/sequences.fa",
            "reference_cache": "inputs/cache.tsv",
            "motif_resource_directory": "resources/motif",
        },
        {
            "execute": False,
            "status": "planned",
            "output_dir": "results/run",
        },
    )

    assert plan.output == tmp_path / "plans/run"
    assert plan.config["output_dir"] == str(tmp_path / "results/run")
    assert plan.config["result"] == str(tmp_path / "results/source")
    assert plan.config["output"] == str(tmp_path / "results/export.json")
    assert plan.config["target_fasta"] == str(tmp_path / "inputs/target.fa")
    assert plan.config["sites"] == str(tmp_path / "inputs/sites.tsv")
    assert plan.config["sequences"] == str(tmp_path / "inputs/sequences.fa")
    assert plan.config["reference_cache"] == str(tmp_path / "inputs/cache.tsv")
    assert plan.config["motif_resource_directory"] == str(tmp_path / "resources/motif")
    assert plan.config["query"] == inline
    assert plan.effective["output_dir"] == str(tmp_path / "results/run")

    plan.materialize()
    assert json.loads((plan.output / "config.json").read_text(encoding="utf-8")) == plan.config
    assert (
        json.loads((plan.output / "effective.json").read_text(encoding="utf-8")) == plan.effective
    )


def test_operation_plan_preserves_inline_fasta_in_path_lists(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    inline = ">query\nACGT\n"
    plan = OperationPlan.build(
        "tool",
        "plans/run",
        {
            "execute": False,
            "sequences": [inline, "inputs/sequences.fa"],
        },
        {"execute": False, "status": "planned"},
    )

    assert plan.config["sequences"] == [
        inline,
        str(tmp_path / "inputs/sequences.fa"),
    ]
    plan.materialize()
    assert json.loads((plan.output / "config.json").read_text(encoding="utf-8"))["sequences"] == [
        inline,
        str(tmp_path / "inputs/sequences.fa"),
    ]


def test_operation_plan_can_upgrade_a_same_directory_dry_run(tmp_path: Path) -> None:
    config = {"execute": False, "mode": "blast", "output_dir": "results/tool"}
    effective = {"execute": False, "status": "planned", "mode": "blast"}
    planned = OperationPlan.build("tool", tmp_path / "plan", config, effective)
    planned.materialize()

    upgraded = OperationPlan.build(
        "tool",
        tmp_path / "plan",
        {"execute": True, "mode": "blast", "output_dir": "results/tool"},
        {"execute": True, "status": "planned", "mode": "blast"},
    )
    upgraded.materialize()
    assert (
        json.loads((planned.output / "effective.json").read_text(encoding="utf-8"))["execute"]
        is True
    )

    changed = OperationPlan.build(
        "tool",
        tmp_path / "plan",
        {"execute": True, "mode": "motif", "output_dir": "results/tool"},
        {"execute": True, "status": "planned", "mode": "motif"},
    )
    with pytest.raises(WorkflowError, match=r"config\.mode"):
        changed.materialize()


def test_reference_plan_can_switch_to_offline_reuse_without_changing_sources(
    tmp_path: Path,
) -> None:
    config = {
        "execute": True,
        "action": "build",
        "allow_network": True,
        "sources": [{"role": "source__genome", "url": "https://example.test/genome.fa.gz"}],
    }
    effective = {
        "execute": True,
        "status": "planned",
        "action": "build",
        "allow_network": True,
    }
    online = OperationPlan.build("reference", tmp_path / "plan", config, effective)
    online.materialize()

    offline = OperationPlan.build(
        "reference",
        tmp_path / "plan",
        {**config, "allow_network": False},
        {**effective, "allow_network": False},
    )
    offline.materialize()
    assert (
        json.loads((offline.output / "config.json").read_text(encoding="utf-8"))["allow_network"]
        is False
    )

    changed = OperationPlan.build(
        "reference",
        tmp_path / "plan",
        {
            **config,
            "allow_network": False,
            "sources": [{"role": "source__genome", "url": "https://example.test/other.fa.gz"}],
        },
        {**effective, "allow_network": False},
    )
    with pytest.raises(WorkflowError, match=r"config\.sources\[0\]\.url"):
        changed.materialize()


def test_reference_plan_cannot_expand_an_offline_contract_back_to_online(
    tmp_path: Path,
) -> None:
    config = {"execute": True, "action": "build", "allow_network": False}
    effective = {
        "execute": True,
        "status": "planned",
        "action": "build",
        "allow_network": False,
    }
    offline = OperationPlan.build("reference", tmp_path / "plan", config, effective)
    offline.materialize()

    online = OperationPlan.build(
        "reference",
        tmp_path / "plan",
        {**config, "allow_network": True},
        {**effective, "allow_network": True},
    )
    with pytest.raises(WorkflowError, match=r"allow_network"):
        online.materialize()


def test_analysis_paths_remain_lexical_through_symlinked_parent(
    tmp_path: Path, monkeypatch
) -> None:
    actual = tmp_path / "actual"
    actual.mkdir()
    linked_parent = tmp_path / "linked-parent"
    try:
        linked_parent.symlink_to(actual, target_is_directory=True)
    except OSError as error:
        pytest.skip(f"Directory symlinks are unavailable: {error}")
    root = _custom_root(linked_parent / "reference")
    config = _analysis(tmp_path).model_copy(
        update={
            "species": "synthetic_fixture",
            "reference": ReferenceConfig(mode="custom", root=root),
            "output_dir": linked_parent / "job",
        }
    )

    def fail_resolve(self, *args, **kwargs):
        pytest.fail("planning resolved a filesystem path")

    monkeypatch.setattr(Path, "resolve", fail_resolve)
    task = TaskPlan.from_config(config)
    assert task.output == linked_parent / "job"
    assert task.config.output_dir == linked_parent / "job"
    assert task.config.reference.root == root
    assert task.effective.species == "custom"
    assert task.effective.requested_species == "synthetic_fixture"


def test_execution_rejects_symlink_mediated_reference_output_overlap(
    tmp_path: Path,
) -> None:
    actual = tmp_path / "actual"
    actual.mkdir()
    root = _custom_root(actual / "reference")
    linked_parent = tmp_path / "linked-parent"
    try:
        linked_parent.symlink_to(actual, target_is_directory=True)
    except OSError as error:
        pytest.skip(f"Directory symlinks are unavailable: {error}")

    payload = _analysis(tmp_path, execute=True).model_dump(mode="python")
    payload.update(
        reference=ReferenceConfig(mode="custom", root=root),
        output_dir=linked_parent / "reference/job",
    )
    config = AnalysisConfig.model_validate(payload)
    engine = WebserverEngine(runtime=SimpleNamespace())
    task = engine.plan(config)
    engine.render_config(task)

    with pytest.raises(WorkflowError, match="outside custom reference root"):
        engine.execute(task)


def test_custom_reference_overlap_is_rejected_in_both_directions(tmp_path: Path) -> None:
    root = _custom_root(tmp_path / "reference")
    payload = _analysis(tmp_path).model_dump(mode="python")
    payload.update(
        reference=ReferenceConfig(mode="custom", root=root),
        output_dir=root.parent,
    )
    with pytest.raises(ValidationError, match="outside custom reference root"):
        AnalysisConfig.model_validate(payload)


def test_dry_run_upgrades_in_place_and_bound_state_is_preserved(
    tmp_path: Path, monkeypatch
) -> None:
    engine = WebserverEngine()
    planned_config = _analysis(tmp_path, execute=False)
    engine.render_config(engine.plan(planned_config))

    changed = _analysis(tmp_path, execute=True).model_copy(update={"threads": 4})
    with pytest.raises(WorkflowError, match=r"config\.threads"):
        engine.render_config(engine.plan(changed))

    upgraded_config = _analysis(tmp_path, execute=True)
    upgraded = engine.plan(upgraded_config)
    engine.render_config(upgraded)
    effective = json.loads((upgraded.output / "effective.json").read_text(encoding="utf-8"))
    assert effective["execute"] is True
    assert effective["status"] == "planned"

    bound = upgraded.effective.model_copy(
        update={"status": "bound", "assembly": "GRCh38", "comparisons": []}
    )
    save_bound_effective(upgraded.output, bound)
    (upgraded.output / "analysis/result").mkdir(parents=True)
    (upgraded.output / "analysis/result/candidates.tsv").write_text(
        "candidate_id\ncandidate-1\n", encoding="utf-8"
    )
    rerun = engine.plan(_analysis(tmp_path, execute=True))
    engine.render_config(rerun)
    assert (
        json.loads((rerun.output / "effective.json").read_text(encoding="utf-8"))["status"]
        == "bound"
    )

    with pytest.raises(WorkflowError, match="bound task cannot be downgraded"):
        engine.render_config(engine.plan(_analysis(tmp_path, execute=False)))


def test_failed_executable_task_can_retry_only_its_exact_contract(tmp_path: Path) -> None:
    config = _analysis(tmp_path, execute=True)
    config.samples[0].fastq1.write_bytes(b"@read\nACGT\n+\nIIII\n")
    config.samples[0].fastq2.write_bytes(b"@read\nTGCA\n+\nIIII\n")
    task = TaskPlan.from_config(config)
    task.materialize()
    lifecycle = {
        "schema_version": 2,
        "status": "failed",
        "recoverable": True,
        "workflow": task.effective.workflow,
        "contract_sha256": analysis_contract_sha256(
            task.config.model_dump(mode="json"),
            task.effective.model_dump(mode="json"),
        ),
        "inputs": analysis_input_signatures(task.config),
    }
    (task.output / ANALYSIS_RUN_STATE).write_text(json.dumps(lifecycle), encoding="utf-8")
    (task.output / ANALYSIS_RUN_LOCK).write_text("pid=123\n", encoding="ascii")
    snapshot = (
        task.output / "analysis/reference-source/reference-root.zip"
    )
    snapshot.parent.mkdir(parents=True)
    snapshot.write_bytes(b"verified snapshot placeholder")
    legacy_snapshot = task.output / "analysis/native/reference-root.zip"
    legacy_snapshot.parent.mkdir(parents=True)
    legacy_snapshot.write_bytes(b"legacy snapshot placeholder")
    (task.output / "native-template").mkdir()
    (task.output / "native-template/partial.txt").write_text("partial\n", encoding="utf-8")
    binding = task.output / "reference-source-binding.json"
    binding.write_text('{"schema_version": 1}\n', encoding="utf-8")

    TaskPlan.from_config(config).materialize()
    assert binding.read_text(encoding="utf-8") == '{"schema_version": 1}\n'
    assert snapshot.read_bytes() == b"verified snapshot placeholder"
    assert legacy_snapshot.read_bytes() == b"legacy snapshot placeholder"

    changed = _analysis(tmp_path, execute=True).model_copy(update={"threads": 7})
    with pytest.raises(WorkflowError, match=r"config\.threads"):
        TaskPlan.from_config(changed).materialize()

    config.samples[0].fastq1.write_bytes(b"@changed\nACGT\n+\nIIII\n")
    with pytest.raises(WorkflowError, match="lifecycle inputs differ"):
        TaskPlan.from_config(config).materialize()

    (task.output / "foreign.txt").write_text("keep\n", encoding="utf-8")
    with pytest.raises(WorkflowError, match="outside the resumable task lifecycle"):
        TaskPlan.from_config(config).materialize()


def test_failed_lifecycle_tamper_fails_closed(tmp_path: Path) -> None:
    config = _analysis(tmp_path, execute=True)
    task = TaskPlan.from_config(config)
    task.materialize()
    lifecycle = json.loads(
        json.dumps(
            {
                "schema_version": 2,
                "status": "staging",
                "recoverable": True,
                "workflow": task.effective.workflow,
                "contract_sha256": "0" * 64,
            }
        )
    )
    (task.output / ANALYSIS_RUN_STATE).write_text(json.dumps(lifecycle), encoding="utf-8")
    with pytest.raises(WorkflowError, match="lifecycle contract differs"):
        TaskPlan.from_config(config).materialize()


def test_dry_run_to_execute_reaches_the_runtime_once(tmp_path: Path, monkeypatch) -> None:
    from contextlib import nullcontext
    from types import SimpleNamespace

    engine = WebserverEngine()
    engine.render_config(engine.plan(_analysis(tmp_path, execute=False)))
    calls: list[str] = []

    def run_in_runtime(
        self, config, workflow, output, reference_bundle, source_species, *, runtime
    ):
        calls.append(workflow.public_id)
        return "executed"

    monkeypatch.setattr("glycornascout.engine._runtime_for", lambda config: SimpleNamespace())
    monkeypatch.setattr("glycornascout.engine.activated_runtime", lambda runtime: nullcontext())
    monkeypatch.setattr(WebserverEngine, "_run_in_runtime", run_in_runtime)
    assert engine.execute(engine.plan(_analysis(tmp_path, execute=True))) == "executed"
    assert calls == ["MERR-HRP-seq"]


def test_tool_config_rejects_silent_or_ambiguous_fields(tmp_path: Path) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    query = tmp_path / "query.fa"
    result = tmp_path / "result"
    result.mkdir()
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    positive.write_text(">p1\nACGT\n", encoding="utf-8")
    control.write_text(">c1\nTGCA\n", encoding="utf-8")
    annotations.write_text("label\tsequence_id\npositive\tp1\n", encoding="utf-8")
    query.write_text(">q\nACGT\n", encoding="utf-8")

    ToolConfig(
        mode="motif",
        output_dir=tmp_path / "motif",
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
    )
    rna_config = ToolConfig(
        mode="motif",
        motif_mode="rna",
        output_dir=tmp_path / "motif-rna",
        species="human",
        positive_fasta=positive,
        control_fasta=control,
        motif_annotations=annotations,
    )
    assert rna_config.motif_mode == "rna"
    assert rna_config.workflow is None
    with pytest.raises(ValidationError, match="selected motif input form"):
        ToolConfig(
            mode="motif",
            output_dir=tmp_path / "motif",
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            query=query,
        )
    with pytest.raises(ValidationError, match="selected motif input form"):
        ToolConfig(
            mode="motif",
            output_dir=tmp_path / "mixed-motif",
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            positive_fasta=positive,
        )
    with pytest.raises(ValidationError, match="RNA-level motif accepts"):
        ToolConfig(
            mode="motif",
            motif_mode="rna",
            output_dir=tmp_path / "rna-from-result",
            species="human",
            positive_fasta=positive,
            control_fasta=control,
            site_result=result,
        )
    with pytest.raises(ValidationError, match="RNA-level motif requires"):
        ToolConfig(
            mode="motif",
            motif_mode="rna",
            output_dir=tmp_path / "missing-control",
            species="human",
            positive_fasta=positive,
        )
    with pytest.raises(ValidationError, match="motif inputs do not apply"):
        ToolConfig(
            mode="blast",
            output_dir=tmp_path / "blast",
            query=query,
            target_fasta=query,
            workflow="GlycoRNA RT-stop mapping",
        )
    with pytest.raises(ValidationError, match="result_dir requires"):
        ToolConfig(
            mode="blast",
            output_dir=tmp_path / "blast",
            query=query,
            result_dir=result,
        )
    with pytest.raises(ValidationError, match="rna_id and rna_name require result_dir"):
        ToolConfig(
            mode="blast",
            output_dir=tmp_path / "blast",
            query=query,
            target_fasta=query,
            rna_id="URS1",
        )


def test_analysis_config_rejects_unconsumed_sample_metadata() -> None:
    with pytest.raises(ValidationError, match="sample metadata is not consumed"):
        SampleConfig(
            sample_id="input",
            fastq1=Path("input.fastq.gz"),
            metadata={"donor": "masked"},
        )


def test_custom_reference_root_must_not_contain_the_task_output(tmp_path: Path) -> None:
    root = _custom_root(tmp_path / "reference")
    config = _analysis(tmp_path).model_dump(mode="python")
    config.update(
        reference=ReferenceConfig(mode="custom", root=root),
        output_dir=root / "task",
    )
    with pytest.raises(ValidationError, match="outside custom reference root"):
        AnalysisConfig.model_validate(config)


@pytest.mark.parametrize(
    ("field", "value", "message"),
    [
        ("assay", "MERR-HRP-seq", "sample.assay requires template_role"),
        (
            "library_structure",
            "illumina",
            "sample.library_structure requires template_role",
        ),
    ],
)
def test_sample_role_dependent_fields_require_template_role(
    field: str,
    value: str,
    message: str,
) -> None:
    with pytest.raises(ValidationError, match=message):
        SampleConfig(
            sample_id="input",
            fastq1=Path("input.fastq.gz"),
            **{field: value},
        )


def test_reference_build_action_requires_explicit_execution(tmp_path: Path) -> None:
    with pytest.raises(ValidationError, match="execute must be true"):
        ReferenceBuildConfig(
            workflow="MERR HRP-seq",
            species="human",
            output_dir=tmp_path / "reference",
            action="download",
            execute=False,
        )
    selected = ReferenceBuildConfig(
        workflow="MERR HRP-seq",
        species="Homo sapiens",
        output_dir=tmp_path / "reference",
    )
    assert selected.species == "human"
    assert selected.plan_dir == tmp_path / "reference/plan"
    assert selected.execute is False
    template_directory = tmp_path / "template-directory"
    template_directory.mkdir()
    with pytest.raises(ValidationError, match="must be a file path"):
        ReferenceBuildConfig(
            workflow="MERR HRP-seq",
            species="human",
            output_dir=tmp_path / "reference",
            write_template=template_directory,
        )


def test_all_cli_dry_runs_are_side_effect_free(tmp_path: Path, monkeypatch) -> None:
    def unexpected(*args, **kwargs):
        pytest.fail("dry-run performed an external side effect")

    monkeypatch.setattr(cli, "_runtime", unexpected)
    monkeypatch.setattr(cli, "configure_logging", unexpected)
    monkeypatch.setattr("glycornascout.engine._runtime_for", unexpected)
    monkeypatch.setattr("glycornascout.engine.discover_runtime", unexpected)
    monkeypatch.setattr("glycornascout.engine.activated_runtime", unexpected)
    monkeypatch.setattr("glycornascout.api.discover_runtime", unexpected)
    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", unexpected)
    monkeypatch.setattr("subprocess.run", unexpected)
    monkeypatch.setattr("urllib.request.urlopen", unexpected)

    config = _analysis(tmp_path, execute=True)
    config_path = tmp_path / "analysis.yml"
    config_path.write_text(
        "\n".join(
            [
                "workflow: MERR HRP-seq",
                "species: human",
                "reference:",
                "  mode: prepared",
                "samples:",
                "  - sample_id: input",
                "    condition: label_enriched",
                "    cohort: cohort",
                "    replicate: '1'",
                "    template_role: SRR23851082",
                f"    fastq1: {tmp_path / 'input.fastq.gz'}",
                f"    fastq2: {tmp_path / 'input_2.fastq.gz'}",
                f"output_dir: {config.output_dir}",
                "execute: true",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    query = tmp_path / "query.fa"
    target = tmp_path / "target.fa"
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    query.write_text(">q\nACGT\n", encoding="utf-8")
    target.write_text(">t\nACGT\n", encoding="utf-8")
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    positive.write_text(">p1\nACGT\n", encoding="utf-8")
    control.write_text(">c1\nTGCA\n", encoding="utf-8")
    annotations.write_text("label\tsequence_id\npositive\tp1\n", encoding="utf-8")
    result_dir = tmp_path / "result"
    result_dir.mkdir()
    export_output = tmp_path / "export.json"

    path_before = list(sys.path)
    env_before = dict(os.environ)
    runner = CliRunner()
    commands = [
        ["identify", "--config", str(config_path), "--dry-run"],
        [
            "reference",
            "--workflow",
            "MERR HRP-seq",
            "--species",
            "human",
            "--out",
            str(tmp_path / "reference"),
            "--dry-run",
        ],
        [
            "export",
            "--result",
            str(result_dir),
            "--kind",
            "reproduction",
            "--out",
            str(export_output),
            "--dry-run",
        ],
        [
            "tool",
            "--blast",
            "--query",
            str(query),
            "--target",
            str(target),
            "--out",
            str(tmp_path / "tool"),
            "--dry-run",
        ],
        [
            "tool",
            "--secondary-structure",
            "--query",
            str(query),
            "--target",
            str(target),
            "--out",
            str(tmp_path / "structure-tool"),
            "--dry-run",
        ],
        [
            "tool",
            "--motif",
            "--workflow",
            "GlycoRNA RT-stop mapping",
            "--species",
            "human",
            "--sites",
            str(sites),
            "--sequences",
            str(sequences),
            "--out",
            str(tmp_path / "motif-tool"),
            "--dry-run",
        ],
        [
            "tool",
            "--motif",
            "--motif-mode",
            "rna",
            "--species",
            "human",
            "--positive-fasta",
            str(positive),
            "--control-fasta",
            str(control),
            "--motif-annotations",
            str(annotations),
            "--out",
            str(tmp_path / "motif-rna-tool"),
            "--dry-run",
        ],
    ]
    for argv in commands:
        result = runner.invoke(app, argv)
        assert result.exit_code == 0, (argv, result.exception, result.output)

    ambiguous = runner.invoke(
        app,
        [
            "reference",
            "--workflow",
            "MERR HRP-seq",
            "--species",
            "human",
            "--out",
            str(tmp_path / "ambiguous-reference"),
            "--download",
            "--build",
        ],
    )
    assert ambiguous.exit_code != 0
    assert "choose either --download or --build" in _plain_output(ambiguous.output)
    assert not (tmp_path / "ambiguous-reference").exists()

    assert {path.name for path in config.output_dir.iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "reference/plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (export_output.parent / "export.json.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "tool/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "structure-tool/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "motif-tool/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "motif-rna-tool/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert not export_output.exists()
    assert not (tmp_path / "tool/selected-target.fa").exists()
    assert list(sys.path) == path_before
    assert dict(os.environ) == env_before


def test_python_api_tool_and_export_dry_runs_do_not_discover_runtime(
    tmp_path: Path, monkeypatch
) -> None:
    def unexpected(*args, **kwargs):
        pytest.fail("Python API dry-run discovered the native runtime")

    monkeypatch.setattr("glycornascout.api.discover_runtime", unexpected)
    monkeypatch.setattr("glycornascout.engine._runtime_for", unexpected)
    monkeypatch.setattr("glycornascout.engine.activated_runtime", unexpected)
    monkeypatch.setattr("glycornascout.autobuild.httpx.Client", unexpected)
    monkeypatch.setattr("subprocess.run", unexpected)
    monkeypatch.setattr("urllib.request.urlopen", unexpected)
    client = GlycoRNAScout(tmp_path / "missing-runtime")
    query = tmp_path / "query.fa"
    target = tmp_path / "target.fa"
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    query.write_text(">q\nACGT\n", encoding="utf-8")
    target.write_text(">t\nACGT\n", encoding="utf-8")
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    positive.write_text(">p1\nACGT\n", encoding="utf-8")
    control.write_text(">c1\nTGCA\n", encoding="utf-8")
    annotations.write_text("label\tsequence_id\npositive\tp1\n", encoding="utf-8")
    result_dir = tmp_path / "result"
    result_dir.mkdir()

    identify_plan = client.identify(_analysis(tmp_path))
    blast_plan = client.blast(
        query=query,
        target=target,
        output_dir=tmp_path / "blast",
        execute=False,
    )
    structure_plan = client.secondary_structure(
        query=query,
        target=target,
        output_dir=tmp_path / "structure",
        execute=False,
    )
    motif_plan = client.motif(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=tmp_path / "motif",
        execute=False,
    )
    rna_motif_plan = client.motif(
        motif_mode="rna",
        species="human",
        positive_fasta=positive,
        control_fasta=control,
        motif_annotations=annotations,
        output_dir=tmp_path / "motif-rna",
        execute=False,
    )
    export_plan = client.export(
        result=result_dir,
        kind="reproduction",
        output=tmp_path / "export.json",
        execute=False,
    )
    assert identify_plan.candidates is None
    assert blast_plan["execute"] is False
    assert structure_plan["execute"] is False
    assert motif_plan["execute"] is False
    assert rna_motif_plan["execute"] is False
    assert export_plan["execute"] is False
    blast_config = json.loads((tmp_path / "blast/.plan/config.json").read_text(encoding="utf-8"))
    structure_config = json.loads(
        (tmp_path / "structure/.plan/config.json").read_text(encoding="utf-8")
    )
    motif_config = json.loads((tmp_path / "motif/.plan/config.json").read_text(encoding="utf-8"))
    rna_motif_config = json.loads(
        (tmp_path / "motif-rna/.plan/config.json").read_text(encoding="utf-8")
    )
    export_config = json.loads(
        (tmp_path / "export.json.plan/config.json").read_text(encoding="utf-8")
    )
    assert blast_config["mode"] == "blast"
    assert blast_config["query"] == str(query)
    assert blast_config["target_fasta"] == str(target)
    assert blast_config["blast_task"] == "blastn-short"
    assert blast_config["evalue"] == 10.0
    assert structure_config["mode"] == "secondary-structure"
    assert structure_config["sequence_scope"] == "candidate"
    assert motif_config["mode"] == "motif"
    assert motif_config["workflow"] == "GlycoRNA-RT-stop-mapping"
    assert motif_config["species"] == "human"
    assert rna_motif_config["mode"] == "motif"
    assert rna_motif_config["motif_mode"] == "rna"
    assert rna_motif_config["positive_fasta"] == str(positive)
    assert rna_motif_config["control_fasta"] == str(control)
    assert rna_motif_config["motif_annotations"] == str(annotations)
    assert rna_motif_config["workflow"] is None
    assert export_config["kind"] == "reproduction"
    assert export_config["result"] == str(result_dir)
    assert export_config["output"] == str(tmp_path / "export.json")
    assert {path.name for path in (tmp_path / "job").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "blast/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "structure/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "motif/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "motif-rna/.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    assert {path.name for path in (tmp_path / "export.json.plan").iterdir()} == {
        "config.json",
        "effective.json",
    }


def test_python_api_preflight_failures_leave_separate_plan_and_no_output(
    tmp_path: Path,
    monkeypatch,
) -> None:
    runtime = SimpleNamespace(
        binary=lambda name: None,
        runtime_directory=tmp_path / "runtime",
        python_executable=Path("/usr/bin/python"),
    )
    client = GlycoRNAScout(runtime=runtime)
    bad = tmp_path / "bad.fa"
    bad.write_bytes(b"\xff\xfe\x00invalid")
    valid = tmp_path / "valid.fa"
    valid.write_text(">valid\nACGT\n", encoding="utf-8")
    resource = tmp_path / "runtime/motif-resources"
    resource.mkdir(parents=True)
    sites = tmp_path / "sites.tsv"
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")

    blast_output = tmp_path / "blast-output"
    blast_plan = tmp_path / "plans/blast"
    with pytest.raises(ToolError, match="Could not read"):
        client.blast(
            query=bad,
            target=valid,
            output_dir=blast_output,
            plan_dir=blast_plan,
        )
    assert {path.name for path in blast_plan.iterdir()} == {"config.json", "effective.json"}
    assert not blast_output.exists()

    structure_output = tmp_path / "structure-output"
    structure_plan = tmp_path / "plans/structure"
    with pytest.raises(ToolError, match="Could not read"):
        client.secondary_structure(
            query=valid,
            target=bad,
            output_dir=structure_output,
            plan_dir=structure_plan,
        )
    assert {path.name for path in structure_plan.iterdir()} == {"config.json", "effective.json"}
    assert not structure_output.exists()

    motif_output = tmp_path / "motif-output"
    motif_plan = tmp_path / "plans/motif"
    with pytest.raises(ToolError, match="Could not read"):
        client.motif(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=bad,
            sites=sites,
            output_dir=motif_output,
            plan_dir=motif_plan,
            resource_directory=resource,
        )
    assert {path.name for path in motif_plan.iterdir()} == {"config.json", "effective.json"}
    assert not motif_output.exists()

    result = tmp_path / "result"
    (result / "analysis/result").mkdir(parents=True)
    (result / "analysis/result/candidates.tsv").write_text("candidate_id\n", encoding="utf-8")
    (result / "config.yaml").write_bytes(b"\xff\xfe\x00invalid")
    (result / COMPATIBILITY_MARKER).write_text(
        json.dumps(
            {
                "schema_version": 1,
                "kind": "legacy-result",
                "status": "committed",
                "candidate_namespace": "native",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    export_output = tmp_path / "reproduction.json"
    export_plan = tmp_path / "plans/export"
    with pytest.raises(ResultError, match="saved task configuration") as captured:
        client.export(
            result=result,
            kind="reproduction",
            output=export_output,
            plan_dir=export_plan,
        )
    assert "UnicodeDecodeError" not in str(captured.value)
    assert {path.name for path in export_plan.iterdir()} == {"config.json", "effective.json"}
    assert not export_output.exists()


def test_site_motif_preparation_bad_config_leaves_no_output(tmp_path: Path) -> None:
    from glycornascout.site_evidence import prepare_site_motif_inputs

    result = tmp_path / "result"
    result.mkdir()
    (result / "config.yaml").write_bytes(b"\xff\xfe\x00invalid")
    output = tmp_path / "missing-parent" / "motif-inputs"
    with pytest.raises(ResultError, match="saved task configuration") as captured:
        prepare_site_motif_inputs(
            result,
            runtime=SimpleNamespace(),
            output_dir=output,
        )
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


def test_tool_cli_result_selection_does_not_precreate_output(
    tmp_path: Path,
    monkeypatch,
) -> None:
    result_dir = tmp_path / "result"
    result_dir.mkdir()
    query = tmp_path / "query.fa"
    query.write_text(">query\nACGT\n", encoding="utf-8")
    output = tmp_path / "missing-parent/tool"
    plan = tmp_path / "plans/tool"
    runtime = SimpleNamespace(
        binary=lambda name: tmp_path / "blastn",
        runtime_directory=tmp_path / "runtime",
        python_executable=Path("/usr/bin/python"),
    )

    monkeypatch.setattr(cli, "_runtime", lambda _project_root: runtime)
    monkeypatch.setattr(
        cli.ResultRepository,
        "fasta",
        lambda *args, **kwargs: ">selected\nACGT\n",
    )

    def fail_preflight(self, **kwargs):
        assert not output.exists()
        assert kwargs["target"].read_text(encoding="utf-8") == ">selected\nACGT\n"
        raise ToolError("target preflight failed")

    monkeypatch.setattr("glycornascout.tools.BlastTool.run", fail_preflight)
    completed = CliRunner().invoke(
        app,
        [
            "tool",
            "--blast",
            "--result",
            str(result_dir),
            "--rna-id",
            "rna-1",
            "--query",
            str(query),
            "--out",
            str(output),
            "--plan-dir",
            str(plan),
        ],
    )
    assert completed.exit_code != 0
    assert {path.name for path in plan.iterdir()} == {"config.json", "effective.json"}
    assert not output.exists()
    assert not output.parent.exists()


def test_tool_cli_site_preparation_does_not_create_output_before_resource_check(
    tmp_path: Path,
    monkeypatch,
) -> None:
    result_dir = tmp_path / "result"
    result_dir.mkdir()
    output = tmp_path / "missing-parent/motif"
    plan = tmp_path / "plans/motif"
    runtime = SimpleNamespace(
        runtime_directory=tmp_path / "runtime",
        python_executable=Path("/usr/bin/python"),
    )

    def prepare(_result, *, output_dir, **_kwargs):
        staging = Path(output_dir)
        staging.mkdir(parents=True)
        sequences = staging / "sequences.fasta"
        sites = staging / "sites.tsv"
        summary = staging / "site-motif-summary.json"
        sequences.write_text(">s1\nACGT\n", encoding="utf-8")
        sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
        summary.write_text("{}\n", encoding="utf-8")
        return SimpleNamespace(
            sequences=sequences,
            sites=sites,
            summary=summary,
            workflow="GlycoRNA-RT-stop-mapping",
            species="human",
            as_dict=lambda: {
                "sequences": str(sequences),
                "sites": str(sites),
                "summary": str(summary),
            },
        )

    monkeypatch.setattr(cli, "_runtime", lambda _project_root: runtime)
    monkeypatch.setattr(
        "glycornascout.site_evidence.prepare_site_motif_inputs",
        prepare,
    )
    completed = CliRunner().invoke(
        app,
        [
            "tool",
            "--motif",
            "--site-result",
            str(result_dir),
            "--out",
            str(output),
            "--plan-dir",
            str(plan),
        ],
    )
    assert completed.exit_code != 0
    assert isinstance(completed.exception, ToolError)
    assert "motif-library prepare" in str(completed.exception)
    assert {path.name for path in plan.iterdir()} == {"config.json", "effective.json"}
    assert not output.exists()
    assert not output.parent.exists()


def test_tool_cli_rna_motif_forwards_complete_fasta_contract(tmp_path: Path, monkeypatch) -> None:
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    positive.write_text(">p1\nACGU\n", encoding="utf-8")
    control.write_text(">c1\nUGCA\n", encoding="utf-8")
    annotations.write_text("label\tsequence_id\npositive\tp1\n", encoding="utf-8")
    output_dir = tmp_path / "motif-rna"
    monkeypatch.setattr(cli, "_runtime", lambda _project_root: object())
    seen: dict[str, object] = {}

    def run_motif(self, **kwargs):
        seen.update(kwargs)
        return {"mode": kwargs["motif_mode"], "methods": list(kwargs["methods"])}

    monkeypatch.setattr("glycornascout.tools.MotifTool.run", run_motif)
    result = CliRunner().invoke(
        app,
        [
            "tool",
            "--motif",
            "--motif-mode",
            "rna",
            "--species",
            "human",
            "--positive-fasta",
            str(positive),
            "--control-fasta",
            str(control),
            "--motif-annotations",
            str(annotations),
            "--motif-methods",
            "ame,fimo",
            "--out",
            str(output_dir),
        ],
    )
    assert result.exit_code == 0, (result.exception, result.output)
    assert json.loads(result.stdout)["mode"] == "rna"
    assert seen["motif_mode"] == "rna"
    assert seen["workflow"] is None
    assert seen["positive_fasta"] == positive
    assert seen["control_fasta"] == control
    assert seen["motif_annotations"] == annotations
    config = json.loads((output_dir / ".plan/config.json").read_text(encoding="utf-8"))
    assert config["motif_mode"] == "rna"
    assert config["positive_fasta"] == str(positive)
    assert config["control_fasta"] == str(control)
    assert config["motif_annotations"] == str(annotations)


def test_reference_plan_api_materializes_only_its_plan_directory(tmp_path: Path) -> None:
    client = GlycoRNAScout(tmp_path / "missing-runtime")
    plan = client.reference_plan("MERR HRP-seq", "human", tmp_path / "reference")
    summary = plan.as_dict()
    assert summary["execute"] is False
    assert summary["workflow"] == "MERR-HRP-seq"
    assert summary["species"] == "human"
    assert {path.name for path in (tmp_path / "reference/plan").iterdir()} == {
        "config.json",
        "effective.json",
    }
    reference_config = json.loads(
        (tmp_path / "reference/plan/config.json").read_text(encoding="utf-8")
    )
    assert reference_config["action"] == "plan"
    assert reference_config["execute"] is False
    assert reference_config["workflow"] == "MERR-HRP-seq"
    assert reference_config["species"] == "human"
    assert not (tmp_path / "reference/auto-build.yml").exists()


def _scoops_config(
    tmp_path: Path,
    groups: dict[str, tuple[int, int]],
) -> AnalysisConfig:
    samples: list[SampleConfig] = []
    for group, (input_count, capture_count) in groups.items():
        for condition, count in (("Input", input_count), ("SCOOPS", capture_count)):
            for index in range(1, count + 1):
                samples.append(
                    SampleConfig(
                        sample_id=f"{group.lower()}-{condition.lower()}-{index}",
                        condition=condition,
                        group=group,
                        replicate=str(index),
                        fastq1=tmp_path / f"{group}-{condition}-{index}.fastq",
                    )
                )
    return AnalysisConfig(
        workflow="SCOOPS-seq",
        species="human",
        reference=ReferenceConfig(mode="prepared"),
        samples=samples,
        output_dir=tmp_path / "scoops",
        validate_fastq=False,
        execute=False,
    )


@pytest.mark.parametrize(
    ("input_count", "capture_count"),
    [(1, 1), (2, 2), (3, 3), (5, 5), (3, 5)],
)
def test_scoops_planning_accepts_dynamic_input_and_capture_library_counts(
    tmp_path: Path,
    input_count: int,
    capture_count: int,
) -> None:
    config = _scoops_config(tmp_path, {"WT": (input_count, capture_count)})
    assert len(config.samples) == input_count + capture_count
    assert {sample.condition for sample in config.samples} == {"Input", "SCOOPS"}
    assert {sample.group for sample in config.samples} == {"WT"}


def test_scoops_planning_supports_independent_groups_with_different_counts(
    tmp_path: Path,
) -> None:
    config = _scoops_config(tmp_path, {"WT": (1, 3), "KO": (4, 1)})
    assert len(config.samples) == 9
    for group, expected in {"WT": (1, 3), "KO": (4, 1)}.items():
        selected = [sample for sample in config.samples if sample.group == group]
        assert (
            sum(sample.condition == "Input" for sample in selected),
            sum(sample.condition == "SCOOPS" for sample in selected),
        ) == expected


def test_scoops_historical_eight_library_roles_remain_reproducible(tmp_path: Path) -> None:
    from glycornascout.engine import _sample_design

    contract = workflow_contract("SCOOPS-seq")
    assert len(contract.sample_roles) == 8
    samples = [
        SampleConfig(
            sample_id=role.template_role,
            condition=role.condition,
            template_role=role.template_role,
            fastq1=tmp_path / f"{role.template_role}_1.fastq.gz",
            fastq2=(tmp_path / f"{role.template_role}_2.fastq.gz" if role.paired_end else None),
        )
        for role in contract.sample_roles
    ]
    config = AnalysisConfig(
        workflow="SCOOPS-seq",
        species="human",
        reference=ReferenceConfig(mode="prepared"),
        samples=samples,
        output_dir=tmp_path / "historical-scoops",
        validate_fastq=False,
        execute=False,
    )
    rows = [
        _sample_design("SCOOPS-seq", sample, index)[0]
        for index, sample in enumerate(config.samples, start=1)
    ]

    assert {(row["group_id"], row["condition"]) for row in rows} == {
        ("WT", "Input"),
        ("WT", "SCOOPS"),
        ("KO", "Input"),
        ("KO", "SCOOPS"),
    }
    assert sum(row["condition"] == "Input" for row in rows) == 4
    assert sum(row["condition"] == "SCOOPS" for row in rows) == 4


def test_scoops_planning_rejects_group_without_both_conditions(tmp_path: Path) -> None:
    with pytest.raises(ConfigurationError, match="requires Input and SCOOPS"):
        _scoops_config(tmp_path, {"WT": (2, 0), "KO": (2, 2)})


def test_scoops_planning_rejects_unknown_condition_before_execution(tmp_path: Path) -> None:
    with pytest.raises(ConfigurationError, match="Input or SCOOPS"):
        AnalysisConfig(
            workflow="SCOOPS-seq",
            species="human",
            reference=ReferenceConfig(mode="prepared"),
            samples=[
                SampleConfig(
                    sample_id="input",
                    condition="Input",
                    group="WT",
                    fastq1=tmp_path / "input.fastq",
                ),
                SampleConfig(
                    sample_id="other",
                    condition="Input_OTHER",
                    group="WT",
                    fastq1=tmp_path / "other.fastq",
                ),
            ],
            output_dir=tmp_path / "invalid-scoops",
            validate_fastq=False,
            execute=False,
        )
