import hashlib
import json
import subprocess
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest
import yaml

from glycornascout.config import (
    AnalysisConfig,
    MotifConfig,
    ReferenceConfig,
    SampleConfig,
)
from glycornascout.engine import (
    AnalysisResult,
    _bind_fastq_names,
    _check_fastq_pairs_by_run,
    _execute_native,
    _remove_intermediate_data,
    _run_configured_motif,
    _sample_design,
    build_design,
)
from glycornascout.errors import ConfigurationError, WorkflowError
from glycornascout.template_adapter import _restore_public_design


def test_restore_public_design_never_rewrites_native_adapter(tmp_path: Path) -> None:
    snapshot = tmp_path / "native-template"
    script = snapshot / "main/src/cell24-analysis.py"
    script.parent.mkdir(parents=True)
    script.write_text("print('complete package adapter')\n", encoding="utf-8")
    before = hashlib.sha256(script.read_bytes()).hexdigest()
    native = snapshot / "main/config/config.json"
    native.parent.mkdir(parents=True)
    native.write_text('{"web_design": {}}', encoding="utf-8")
    design = {
        "pipeline_id": "cell24",
        "analysis_parameters": {"fdr": 0.02},
        "target_rna_types": ["tRNA"],
    }
    payload = {
        "web_design": {},
        "adapter_contract": {"engine_key": "cell24"},
        "web_provenance": {
            "original_payload_sha256": {"main/src/cell24-analysis.py": before},
            "task_payload_sha256": {"main/src/cell24-analysis.py": before},
            "task_changes": {},
        },
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(payload), encoding="utf-8")
    receipt = tmp_path / "task-binding.json"
    receipt.write_text("{}", encoding="utf-8")

    _restore_public_design(config, design, type_subset=True)

    assert hashlib.sha256(script.read_bytes()).hexdigest() == before
    restored = yaml.safe_load(config.read_text(encoding="utf-8"))
    assert restored["web_design"] == design
    saved = json.loads(receipt.read_text(encoding="utf-8"))
    assert saved["config_sha256"] == hashlib.sha256(config.read_bytes()).hexdigest()
    assert saved["task_changes"] == {}
    assert saved["target_rna_types"] == ["tRNA"]


def test_named_fastq_pairs_are_bound_and_checked_per_run(tmp_path: Path, monkeypatch) -> None:
    schema = ModuleType("glycoserver.sample_schema")
    names = [
        f"sample=a__group=g__condition=Test__run={run}__read={mate}.fastq"
        for mate, run in (("R1", 1), ("R1", 2), ("R2", 2), ("R2", 1))
    ]
    schema.parse_filename = lambda name, contract: (".fastq", {"name": name})

    def assign(samples, lookup, entries, contract):
        assert len(samples) == 1 and contract == "surface"
        assert all(
            entries[key]["parsed"]["name"] == value
            for key, value in zip(lookup, names, strict=True)
        )
        samples[0]["read2_keys"].reverse()

    schema.validate_file_assignments = assign
    worker = ModuleType("glycoserver.literature_worker")
    worker.check_pairs = lambda design, paths: assert_run_pairs(design, paths)

    def assert_run_pairs(design, paths):
        assert [(row["read1_keys"], row["read2_keys"]) for row in design["samples"]] == [
            (["a1"], ["b1"]),
            (["a2"], ["b2"]),
        ]
        assert len(paths) == 4

    monkeypatch.setitem(sys.modules, schema.__name__, schema)
    monkeypatch.setitem(sys.modules, worker.__name__, worker)
    sample = SampleConfig(
        sample_id="a",
        condition="Test",
        group="g",
        fastq1=[tmp_path / name for name in names[:2]],
        fastq2=[tmp_path / name for name in names[2:]],
    )
    paths = dict(
        zip(("a1", "a2", "b2", "b1"), (str(tmp_path / name) for name in names), strict=True)
    )
    design = {
        "pipeline_id": "surface",
        "samples": [{"sample_id": "a", "read1_keys": ["a1", "a2"], "read2_keys": ["b2", "b1"]}],
    }
    _bind_fastq_names(design, paths, [sample])
    _check_fastq_pairs_by_run(design, paths)
    paths["a2"] = paths["a1"]
    with pytest.raises(ConfigurationError, match="already assigned"):
        _bind_fastq_names(design, paths, [sample])


@pytest.mark.parametrize("failure", ["mixed", "parse", "validate"])
def test_named_fastq_binding_rejects_inconsistent_contracts(
    tmp_path: Path, monkeypatch, failure: str
) -> None:
    schema = ModuleType("glycoserver.sample_schema")
    names = [
        "sample=a__run=1__read=R1.fastq",
        "sample=a__run=2__read=R1.fastq",
    ]
    if failure == "mixed":
        names[1] = "plain.fastq"

    def parse(name, contract):
        if failure == "parse":
            raise ValueError("invalid sample filename")
        return ".fastq", {"name": name}

    def validate(*args):
        if failure == "validate":
            raise ValueError("inconsistent run metadata")

    schema.parse_filename = parse
    schema.validate_file_assignments = validate
    monkeypatch.setitem(sys.modules, schema.__name__, schema)
    sample = SampleConfig(
        sample_id="a",
        condition="Test",
        fastq1=[tmp_path / name for name in names],
    )
    design = {
        "pipeline_id": "surface",
        "samples": [
            {
                "sample_id": "a",
                "read1_keys": ["a1", "a2"],
                "read2_keys": [],
            }
        ],
    }
    paths = {
        "a1": str(tmp_path / names[0]),
        "a2": str(tmp_path / names[1]),
    }

    with pytest.raises(
        ConfigurationError,
        match={
            "mixed": "one FASTQ naming convention",
            "parse": "invalid sample filename",
            "validate": "inconsistent run metadata",
        }[failure],
    ):
        _bind_fastq_names(design, paths, [sample])


def test_unpaired_samples_do_not_reach_pair_validation(tmp_path: Path, monkeypatch) -> None:
    worker = ModuleType("glycoserver.literature_worker")

    def unexpected(*args):
        pytest.fail("single-end samples were sent to FASTQ pair validation")

    worker.check_pairs = unexpected
    monkeypatch.setitem(sys.modules, worker.__name__, worker)
    _check_fastq_pairs_by_run(
        {"samples": [{"sample_id": "s", "read1_keys": ["a"], "read2_keys": []}]},
        {"a": str(tmp_path / "a.fastq")},
    )


def test_scoops_and_analchem_conditions_are_structurally_split(tmp_path: Path, monkeypatch) -> None:
    scoops = SampleConfig(
        sample_id="scoops",
        condition="Input_WT",
        group="default",
        replicate="1",
        fastq1=tmp_path / "scoops.fastq",
    )
    row, _ = _sample_design("SCOOPS-seq", scoops, 1)
    assert (row["condition"], row["group_id"]) == ("Input", "WT")

    contract = SimpleNamespace(
        check_sample_roles=lambda samples: None,
        role=lambda name: SimpleNamespace(
            library_structure="single-end",
            native_condition=name,
        ),
    )
    monkeypatch.setattr("glycornascout.engine.workflow_contract", lambda workflow: contract)
    analchem = SampleConfig(
        sample_id="spc",
        condition="cancerous",
        group="default",
        replicate="1",
        template_role="cancer",
        fastq1=tmp_path / "spc.fastq",
    )
    row, _ = _sample_design("SPCgRNA-N-glycoRNA", analchem, 2)
    assert (row["condition"], row["group_id"]) == ("cancerous", "cancerous")


def _config() -> AnalysisConfig:
    return AnalysisConfig(
        workflow="WGA glycoRNA profiling",
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        samples=[
            SampleConfig(
                sample_id="input",
                condition="Input",
                cohort="pMN",
                replicate="1",
                template_role="pMN_Input",
                fastq1=Path("/data/input.fastq.gz"),
            ),
            SampleConfig(
                sample_id="wga",
                condition="WGA",
                cohort="pMN",
                replicate="1",
                template_role="pMN_WGA",
                fastq1=Path("/data/wga.fastq.gz"),
            ),
        ],
        output_dir=Path("/tmp/result"),
    )


def test_execute_native_failure_message_keeps_log_location_actionable(
    tmp_path: Path, monkeypatch
) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    group_runtime = ModuleType("glycoserver.group_runtime")
    group_runtime.requires_fanout = lambda design: False
    native_results = ModuleType("glycoserver.literature_results")
    native_results.convert = lambda *args, **kwargs: tmp_path / "unused"
    native_results.finish = lambda *args, **kwargs: None
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.group_runtime", group_runtime)
    monkeypatch.setitem(sys.modules, "glycoserver.literature_results", native_results)
    monkeypatch.setattr(
        "glycornascout.engine.subprocess.run",
        lambda command, **kwargs: subprocess.CompletedProcess(command, 1),
    )
    output = tmp_path / "c1-cell21/full"
    output.mkdir(parents=True)
    with pytest.raises(WorkflowError) as caught:
        _execute_native(
            output,
            {"pipeline_id": "cell21", "samples": [{"sample_id": "one"}]},
            output / "config.yaml",
            {"environment_prefix": Path(sys.prefix)},
            None,
            1,
        )
    message = str(caught.value)
    assert "Native workflow exited with 1" in message
    assert "inspect workflow.log in the task output directory" in message
    assert "c1-cell21" not in message


def test_execute_native_fans_out_groups_and_merges_results(tmp_path: Path, monkeypatch) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    group_runtime = ModuleType("glycoserver.group_runtime")
    group_runtime.requires_fanout = lambda design: len(design["samples"]) > 1
    output = tmp_path / "job"
    expected = output / "analysis/result/candidates.tsv"
    calls: dict[str, object] = {}

    def execute(
        directory,
        design,
        _job_id,
        _store,
        *,
        converter,
        finisher,
        runner,
        logger,
    ):
        calls["design"] = design
        working = directory / "analysis/groups/group-a"
        log_path = working / "workflow.log"
        log_path.parent.mkdir(parents=True)
        result = runner(
            ["snakemake", "--cores", "32"],
            cwd=working,
            log_path=log_path,
            environment={"PATH": "/native/bin"},
        )
        assert result.returncode == 0
        group_result = converter(
            directory, design, working / "analysis/native", working / "analysis/result"
        )
        assert group_result == working / "analysis/result/candidates.tsv"
        finisher(working / "analysis/native", design)
        logger(directory, "group complete")
        return expected

    group_runtime.execute = execute
    parent.group_runtime = group_runtime
    native_results = ModuleType("glycoserver.literature_results")
    native_results.convert = lambda directory, design, **kwargs: kwargs["output"] / "candidates.tsv"
    native_results.finish = lambda *args, **kwargs: None
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.setitem(sys.modules, "glycoserver.group_runtime", group_runtime)
    monkeypatch.setitem(sys.modules, "glycoserver.literature_results", native_results)
    commands = []

    def run(command, **kwargs):
        commands.append((command, kwargs))
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr("glycornascout.engine.subprocess.run", run)
    design = {"pipeline_id": "cell21", "samples": [{"sample_id": "one"}, {"sample_id": "two"}]}

    result = _execute_native(output, design, output / "config.yaml", {}, None, 7)

    assert result == expected
    assert commands[0][0][commands[0][0].index("--cores") + 1] == "7"
    assert calls["design"] == design


def _template() -> dict:
    return {
        "samples": [
            {
                "template_role": "pMN_Input",
                "condition": "Input",
                "assay": "cell24-small",
                "library_structure": "",
                "read2_keys": [],
            },
            {
                "template_role": "pMN_WGA",
                "condition": "WGA",
                "assay": "cell24-small",
                "library_structure": "",
                "read2_keys": [],
            },
        ],
        "reference_snapshot": "unified-2026-11-07-v1",
    }


def test_build_design_maps_native_sample_roles() -> None:
    design, paths = build_design(
        _config(),
        _template(),
        "literature",
        "cell24:mouse",
        "GRCm39",
        reference_snapshot="unified-2026-11-07-v1",
        reference_revision=None,
        design_species="custom",
    )
    assert design["pipeline_id"] == "cell24"
    assert design["species"] == "custom"
    assert [sample["sample_id"] for sample in design["samples"]] == ["input", "wga"]
    assert paths == {
        "s1_r1_1": "/data/input.fastq.gz",
        "s2_r1_1": "/data/wga.fastq.gz",
    }


def test_build_design_rejects_condition_that_changes_native_role() -> None:
    config = _config()
    config.samples[1].condition = "Bio"
    with pytest.raises(ConfigurationError, match="differs from native condition"):
        build_design(
            config,
            _template(),
            "literature",
            "cell24:mouse",
            "GRCm39",
            reference_snapshot="unified-2026-11-07-v1",
            reference_revision=None,
        )


def test_intermediate_cleanup_is_scoped_to_native_data(tmp_path: Path) -> None:
    data = tmp_path / "analysis/native/data"
    data.mkdir(parents=True)
    (data / "large.bin").write_bytes(b"data")
    cohort = tmp_path / "analysis/native/cohort"
    cohort.mkdir(parents=True)
    (cohort / "complete.json").write_text("{}\n", encoding="utf-8")

    assert _remove_intermediate_data(tmp_path) is True
    assert not data.exists()
    assert (cohort / "complete.json").is_file()
    assert _remove_intermediate_data(tmp_path) is False


def test_configured_motif_runs_after_site_result(tmp_path: Path, monkeypatch) -> None:
    job = tmp_path / "job"
    input_root = job / "analysis/motif/inputs"
    config_path = job / "config.yaml"

    class Preparation:
        workflow = "GlycoRNA-RT-stop-mapping"
        species = "human"
        sequences = input_root / "sequences.fasta"
        sites = input_root / "sites.tsv"

        def as_dict(self):
            return {
                "workflow": self.workflow,
                "species": self.species,
                "sequences": str(self.sequences),
                "sites": str(self.sites),
            }

    def prepare(*args, **kwargs):
        kwargs["output_dir"].mkdir(parents=True)
        return Preparation()

    class FakeMotifTool:
        def __init__(self, runtime, *, materialized_inputs=None) -> None:
            self.runtime = runtime
            self.materialized_inputs = materialized_inputs

        def run(self, **kwargs):
            kwargs["output_dir"].mkdir(parents=True)
            return {"tool": "motif", "methods": list(kwargs["methods"])}

    monkeypatch.setattr(
        "glycornascout.site_evidence.prepare_site_motif_inputs",
        prepare,
    )
    monkeypatch.setattr("glycornascout.tools.MotifTool", FakeMotifTool)
    config = SimpleNamespace(motif=MotifConfig(methods=["ame"], cohort="H9", flank=30))
    result = AnalysisResult(
        job_directory=job,
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        route="site",
        candidates=job / "analysis/result/candidates.tsv",
        evidence=job / "analysis/result/evidence.tsv",
        annotations=job / "analysis/result/candidate-annotations.json",
        configuration=config_path,
    )

    directory, receipt = _run_configured_motif(config, result, object())

    assert directory == job / "analysis/motif/run"
    assert receipt.is_file()
    payload = json.loads(receipt.read_text(encoding="utf-8"))
    assert payload["input_preparation"]["workflow"] == "GlycoRNA-RT-stop-mapping"
    assert payload["result"]["methods"] == ["ame"]


def test_configured_motif_requires_a_motif_block(tmp_path: Path) -> None:
    result = AnalysisResult(
        job_directory=tmp_path,
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        route="site",
        candidates=None,
        evidence=None,
        annotations=None,
        configuration=tmp_path / "config.json",
    )
    with pytest.raises(ConfigurationError, match="motif configuration is missing"):
        _run_configured_motif(SimpleNamespace(motif=None), result, object())
