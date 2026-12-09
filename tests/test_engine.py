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
    _restore_public_design,
    _run_configured_motif,
    build_design,
)
from glycornascout.errors import ConfigurationError, WorkflowError


def test_rpal_descriptive_binding_seals_task_files(tmp_path: Path) -> None:
    relative = "main/src/rpal-enrichment.R"
    script = tmp_path / "native-template" / relative
    script.parent.mkdir(parents=True)
    script.write_text(
        "    dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE], "
        "colData = cc, design = ~ replicate + condition)\n"
        "    sizeFactors(dds) <- sf[selected]\n"
        "    estimable <- nrow(cc) > qr(model.matrix(~ replicate + condition, data = cc))$rank\n"
        "    fitted <- if (estimable) tryCatch({\n"
        "      model <- DESeq(dds, fitType = 'local', quiet = TRUE)\n"
        "      norm <- counts(dds, normalized = TRUE)\n",
        encoding="utf-8",
    )
    previous = hashlib.sha256(script.read_bytes()).hexdigest()
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "web_provenance": {
                    "original_payload_sha256": {relative: previous},
                    "task_payload_sha256": {relative: previous},
                    "task_changes": {},
                }
            }
        ),
        encoding="utf-8",
    )
    receipt = tmp_path / "task-binding.json"
    receipt.write_text("{}", encoding="utf-8")
    _restore_public_design(config, {"pipeline_id": "rpal"})
    contents = script.read_text(encoding="utf-8")
    assert contents.index("if (estimable)") < contents.index("DESeqDataSetFromMatrix")
    assert "sweep(counts[" in contents
    saved = json.loads(receipt.read_text(encoding="utf-8"))
    assert saved["config_sha256"] == hashlib.sha256(config.read_bytes()).hexdigest()
    assert saved["task_changes"][relative] == {
        "before": previous,
        "after": hashlib.sha256(script.read_bytes()).hexdigest(),
    }
    with pytest.raises(WorkflowError, match="differs"):
        _restore_public_design(config, {"pipeline_id": "rpal"})


def test_ont_override_preserves_the_group_total_gate(tmp_path: Path) -> None:
    snapshot = tmp_path / "native-template/main"
    script = snapshot / "src/ont-edger.R"
    native = snapshot / "config/config.json"
    script.parent.mkdir(parents=True)
    native.parent.mkdir(parents=True)
    script.write_text("min.count = 1, min.total.count = 0.75 * ncol(counts)", encoding="utf-8")
    parameters = {"web_parameters": {"min_count": 1}}
    native.write_text(
        json.dumps(
            {"parameters": parameters, "web_design": {"analysis_parameters": {"min_count": 1}}}
        ),
        encoding="utf-8",
    )
    seals = {
        f"main/{path.relative_to(snapshot).as_posix()}": hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
        for path in (script, native)
    }
    payload = {
        "parameters": parameters,
        "web_provenance": {
            "original_payload_sha256": seals.copy(),
            "task_payload_sha256": seals.copy(),
            "task_changes": {},
        },
    }
    config = tmp_path / "config.yaml"
    config.write_text(yaml.safe_dump(payload), encoding="utf-8")
    receipt_path = tmp_path / "task-binding.json"
    receipt_path.write_text("{}", encoding="utf-8")
    _restore_public_design(config, {"pipeline_id": "ont", "analysis_parameters": {"min_count": 8}})
    assert script.read_text() == "min.count = 8, min.total.count = 0.75 * ncol(counts)"
    assert json.loads(native.read_text())["parameters"]["web_parameters"]["min_count"] == 8
    receipt = json.loads(receipt_path.read_text())
    assert receipt["parameter_patches"][0]["matches"] == 1
    assert receipt["config_sha256"] == hashlib.sha256(config.read_bytes()).hexdigest()


def test_cell24_rna_types_only_gate_candidates(tmp_path: Path) -> None:
    snapshot = tmp_path / "native-template"
    relative = "main/src/cell24-analysis.py"
    native_relative = "main/config/config.json"
    script, native = (snapshot / relative, snapshot / native_relative)
    script.parent.mkdir(parents=True)
    native.parent.mkdir(parents=True)
    script.write_text(
        "                selected = result.loc[result.enriched]\n"
        "                tests.extend(records)\n"
        "                candidates.extend(r for r in records if r['enriched'])\n",
        encoding="utf-8",
    )
    native.write_text('{"web_design": {}}', encoding="utf-8")
    seals = {
        path.relative_to(snapshot).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (script, native)
    }
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "web_provenance": {
                    "original_payload_sha256": seals,
                    "task_payload_sha256": seals.copy(),
                    "task_changes": {},
                }
            }
        ),
        encoding="utf-8",
    )
    receipt = tmp_path / "task-binding.json"
    receipt.write_text("{}", encoding="utf-8")
    _restore_public_design(
        config, {"pipeline_id": "cell24", "target_rna_types": ["tRNA"]}, type_subset=True
    )
    text = script.read_text(encoding="utf-8")
    assert "tests.extend(records)" in text
    assert "result.enriched & result.RNAtype.isin(target_types)" in text
    assert "r['enriched'] and r['RNAtype'] in target_types" in text
    assert json.loads(native.read_text(encoding="utf-8"))["target_rna_types"] == ["tRNA"]
    changes = json.loads(receipt.read_text(encoding="utf-8"))["task_changes"]
    assert set(changes) == {relative, native_relative}
    assert all(change["before"] == seals[name] for name, change in changes.items())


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
        workflow = "cell21"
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
        def __init__(self, runtime) -> None:
            self.runtime = runtime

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
    assert payload["input_preparation"]["workflow"] == "cell21"
    assert payload["result"]["methods"] == ["ame"]
