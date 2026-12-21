"""Exercise the Python engine boundaries without requiring bioinformatics executables."""

import importlib.util
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from glycornascout.catalog import RT_STOP, WGA
from glycornascout.config import (
    AnalysisConfig,
    ReferenceConfig,
    RuntimeConfig,
    SampleConfig,
)
from glycornascout.engine import (
    WebserverEngine,
    _archive_reference_root,
    _execute_native,
    _general_thread_environment,
    _publish_result_sections,
    _runtime_for,
)
from glycornascout.errors import ConfigurationError, ReferenceError, WorkflowError

ONT = "GalNAz-ONT-glycoRNA-profiling"


def _install(monkeypatch, name, **attributes):
    parent = sys.modules.get("glycoserver")
    if parent is None:
        parent = ModuleType("glycoserver")
        parent.__path__ = []
        monkeypatch.setitem(sys.modules, "glycoserver", parent)
    module = ModuleType(f"glycoserver.{name}")
    for key, value in attributes.items():
        setattr(module, key, value)
    monkeypatch.setitem(sys.modules, module.__name__, module)
    monkeypatch.setattr(parent, name, module, raising=False)


def _adapter_module(name: str, relative: str):
    root = Path(__file__).parents[1] / "src/glycornascout/resources/adapters"
    path = root / relative
    common = root / "common"
    sys.path[:0] = [str(path.parent), str(common)]
    try:
        spec = importlib.util.spec_from_file_location(name, path)
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.remove(str(path.parent))
        sys.path.remove(str(common))


def _effective_config(path: Path, parameters: dict[str, int | float], monkeypatch) -> None:
    path.write_text(
        json.dumps(
            {
                "adapter_parameters": parameters,
                "replicate_mode": "synthetic-mode",
                "target_rna_types": None,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", str(path))
    helper = sys.modules.get("web_adapter_config")
    if helper is not None:
        helper._document.cache_clear()


def test_general_thread_environment_sets_and_restores(monkeypatch) -> None:
    monkeypatch.delenv("GLYCO_GENERAL_THREADS", raising=False)
    with _general_thread_environment(8):
        assert os.environ["GLYCO_GENERAL_THREADS"] == "8"
    assert "GLYCO_GENERAL_THREADS" not in os.environ

    monkeypatch.setenv("GLYCO_GENERAL_THREADS", "2")
    with pytest.raises(RuntimeError), _general_thread_environment(6):
        assert os.environ["GLYCO_GENERAL_THREADS"] == "6"
        raise RuntimeError("synthetic failure")
    assert os.environ["GLYCO_GENERAL_THREADS"] == "2"


@pytest.mark.parametrize(
    ("workflow", "species", "conditions", "parameters"),
    [
        (ONT, "human", ("negCtrl", "IP"), {"min_count": 8, "secondary": 42}),
        (WGA, "mouse", ("Input", "WGA", "WGA"), {"counts_per_library": 44, "fdr": 0.02}),
        ("rPAL-seq", "human", ("Input", "IP", "Control"), {"umi_iterations": 47}),
    ],
)
def test_effective_settings_preserve_input_libraries_and_parameters(
    tmp_path,
    workflow,
    species,
    conditions,
    parameters,
):
    config = AnalysisConfig(
        workflow=workflow,
        species=species,
        parameters=parameters,
        reference=ReferenceConfig(mode="prepared"),
        execute=False,
        output_dir=tmp_path / "job",
        samples=[
            SampleConfig(
                sample_id=f"s{index}",
                condition=condition,
                replicate=str(index),
                fastq1=[tmp_path / f"s{index}-run1.fq", tmp_path / f"s{index}-run2.fq"],
            )
            for index, condition in enumerate(conditions)
        ],
    )
    result = WebserverEngine().run(config)
    requested = json.loads(result.configuration.read_text())
    effective = json.loads((result.job_directory / "effective.json").read_text())
    for key, value in parameters.items():
        assert requested["parameters"][key] == effective["parameters"][key] == value
    assert [sample["condition"] for sample in requested["samples"]] == list(conditions)
    assert all(len(sample["fastq1"]) == 2 for sample in requested["samples"])
    assert effective["status"] == "planned" and effective["comparisons"] is None


@pytest.mark.parametrize("fanout", [False, True])
def test_ont_executes_with_bound_adapter(tmp_path, monkeypatch, fanout):
    design = {"pipeline_id": "ont"}
    native = tmp_path / "analysis/native"
    result = tmp_path / "analysis/result"
    calls = []

    def execute(output, submitted, job, store, *, converter, finisher, runner, logger):
        assert (
            runner(
                ("snakemake", "--cores", "1"),
                cwd=output,
                log_path=output / "workflow.log",
                environment={},
            ).returncode
            == 0
        )
        assert converter(output, submitted, native, result) == result
        finisher(native, submitted)
        return result

    def convert(submitted, **kwargs):
        assert submitted == design
        assert kwargs == ({"native": native, "output": result, "finalize": False} if fanout else {})
        calls.append("convert")
        return result

    def finish(output, run, submitted):
        assert (output, run, submitted) == (tmp_path, native, design)
        calls.append("finish")

    def runner(command, *, env, **kwargs):
        assert command[command.index("--cores") + 1] == "2"
        assert "GLYCORNASCOUT_ONT_MIN_COUNT" not in env
        return subprocess.CompletedProcess(command, 0)

    _install(monkeypatch, "group_runtime", requires_fanout=lambda design: fanout, execute=execute)
    _install(monkeypatch, "literature_results", convert=None, finish=None)
    output = _execute_native(
        tmp_path,
        design,
        tmp_path / "config.yaml",
        {"environment_prefix": sys.prefix, "adapter_parameters": {"min_count": 8}},
        SimpleNamespace(convert=convert, finish=finish),
        2,
        runner=runner,
    )
    assert output == result
    assert calls == (["convert", "finish"] if fanout else ["convert"])


def test_rt_stop_sections_calculate_statistics_and_log_optional_failures(
    tmp_path: Path,
    monkeypatch,
    caplog,
) -> None:
    def fail(*args):
        raise OSError("unavailable synthetic source")

    calls = []
    _install(monkeypatch, "cell21_statistics", publish=lambda *a, **kw: calls.append((a, kw)))
    _install(monkeypatch, "result_alignment", save=fail)
    _install(monkeypatch, "screening_overview", publish=fail)
    design = {"pipeline_id": "cell21"}
    _publish_result_sections(tmp_path, design, {"environment_prefix": str(tmp_path)})
    assert calls == [((tmp_path, design), {"rscript": tmp_path / "bin/Rscript"})]
    assert "Alignment summary unavailable" in caplog.text
    assert "Screening overview unavailable" in caplog.text
    assert RT_STOP not in caplog.text


def test_planning_refuses_to_replace_an_unrelated_file(tmp_path):
    source = tmp_path / "unrelated.txt"
    source.write_text("keep")
    config = AnalysisConfig(
        workflow=WGA,
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        execute=False,
        output_dir=tmp_path,
        samples=[SampleConfig(sample_id="s", condition="WGA", fastq1=tmp_path / "s.fq")],
    )
    with pytest.raises(WorkflowError, match="must be empty"):
        WebserverEngine().run(config)
    assert source.read_text() == "keep"


def test_pair_validation_reports_native_mismatch(tmp_path, monkeypatch):
    from glycornascout.engine import _check_fastq_pairs_by_run

    def check(design, paths):
        raise ValueError("mismatched FASTQ names")

    _install(monkeypatch, "literature_worker", check_pairs=check)
    with pytest.raises(ConfigurationError, match="mismatched FASTQ names"):
        _check_fastq_pairs_by_run(
            {"samples": [{"sample_id": "s", "read1_keys": ["a"], "read2_keys": ["b"]}]},
            {"a": str(tmp_path / "r1"), "b": str(tmp_path / "r2")},
        )


def test_ont_transcript_minimap2_uses_structured_secondary_limit(tmp_path, monkeypatch):
    effective = tmp_path / "effective.json"
    effective.write_text(
        json.dumps(
            {
                "adapter_parameters": {
                    "fdr": 0.05,
                    "log2fc": 4,
                    "min_count": 1,
                    "secondary": 42,
                },
                "replicate_mode": "transcript_edger_nonzero_and_filter_by_expression",
                "target_rna_types": None,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    monkeypatch.setenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", str(effective))
    helper = sys.modules.get("web_adapter_config")
    if helper is not None:
        helper._document.cache_clear()

    module = _adapter_module("test_ont_runtime", "ont/workflow-runtime.py")
    runner = module.Runner.__new__(module.Runner)
    runner.result = tmp_path / "result"
    runner.result.mkdir()
    runner.work = tmp_path / "work"
    runner.work.mkdir()
    runner.threads = 3
    runner.study = "25 NCB GalNAz-seq exosome ONT"
    runner.sid = "s1"
    runner.species = "human"
    runner.reference = str(tmp_path / "reference")
    runner.source = tmp_path / "source"
    runner.project = tmp_path / "project"
    runner.commands = []
    runner.row = {"assay": "ont"}
    runner.assets = {
        "transcript_index": str(tmp_path / "transcript-index"),
        "genome_index": str(tmp_path / "genome-index"),
        "transcripts": str(tmp_path / "transcripts.fa"),
    }
    runner.config = {
        "tools": {"salmon": "salmon"},
        "parameters": {"web_parameters": {"secondary": 1}},
    }
    (runner.result / "preprocess.json").write_text(
        json.dumps({"files": [str(tmp_path / "reads.fastq")]}) + "\n",
        encoding="utf-8",
    )
    pipelines: list[list[list[str]]] = []

    def pipeline(commands):
        pipelines.append(commands)

    def execute(command):
        folder = runner.result / "salmon"
        if command[0] == "salmon":
            folder.mkdir(parents=True)
            (folder / "quant.sf").write_text("Name\tNumReads\nt1\t7\n", encoding="utf-8")
            (folder / "aux_info").mkdir()
            (folder / "aux_info/meta_info.json").write_text(
                '{"num_processed": 7}\n', encoding="utf-8"
            )

    runner.pipeline = pipeline
    runner.execute = execute
    runner.quantify()

    assert pipelines[0][0][:6] == [
        "minimap2",
        "-ax",
        "map-ont",
        "-N",
        "42",
        "--secondary=yes",
    ]
    assert pipelines[1][0][:4] == ["minimap2", "-ax", "splice", "-k14"]


@pytest.mark.parametrize(
    ("relative", "study", "parameters", "expected"),
    [
        (
            "ev/workflow-runtime.py",
            "26 NSMB EV",
            {"adapter_overlap": 6, "minimum_length": 19},
            [("cutadapt", {"-O": "6", "-m": "19"})],
        ),
        (
            "vegf/workflow-runtime.py",
            "26 Nature VEGF",
            {"adapter_overlap": 7},
            [("cutadapt", {"-O": "7"})],
        ),
        (
            "merr/workflow-runtime.py",
            "23-AcsBiochem-MERR-HRP-seq",
            {"adapter_error": 0.07, "adapter_overlap": 4},
            [("cutadapt", {"-e": "0.07", "-O": "4"})],
        ),
        (
            "tnorna/workflow-runtime.py",
            # Preserve the upstream study name exactly, including its non-breaking hyphen.
            "25-AnalChem-O‑Glycosylated-TnORNA",  # noqa: RUF001
            {"adapter_error": 0.12, "adapter_overlap": 9, "minimum_length": 23},
            [
                ("trimmomatic", {"MINLEN:23": None}),
                ("cutadapt", {"-O": "9", "-e": "0.12", "-m": "23"}),
            ],
        ),
        (
            "spcgrna/workflow-runtime.py",
            "23-AnalChem-N-glycosylated-SPCgRNA",
            {"adapter_error": 0.09, "adapter_overlap": 10, "minimum_length": 21},
            [
                ("trimmomatic", {"MINLEN:21": None}),
                ("cutadapt", {"-O": "10", "-e": "0.09", "-m": "21"}),
            ],
        ),
    ],
)
def test_preprocessing_tools_use_structured_adapter_parameters(
    tmp_path: Path,
    monkeypatch,
    relative: str,
    study: str,
    parameters: dict[str, int | float],
    expected: list[tuple[str, dict[str, str | None]]],
) -> None:
    _effective_config(tmp_path / "effective.json", parameters, monkeypatch)
    module = _adapter_module(f"test_{study.replace(' ', '_')}", relative)
    runner = module.Runner.__new__(module.Runner)
    runner.study = study
    runner.threads = 2
    runner.work = tmp_path / "work"
    runner.work.mkdir()
    runner.result = tmp_path / "result"
    runner.result.mkdir()
    runner.sid = "s1"
    runner.species = "human"
    runner.reference = str(tmp_path / "reference")
    runner.source = tmp_path / "source"
    runner.project = tmp_path / "project"
    runner.commands = []
    runner.row = {"assay": "rna", "library_structure": ""}
    runner.config = {
        "parameters": {
            "cutadapt": {"adapter_r1": "AAAA", "adapter_r2": "TTTT"},
            "cutadapt_pass1": ["-a", "AAAA"],
            "cutadapt_pass2": ["-a", "TTTT", "-O", "3"],
            "R1_adapter": "AAAA",
            "R2_adapter": "TTTT",
        }
    }
    input_path = tmp_path / "input.fastq.gz"
    input_path.write_bytes(b"synthetic")
    input_path_2 = tmp_path / "input_2.fastq.gz"
    input_path_2.write_bytes(b"synthetic")
    commands: list[list[str]] = []
    runner.merge_inputs = lambda: (
        [input_path, input_path_2] if study == "23-AcsBiochem-MERR-HRP-seq" else [input_path]
    )
    runner.execute = commands.append
    runner.pipeline = lambda pipeline: commands.extend(pipeline)
    runner.preprocess()

    for command_name, options in expected:
        command = next(item for item in commands if item[0] == command_name)
        for option, value in options.items():
            if value is None:
                assert option in command
            else:
                assert command[command.index(option) + 1] == value


def test_cell24_bowtie2_seed_options_come_from_adapter_parameters(
    tmp_path: Path, monkeypatch
) -> None:
    pysam = ModuleType("pysam")

    class FastaFile:
        def __init__(self, path):
            self.references = ["chr1"]

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return None

    pysam.FastaFile = FastaFile
    monkeypatch.setitem(sys.modules, "pysam", pysam)
    module = _adapter_module("test_cell24_annotations", "cell24/web_cell24_annotations.py")

    def stable_queries(source, stable):
        stable.write_text(">q\nACGU\n", encoding="utf-8")
        return {"ACGU": 1}

    module.stable_queries = stable_queries
    module.reference_records = lambda path: []
    module.assignments = lambda *args: {}
    runner = SimpleNamespace(
        row={"assay": "cell24-small"},
        work=tmp_path / "work",
        result=tmp_path / "result",
        threads=2,
        assets={
            "ncrna_metadata": tmp_path / "metadata.tsv",
            "genome_fasta": tmp_path / "genome.fa",
            "adapters": str(tmp_path / "adapters"),
            "ncrna": str(tmp_path / "ncrna"),
            "genome": str(tmp_path / "genome"),
        },
        config={
            "adapter_parameters": {
                "seed_length": 20,
                "seed_mismatches": 1,
            }
        },
    )
    runner.work.mkdir()
    runner.result.mkdir()
    commands: list[list[str]] = []
    runner.execute = commands.append

    module.quantify(runner, [tmp_path / "reads.fastq.gz"])

    bowtie2_commands = [command for command in commands if command[0] == "bowtie2"]
    assert len(bowtie2_commands) == 2
    for command in bowtie2_commands:
        assert command[command.index("-N") + 1] == "1"
        assert command[command.index("-L") + 1] == "20"


def test_custom_reference_root_archives_a_deterministic_directory(tmp_path: Path) -> None:
    root = tmp_path / "reference"
    nested = root / "annotation"
    nested.mkdir(parents=True)
    (root / "web-reference.json").write_text('{"contract_version": 3}\n', encoding="utf-8")
    (nested / "features.tsv").write_text("feature_id\tstart\nr1\t0\n", encoding="utf-8")
    destination = tmp_path / "task/native/reference-root.zip"

    assert _archive_reference_root(root, destination) == destination

    with zipfile.ZipFile(destination) as archive:
        assert archive.namelist() == [
            "annotation/features.tsv",
            "web-reference.json",
        ]
        assert all(info.date_time == (1980, 1, 1, 0, 0, 0) for info in archive.infolist())
        assert all(info.external_attr == 0o600 << 16 for info in archive.infolist())
        assert all(info.compress_type == zipfile.ZIP_STORED for info in archive.infolist())


def test_custom_reference_root_reuses_an_identical_snapshot(tmp_path: Path) -> None:
    root = tmp_path / "reference"
    root.mkdir()
    (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (root / "reference.fa").write_text(">r\nACGU\n", encoding="utf-8")
    destination = tmp_path / "task/native/reference-root.zip"

    assert _archive_reference_root(root, destination) == destination
    original = destination.read_bytes()

    assert _archive_reference_root(root, destination) == destination
    assert destination.read_bytes() == original


def test_custom_reference_root_does_not_replace_a_stale_snapshot(tmp_path: Path) -> None:
    root = tmp_path / "reference"
    root.mkdir()
    (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (root / "reference.fa").write_text(">r\nACGU\n", encoding="utf-8")
    destination = tmp_path / "task/native/reference-root.zip"
    _archive_reference_root(root, destination)
    original = destination.read_bytes()
    (root / "reference.fa").write_text(">r\nUGCA\n", encoding="utf-8")

    with pytest.raises(ReferenceError, match="snapshot differs"):
        _archive_reference_root(root, destination)
    assert destination.read_bytes() == original


@pytest.mark.parametrize(
    ("failure", "message"),
    [
        ("not-directory", "must be a directory"),
        ("missing-manifest", "must contain web-reference.json"),
        ("symlink-root", "must be a directory"),
    ],
)
def test_custom_reference_root_rejects_invalid_roots(
    tmp_path: Path, failure: str, message: str
) -> None:
    root = tmp_path / "reference"
    if failure == "not-directory":
        root.write_text("not a directory", encoding="utf-8")
    else:
        root.mkdir()
        if failure == "missing-manifest":
            (root / "other.txt").write_text("keep\n", encoding="utf-8")
        else:
            (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
            link = tmp_path / "reference-link"
            link.symlink_to(root, target_is_directory=True)
            root = link

    destination = tmp_path / "task/reference-root.zip"
    with pytest.raises(ReferenceError, match=message):
        _archive_reference_root(root, destination)
    assert not destination.exists()
    assert not destination.with_name(f".{destination.name}.part").exists()


def test_custom_reference_root_rejects_internal_symlinks(tmp_path: Path) -> None:
    root = tmp_path / "reference"
    root.mkdir()
    (root / "web-reference.json").write_text("{}\n", encoding="utf-8")
    (root / "real.fa").write_text(">r\nACGU\n", encoding="utf-8")
    (root / "linked.fa").symlink_to(root / "real.fa")
    destination = tmp_path / "task/reference-root.zip"

    with pytest.raises(ReferenceError, match="contains a symlink"):
        _archive_reference_root(root, destination)
    assert not destination.exists()
    assert not destination.with_name(f".{destination.name}.part").exists()


def test_runtime_configuration_passes_every_explicit_path(tmp_path: Path, monkeypatch) -> None:
    config = AnalysisConfig(
        workflow=WGA,
        species="mouse",
        reference=ReferenceConfig(mode="prepared"),
        samples=[SampleConfig(sample_id="s", condition="WGA", fastq1=tmp_path / "s.fq")],
        output_dir=tmp_path / "job",
        runtime=RuntimeConfig(
            project_root=tmp_path / "project",
            pipeline_root=tmp_path / "pipeline",
            unified_root=tmp_path / "unified",
            registry_directory=tmp_path / "registry",
            python_executable=tmp_path / "python",
        ),
    )
    seen = {}

    def discover(project_root, **kwargs):
        seen.update(project_root=project_root, **kwargs)
        return "runtime"

    monkeypatch.setattr("glycornascout.engine.discover_runtime", discover)
    assert _runtime_for(config) == "runtime"
    assert seen == {
        "project_root": tmp_path / "project",
        "pipeline_root": tmp_path / "pipeline",
        "unified_root": tmp_path / "unified",
        "registry_directory": tmp_path / "registry",
        "python_executable": tmp_path / "python",
    }
