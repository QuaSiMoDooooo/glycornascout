import json
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from glycornascout.errors import ToolError
from glycornascout.motif_library import prepare_motif_library
from glycornascout.tools import (
    BlastOptions,
    BlastTool,
    MotifTool,
    SecondaryStructureTool,
)


def _runtime(
    tmp_path: Path,
    *,
    binary: Path | None = None,
    binaries: dict[str, Path] | None = None,
) -> SimpleNamespace:
    motif_binaries = {name: tmp_path / name for name in ("cd-hit-est", "ame", "fimo", "streme")}
    selected_binaries = {**motif_binaries, **(binaries or {})}
    return SimpleNamespace(
        binary=lambda name: selected_binaries.get(name, binary),
        runtime_directory=tmp_path / "runtime",
        motif_resources=tmp_path / "runtime/motif-resources",
        python_executable=Path(sys.executable),
    )


def _module(monkeypatch, name: str, **attributes) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    module = ModuleType(name)
    for key, value in attributes.items():
        setattr(module, key, value)
    monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setattr("glycornascout.tools.activated_runtime", lambda runtime: _NullContext())


class _NullContext:
    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def _secondary_binaries(tmp_path: Path) -> dict[str, Path]:
    binaries: dict[str, Path] = {}
    for name in ("RNAfold", "RNAforester", "RNAdistance"):
        path = tmp_path / name
        path.write_text("", encoding="utf-8")
        binaries[name] = path
    return binaries


@pytest.fixture(autouse=True)
def _isolated_motif_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("GLYCORNOSCOUT_HOME", str(tmp_path / "glycornascout-home"))


def _motif_library(path: Path) -> Path:
    (path / "libraries").mkdir(parents=True, exist_ok=True)
    tool_id = "M001_2_00"
    library = {
        tool_id: {
            "source_id": "M001_2.00",
            "rbp": "Example RBP",
            "evidence": ["D"],
            "source_types": ["PBM"],
            "matrix": [[0.25, 0.25, 0.25, 0.25]],
        }
    }
    (path / "libraries/Homo_sapiens.json").write_text(
        json.dumps(library),
        encoding="utf-8",
    )
    (path / "libraries/Homo_sapiens.meme").write_text(
        "MEME version 5\n\nALPHABET= ACGT\n\n"
        f"MOTIF {tool_id}\n"
        "letter-probability matrix: alength= 4 w= 1\n"
        "0.25 0.25 0.25 0.25\n",
        encoding="utf-8",
    )
    (path / "catalog.json").write_text(
        json.dumps(
            {
                "library": "CISBP-RNA",
                "release": "2.00",
                "source_sha256": "0" * 64,
            }
        ),
        encoding="utf-8",
    )
    return path


def _official_motif_source(path: Path) -> Path:
    (path / "pwms").mkdir(parents=True, exist_ok=True)
    (path / "RBP_Information.txt").write_text(
        "DBID\tDBID\tMotif_ID\tRBP_Status\tRBP_Species\tRBP_Name\tMSource_Type\n"
        "D1\tD2\tM001_2.00\tD\tHomo_sapiens\tExample RBP\tPBM\n",
        encoding="utf-8",
    )
    (path / "pwms/M001_2.00.txt").write_text(
        "Pos\tA\tC\tG\tU\n1\t0.25\t0.25\t0.25\t0.25\n",
        encoding="utf-8",
    )
    return path


def test_blast_requires_binary(tmp_path: Path) -> None:
    output = tmp_path / "out"
    with pytest.raises(ToolError, match="blastn"):
        BlastTool(_runtime(tmp_path)).run(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=output,
        )
    assert not output.exists()


@pytest.mark.parametrize(
    ("task", "evalue"),
    [
        ("invalid", 10.0),
        ("blastn", 0.0),
    ],
)
def test_blast_options_reject_invalid_values(task: str, evalue: float) -> None:
    with pytest.raises(ToolError):
        BlastOptions(task=task, evalue=evalue)  # type: ignore[arg-type]


def test_blast_and_secondary_delegate(tmp_path: Path, monkeypatch) -> None:
    binary = tmp_path / "blastn"
    binary.write_text("", encoding="utf-8")
    _module(
        monkeypatch,
        "glycoserver.blast_analysis",
        run_analysis=lambda *args: {
            "kind": "blast",
            "workflow": "cell24",
            "description": "cell surface RNA",
        },
    )
    assert BlastTool(_runtime(tmp_path, binary=binary)).run(
        query=">q\nACGT\n",
        target=">t\nACGT\n",
        output_dir=tmp_path / "blast",
        options=BlastOptions(),
    ) == {
        "kind": "blast",
        "workflow": "WGA-glycoRNA-profiling",
        "description": "cell surface RNA",
    }

    def run_secondary_worker(command, **kwargs):
        assert command == [
            sys.executable,
            "-m",
            "glycoserver.secondary_worker",
            str(tmp_path / "secondary"),
        ]
        assert kwargs["cwd"] == tmp_path / "secondary"
        (tmp_path / "secondary/result.json").write_text(
            json.dumps({"kind": "secondary"}),
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr("glycornascout.tools.subprocess.run", run_secondary_worker)
    assert SecondaryStructureTool(_runtime(tmp_path, binaries=_secondary_binaries(tmp_path))).run(
        query=">q\nACGTACGT\n",
        target=">t\nACGTACGT\n",
        output_dir=tmp_path / "secondary",
    ) == {"kind": "secondary"}


def test_blast_and_secondary_translate_native_failures(
    tmp_path: Path,
    monkeypatch,
) -> None:
    binary = tmp_path / "blastn"
    binary.write_text("", encoding="utf-8")

    def fail_blast(*args):
        raise OSError("native blast failed")

    _module(monkeypatch, "glycoserver.blast_analysis", run_analysis=fail_blast)
    blast_output = tmp_path / "missing-parent/blast"
    with pytest.raises(ToolError, match="BLAST analysis failed") as captured:
        BlastTool(_runtime(tmp_path, binary=binary)).run(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=blast_output,
        )
    assert "OSError" not in str(captured.value)
    assert not blast_output.exists()
    assert not blast_output.parent.exists()

    def fail_secondary_worker(command, **kwargs):
        directory = Path(command[3])
        (directory / "status.json").write_text(
            json.dumps(
                {
                    "state": "failed",
                    "stage": "Structure comparison failed",
                    "error": "native secondary contract failed",
                }
            ),
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(command, 1, "", "internal traceback")

    monkeypatch.setattr("glycornascout.tools.subprocess.run", fail_secondary_worker)
    secondary_output = tmp_path / "missing-parent/secondary"
    with pytest.raises(ToolError, match="native secondary contract failed"):
        SecondaryStructureTool(_runtime(tmp_path, binaries=_secondary_binaries(tmp_path))).run(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=secondary_output,
        )
    assert not secondary_output.exists()
    assert not secondary_output.parent.exists()


def test_site_motif_delegates_native_mode_and_inputs(tmp_path: Path, monkeypatch) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGTACGT\n", encoding="utf-8")
    sites.write_text("site\tstart\tend\tlabel\ns1\t0\t8\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    seen: dict[str, object] = {}

    def run_analysis(directory, resource, callback):
        seen["request"] = json.loads((directory / "request.json").read_text(encoding="utf-8"))
        seen["sequences"] = (directory / "sequences.fasta").read_text(encoding="utf-8")
        seen["sites"] = (directory / "sites.tsv").read_text(encoding="utf-8")
        return {"kind": "motif", "mode": seen["request"]["mode"]}

    _module(
        monkeypatch,
        "glycoserver.motif_analysis",
        run_analysis=run_analysis,
    )
    result = MotifTool(_runtime(tmp_path)).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=tmp_path / "motif",
        methods=("ame",),
        resource_directory=resource,
    )
    assert result["kind"] == "motif"
    assert result["mode"] == "site"
    assert result["library"]["name"] == "CISBP-RNA"
    assert result["library"]["motif_count"] == 1
    assert seen["request"]["mode"] == "site"
    assert seen["request"]["species"] == "Homo_sapiens"
    assert seen["request"]["methods"] == ["ame"]
    assert seen["request"]["library"]["name"] == "CISBP-RNA"
    assert seen["sequences"] == sequences.read_text(encoding="utf-8")
    assert seen["sites"] == sites.read_text(encoding="utf-8")
    with pytest.raises(ToolError, match="GlycoRNA RT-stop mapping"):
        MotifTool(_runtime(tmp_path)).run(
            workflow="WGA glycoRNA profiling",
            species="mouse",
            sequences=sequences,
            sites=sites,
            output_dir=tmp_path / "bad",
        )
    assert not (tmp_path / "bad").exists()


def test_motif_requires_all_native_binaries_before_output(tmp_path: Path) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGTACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    runtime = _runtime(tmp_path)
    runtime.binary = lambda name: None
    output = tmp_path / "missing-parent/motif"

    with pytest.raises(
        ToolError,
        match="missing executables: ame, cd-hit-est, fimo",
    ):
        MotifTool(runtime).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert not output.exists()
    assert not output.parent.exists()


def test_site_motif_requires_implicit_fimo_for_ame_position_evidence(
    tmp_path: Path,
) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGTACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    runtime = _runtime(tmp_path)
    runtime.binary = lambda name: None if name == "fimo" else tmp_path / name
    output = tmp_path / "missing-fimo"

    with pytest.raises(ToolError, match="missing executables: fimo"):
        MotifTool(runtime).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert not output.exists()


def test_motif_uses_runtime_materialized_resources_by_default(
    tmp_path: Path,
    monkeypatch,
) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGTACGT\n", encoding="utf-8")
    sites.write_text("site\tstart\tend\tlabel\ns1\t0\t8\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "materialized-motif-resources")
    runtime = _runtime(tmp_path)
    runtime.motif_resources = resource
    seen: dict[str, object] = {}

    def run_analysis(directory, selected_resource, callback):
        seen["resource"] = selected_resource
        return {"kind": "motif"}

    _module(
        monkeypatch,
        "glycoserver.motif_analysis",
        run_analysis=run_analysis,
    )
    result = MotifTool(runtime).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=tmp_path / "motif-default-resource",
        methods=("ame",),
    )
    assert result["kind"] == "motif"
    assert result["library"]["name"] == "CISBP-RNA"
    assert seen["resource"] == resource


def test_rna_motif_delegates_complete_fastas_and_annotations(tmp_path: Path, monkeypatch) -> None:
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    positive.write_text(
        "".join(
            f">positive-{index}\n{sequence}\n"
            for index, sequence in enumerate(
                ("ACGUACGU", "ACGUACGA", "ACGUACGC", "ACGUACGG", "ACGUACGUU")
            )
        ),
        encoding="utf-8",
    )
    control.write_text(
        "".join(
            f">control-{index}\n{sequence}\n"
            for index, sequence in enumerate(
                ("UGCAUGCA", "UGCUACGA", "UGGCAUCA", "UACGUGCU", "UCAUGGCA")
            )
        ),
        encoding="utf-8",
    )
    annotations.write_text(
        "label\tsequence_id\trna_name\trna_type\npositive\tpositive-0\tRNA one\ttRNA\n",
        encoding="utf-8",
    )
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    seen: dict[str, object] = {}

    def run_analysis(directory, resource, callback):
        seen["request"] = json.loads((directory / "request.json").read_text(encoding="utf-8"))
        seen["positive"] = (directory / "positive.fasta").read_text(encoding="utf-8")
        seen["control"] = (directory / "control.fasta").read_text(encoding="utf-8")
        seen["annotations"] = (directory / "annotations.tsv").read_text(encoding="utf-8")
        return {"kind": "motif", "mode": seen["request"]["mode"]}

    _module(
        monkeypatch,
        "glycoserver.motif_analysis",
        run_analysis=run_analysis,
    )
    result = MotifTool(_runtime(tmp_path)).run(
        motif_mode="rna",
        species="human",
        positive_fasta=positive,
        control_fasta=control,
        motif_annotations=annotations,
        output_dir=tmp_path / "motif-rna",
        methods=("fimo",),
        resource_directory=resource,
    )
    assert result["kind"] == "motif"
    assert result["mode"] == "rna"
    assert seen["request"]["mode"] == "rna"
    assert seen["request"]["species"] == "Homo_sapiens"
    assert seen["request"]["methods"] == ["fimo"]
    assert seen["positive"] == positive.read_text(encoding="utf-8")
    assert seen["control"] == control.read_text(encoding="utf-8")
    assert seen["annotations"] == annotations.read_text(encoding="utf-8")
    assert not (tmp_path / "motif-rna/sites.tsv").exists()
    assert not (tmp_path / "motif-rna/sequences.fasta").exists()


@pytest.mark.parametrize(
    ("tool", "input_name"),
    [
        ("blast-query", "query.fa"),
        ("blast-target", "target.fa"),
        ("secondary-query", "query.fa"),
        ("secondary-target", "target.fa"),
    ],
)
def test_sequence_tools_translate_bad_utf8_before_creating_output(
    tmp_path: Path,
    tool: str,
    input_name: str,
) -> None:
    invalid = tmp_path / input_name
    invalid.write_bytes(b"\xff\xfe\x00invalid")
    valid = tmp_path / ("valid-" + input_name)
    valid.write_text(">valid\nACGT\n", encoding="utf-8")
    output = tmp_path / "missing-parent" / "output"
    query = invalid if "query" in tool else valid
    target = invalid if "target" in tool else valid

    with pytest.raises(ToolError, match="Could not read") as captured:
        if tool.startswith("blast"):
            BlastTool(_runtime(tmp_path)).run(
                query=query,
                target=target,
                output_dir=output,
            )
        else:
            SecondaryStructureTool(_runtime(tmp_path)).run(
                query=query,
                target=target,
                output_dir=output,
            )
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


@pytest.mark.parametrize(
    "bad_name",
    ["sequences.fasta", "sites.tsv"],
)
def test_site_motif_bad_utf8_does_not_create_output(tmp_path: Path, bad_name: str) -> None:
    sequences = tmp_path / "sequences.fasta"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGTACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    (tmp_path / bad_name).write_bytes(b"\xff\xfe\x00invalid")
    resource = tmp_path / "runtime/motif-resources"
    resource.mkdir(parents=True)
    output = tmp_path / "missing-parent" / "motif"

    with pytest.raises(ToolError, match="Could not read") as captured:
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


@pytest.mark.parametrize("bad_role", ["positive", "control", "annotations"])
def test_rna_motif_bad_utf8_does_not_create_output(tmp_path: Path, bad_role: str) -> None:
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    annotations = tmp_path / "annotations.tsv"
    positive.write_text(">p1\nACGU\n", encoding="utf-8")
    control.write_text(">c1\nUGCA\n", encoding="utf-8")
    annotations.write_text("label\tsequence_id\npositive\tp1\n", encoding="utf-8")
    selected = {
        "positive": positive,
        "control": control,
        "annotations": annotations,
    }[bad_role]
    selected.write_bytes(b"\xff\xfe\x00invalid")
    resource = tmp_path / "runtime/motif-resources"
    resource.mkdir(parents=True)
    output = tmp_path / "missing-parent" / "motif-rna"

    with pytest.raises(ToolError, match="Could not read") as captured:
        MotifTool(_runtime(tmp_path)).run(
            motif_mode="rna",
            species="human",
            positive_fasta=positive,
            control_fasta=control,
            motif_annotations=annotations,
            output_dir=output,
            methods=("fimo",),
            resource_directory=resource,
        )
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


def test_motif_validation_failures_do_not_create_output(tmp_path: Path) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    positive = tmp_path / "positive.fa"
    control = tmp_path / "control.fa"
    for path, text in (
        (sequences, ">s1\nACGT\n"),
        (sites, "site\tlabel\ns1\tpositive\n"),
        (positive, ">p1\nACGU\n"),
        (control, ">c1\nUGCA\n"),
    ):
        path.write_text(text, encoding="utf-8")
    output = tmp_path / "invalid-motif"
    tool = MotifTool(_runtime(tmp_path))

    invalid_calls = [
        {
            "workflow": "GlycoRNA RT-stop mapping",
            "species": "human",
            "sequences": sequences,
            "sites": sites,
            "methods": ("ame", "ame"),
        },
        {
            "workflow": "GlycoRNA RT-stop mapping",
            "species": "unknown",
            "sequences": sequences,
            "sites": sites,
        },
        {
            "motif_mode": "rna",
            "workflow": "GlycoRNA RT-stop mapping",
            "species": "human",
            "positive_fasta": positive,
            "control_fasta": control,
        },
        {
            "motif_mode": "rna",
            "species": "human",
            "positive_fasta": positive,
            "control_fasta": control,
            "sites": sites,
        },
        {
            "motif_mode": "invalid",
            "species": "human",
            "positive_fasta": positive,
            "control_fasta": control,
        },
        {
            "workflow": "GlycoRNA RT-stop mapping",
            "species": "human",
            "sequences": sequences,
            "sites": sites,
            "methods": (1,),
        },
        {
            "species": "human",
            "sequences": sequences,
            "sites": sites,
        },
        {
            "workflow": "GlycoRNA RT-stop mapping",
            "species": "human",
            "sequences": sequences,
            "sites": sites,
            "positive_fasta": positive,
        },
        {
            "workflow": "GlycoRNA RT-stop mapping",
            "species": "human",
            "sites": sites,
        },
        {
            "motif_mode": "rna",
            "species": "human",
            "positive_fasta": positive,
        },
        {
            "workflow": "not-a-workflow",
            "species": "human",
            "sequences": sequences,
            "sites": sites,
        },
    ]
    for kwargs in invalid_calls:
        with pytest.raises(ToolError):
            tool.run(output_dir=output, **kwargs)
        assert not output.exists()


def test_motif_missing_resources_does_not_create_output(tmp_path: Path) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    output = tmp_path / "missing-parent" / "motif"
    with pytest.raises(ToolError, match="motif-library prepare"):
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
        )
    assert not output.exists()
    assert not output.parent.exists()


def test_secondary_missing_binaries_does_not_create_output(tmp_path: Path) -> None:
    output = tmp_path / "missing-parent" / "secondary"
    with pytest.raises(ToolError, match="RNAfold, RNAforester, RNAdistance"):
        SecondaryStructureTool(_runtime(tmp_path)).run(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=output,
        )
    assert not output.exists()
    assert not output.parent.exists()


def test_motif_path_resolution_failures_do_not_create_output(tmp_path: Path) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    loop = tmp_path / "loop"
    loop.symlink_to(loop)

    invalid_input_output = tmp_path / "missing-input" / "motif"
    with pytest.raises(
        ToolError,
        match=r"Could not normalize motif input sequences\.fasta",
    ):
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=loop,
            sites=sites,
            output_dir=invalid_input_output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert not invalid_input_output.exists()
    assert not invalid_input_output.parent.exists()

    invalid_resource_output = tmp_path / "missing-resource" / "motif"
    with pytest.raises(ToolError, match="Could not normalize motif resource directory"):
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=invalid_resource_output,
            methods=("ame",),
            resource_directory=loop,
        )
    assert not invalid_resource_output.exists()
    assert not invalid_resource_output.parent.exists()


def test_motif_native_failure_rolls_back_new_output(tmp_path: Path, monkeypatch) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    output = tmp_path / "missing-parent" / "motif"

    def fail(*args, **kwargs):
        raise OSError("native execution failed")

    _module(monkeypatch, "glycoserver.motif_analysis", run_analysis=fail)
    with pytest.raises(ToolError, match="Motif analysis failed"):
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert not output.exists()
    assert not output.parent.exists()


@pytest.mark.parametrize("tool", ["blast", "secondary", "motif"])
def test_native_dependency_failure_precedes_output_creation(
    tmp_path: Path,
    monkeypatch,
    tool: str,
) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    monkeypatch.delitem(sys.modules, f"glycoserver.{tool}_analysis", raising=False)
    monkeypatch.setattr("glycornascout.tools.activated_runtime", lambda runtime: _NullContext())
    output = tmp_path / "missing-parent" / tool

    if tool == "blast":
        binary = tmp_path / "blastn"
        binary.write_text("", encoding="utf-8")
        with pytest.raises(ToolError):
            BlastTool(_runtime(tmp_path, binary=binary)).run(
                query=">q\nACGT\n",
                target=">t\nACGT\n",
                output_dir=output,
            )

    elif tool == "secondary":
        runtime = _runtime(tmp_path, binaries=_secondary_binaries(tmp_path))
        runtime.python_executable = tmp_path / "missing-python"
        with pytest.raises(ToolError):
            SecondaryStructureTool(runtime).run(
                query=">q\nACGT\n",
                target=">t\nACGT\n",
                output_dir=output,
            )

    else:
        sequences = tmp_path / "sequences.fa"
        sites = tmp_path / "sites.tsv"
        sequences.write_text(">s1\nACGT\n", encoding="utf-8")
        sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
        resource = _motif_library(tmp_path / "runtime/motif-resources")
        with pytest.raises(ToolError):
            MotifTool(_runtime(tmp_path)).run(
                workflow="GlycoRNA RT-stop mapping",
                species="human",
                sequences=sequences,
                sites=sites,
                output_dir=output,
                methods=("ame",),
                resource_directory=resource,
            )
    assert not output.exists()
    assert not output.parent.exists()


def test_rollback_failure_is_translated_to_domain_error(tmp_path: Path, monkeypatch) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    output = tmp_path / "motif-rollback"

    def fail(*args, **kwargs):
        raise OSError("native execution failed")

    real_rmtree = shutil.rmtree

    def remove_then_fail(path, *args, **kwargs):
        real_rmtree(path, *args, **kwargs)
        raise PermissionError("cleanup denied")

    _module(monkeypatch, "glycoserver.motif_analysis", run_analysis=fail)
    monkeypatch.setattr("glycornascout.execution.shutil.rmtree", remove_then_fail)
    with pytest.raises(ToolError, match="Could not roll back") as captured:
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert "PermissionError" not in str(captured.value)
    assert not output.exists()


def test_motif_native_domain_failure_rolls_back_new_output(
    tmp_path: Path,
    monkeypatch,
) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    output = tmp_path / "motif-domain-failure"

    def fail(*args, **kwargs):
        raise ToolError("native motif contract failed")

    _module(monkeypatch, "glycoserver.motif_analysis", run_analysis=fail)
    with pytest.raises(ToolError, match="native motif contract failed"):
        MotifTool(_runtime(tmp_path)).run(
            workflow="GlycoRNA RT-stop mapping",
            species="human",
            sequences=sequences,
            sites=sites,
            output_dir=output,
            methods=("ame",),
            resource_directory=resource,
        )
    assert not output.exists()


def test_motif_native_package_path_and_ame_header_hook(
    tmp_path: Path,
    monkeypatch,
) -> None:
    package_dir = tmp_path / "native-package"
    package_dir.mkdir()
    (package_dir / "__init__.py").write_text("", encoding="utf-8")
    (package_dir / "motif_analysis.py").write_text(
        textwrap.dedent(
            """
            from pathlib import Path

            def parse_ame(path, motifs):
                return [{"header": Path(path).read_text(encoding="utf-8").splitlines()[0]}]

            def run_analysis(directory, resource, callback):
                raw = directory / "raw-ame.txt"
                raw.write_text("1\\tDB\\tID\\nrow\\n", encoding="utf-8")
                normal = directory / "normal-ame.txt"
                normal.write_text("rank\\tmotif_DB\\tmotif_ID\\nrow\\n", encoding="utf-8")
                return {
                    "raw": parse_ame(raw, {}),
                    "normal": parse_ame(normal, {}),
                }
            """
        ),
        encoding="utf-8",
    )
    package = ModuleType("glycoserver")
    package.__file__ = str(package_dir / "__init__.py")
    package.__path__ = [str(package_dir)]
    monkeypatch.setitem(sys.modules, "glycoserver", package)
    monkeypatch.delitem(sys.modules, "glycoserver.motif_analysis", raising=False)
    monkeypatch.setattr("glycornascout.tools.activated_runtime", lambda runtime: _NullContext())

    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    resource = _motif_library(tmp_path / "runtime/motif-resources")
    result = MotifTool(_runtime(tmp_path)).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=tmp_path / "motif-hook",
        methods=("ame",),
        resource_directory=resource,
    )
    assert result["raw"][0]["header"].startswith("rank\tmotif_DB\tmotif_ID")
    assert result["normal"][0]["header"].startswith("rank\tmotif_DB\tmotif_ID")


def test_streme_only_runs_without_prepared_or_explicit_library(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    output = tmp_path / "motif-streme"
    seen: dict[str, object] = {}

    def run_analysis(directory, resource, callback):
        seen["directory"] = directory
        seen["resource"] = resource
        seen["request"] = json.loads((directory / "request.json").read_text(encoding="utf-8"))
        return {"kind": "motif", "mode": "site", "library": None}

    _module(monkeypatch, "glycoserver.motif_analysis", run_analysis=run_analysis)
    result = MotifTool(_runtime(tmp_path)).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=output,
        methods=("streme",),
    )
    assert result == {"kind": "motif", "mode": "site", "library": None}
    assert seen["resource"] == seen["directory"] == output
    assert "library" not in seen["request"]


def test_explicit_motif_library_overrides_prepared_cache(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = _official_motif_source(tmp_path / "official-source")
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "cache"))
    prepared = prepare_motif_library("human", source)
    explicit = _motif_library(tmp_path / "explicit-library")
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")
    seen: dict[str, object] = {}

    def run_analysis(directory, resource, callback):
        seen["resource"] = resource
        return {"kind": "motif", "provenance": {"library_sha256": "digest"}}

    _module(monkeypatch, "glycoserver.motif_analysis", run_analysis=run_analysis)
    output = tmp_path / "motif-explicit"
    MotifTool(_runtime(tmp_path)).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=output,
        methods=("ame",),
        resource_directory=explicit,
    )
    assert seen["resource"] == explicit
    assert Path(str(prepared["path"])) != explicit


def test_prepared_motif_library_provenance_is_persisted(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = _official_motif_source(tmp_path / "official-source")
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "cache"))
    prepare_motif_library("human", source)
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGT\n", encoding="utf-8")
    sites.write_text("site\tlabel\ns1\tpositive\n", encoding="utf-8")

    def run_analysis(directory, resource, callback):
        return {"kind": "motif", "provenance": {"library_sha256": "meme-digest"}}

    _module(monkeypatch, "glycoserver.motif_analysis", run_analysis=run_analysis)
    output = tmp_path / "motif-prepared"
    result = MotifTool(_runtime(tmp_path)).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=output,
        methods=("fimo",),
    )
    persisted = json.loads((output / "result.json").read_text(encoding="utf-8"))
    assert persisted == result
    assert result["library"]["name"] == "CISBP-RNA"
    assert result["library"]["content_sha256"]
    assert result["provenance"]["library_sha256"] == "meme-digest"
    for key in (
        "library_source_sha256",
        "library_source_table_sha256",
        "library_content_sha256",
        "library_manifest_sha256",
    ):
        assert result["provenance"][key]
