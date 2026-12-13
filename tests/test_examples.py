from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

import glycornascout.api as api_module
import glycornascout.cli as cli_module
from glycornascout import GlycoRNAScout
from glycornascout.cli import app
from glycornascout.errors import ResultError
from glycornascout.examples import EXAMPLE_FILES, materialize_example


def _verify_payload(root: Path) -> None:
    for relative, expected in EXAMPLE_FILES.items():
        path = root.joinpath(*relative.split("/"))
        assert path.is_file()
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected


def test_example_materializes_checksum_pinned_real_result(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    output = tmp_path / "quickstart-result"
    assert materialize_example(output) == output
    _verify_payload(output)

    def fail_runtime(_: Path | None) -> None:
        raise AssertionError("reading candidates must not discover the native runtime")

    monkeypatch.setattr(api_module, "discover_runtime", fail_runtime)
    client = GlycoRNAScout()
    result = client.results(output)
    candidates = result.candidates()
    assert len(candidates) == 39
    assert candidates[0]["candidate_id"] == "Candidate-000001"
    assert candidates[0]["rna_id"] == "URS00027E1AA4_10090"


def test_example_refuses_to_mix_with_existing_output(tmp_path: Path) -> None:
    output = tmp_path / "quickstart-result"
    output.mkdir()
    sentinel = output / "keep.txt"
    sentinel.write_text("keep\n", encoding="utf-8")

    with pytest.raises(ResultError, match="new or an empty directory"):
        materialize_example(output)
    assert sentinel.read_text(encoding="utf-8") == "keep\n"
    assert {path.name for path in output.iterdir()} == {"keep.txt"}


def test_example_cli_export_uses_the_packaged_result(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    output = tmp_path / "quickstart-result"
    exported = tmp_path / "candidates.tsv"
    runner = CliRunner()

    created = runner.invoke(app, ["example", "--out", str(output)])
    assert created.exit_code == 0, created.output
    assert created.stdout.strip() == str(output)

    def fail_runtime(_: Path | None) -> None:
        raise AssertionError("candidate export must not discover the native runtime")

    monkeypatch.setattr(cli_module, "_runtime", fail_runtime)
    result = runner.invoke(
        app,
        [
            "export",
            "--result",
            str(output),
            "--kind",
            "candidates",
            "--out",
            str(exported),
        ],
    )
    assert result.exit_code == 0, result.output
    assert exported.read_bytes() == (output / "analysis/result/candidates.tsv").read_bytes()


def test_example_python_api_exports_annotations(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    output = tmp_path / "quickstart-result"
    client = GlycoRNAScout()
    client.example(output)

    def fail_runtime(_: Path | None) -> None:
        raise AssertionError("annotation export must not discover the native runtime")

    monkeypatch.setattr(api_module, "discover_runtime", fail_runtime)
    exported = client.export(
        result=output,
        kind="annotations",
        output=tmp_path / "annotations.json",
    )
    assert Path(exported) == tmp_path / "annotations.json"
    payload = json.loads(Path(exported).read_text(encoding="utf-8"))
    assert isinstance(payload, dict)
