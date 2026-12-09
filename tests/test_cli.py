import json

import pytest
from typer.testing import CliRunner

from glycornascout import cli
from glycornascout.cli import _motif_methods, app
from glycornascout.errors import ReferenceError


def test_catalog_json_does_not_need_native_runtime() -> None:
    result = CliRunner().invoke(app, ["catalog", "--json"])
    assert result.exit_code == 0
    payload = json.loads(result.stdout)
    assert len(payload) == 12
    assert payload[0]["id"] == "cell21"
    assert payload[0]["name"] == "GlycoRNA RT-stop mapping"
    assert all("source_directory" not in workflow for workflow in payload)


def test_catalog_route_filter() -> None:
    result = CliRunner().invoke(app, ["catalog", "--route", "site"])
    assert result.exit_code == 0
    assert "GlycoRNA RT-stop mapping" in result.stdout
    assert "WGA glycoRNA profiling" not in result.stdout
    assert "cell21" not in result.stdout.casefold()


def test_main_reports_domain_errors_without_a_traceback(monkeypatch, capsys) -> None:
    def fail() -> None:
        raise ReferenceError("reference unavailable")

    monkeypatch.setattr(cli, "app", fail)
    with pytest.raises(SystemExit) as error:
        cli.main()
    assert error.value.code == 1
    assert "Error: reference unavailable" in capsys.readouterr().err


def test_identify_exposes_one_stop_motif_options() -> None:
    result = CliRunner().invoke(
        app,
        ["identify", "--help"],
        color=False,
        env={"COLUMNS": "200", "NO_COLOR": "1", "TERM": "dumb"},
    )
    assert result.exit_code == 0
    assert "--mode" in result.stdout
    assert "--motif" in result.stdout
    assert "--motif-methods" in result.stdout
    assert _motif_methods("ame,STREME") == ("ame", "streme")

    with pytest.raises(Exception, match="comma-separated subset"):
        _motif_methods("ame,unknown")


def test_export_reproduction_without_runtime(tmp_path) -> None:
    result = tmp_path / "analysis/result"
    result.mkdir(parents=True)
    (result / "candidates.tsv").write_text("candidate_id\n", encoding="utf-8")
    (tmp_path / "config.yaml").write_text(
        "web_design:\n  pipeline_id: cell24\n  species: mouse\n  assembly: GRCm39\n"
        "  analysis_parameters:\n    rpm_fold: 4\n",
        encoding="utf-8",
    )
    output = tmp_path / "reproduction.json"
    args = ["export", "--result", str(tmp_path), "--kind", "reproduction", "--out", str(output)]
    runner = CliRunner()
    assert runner.invoke(app, args).exit_code == 0
    receipt = json.loads(output.read_text(encoding="utf-8"))
    assert receipt["analysis_parameters"] == {"rpm_fold": 4}
    assert receipt["workflow_name"] == "WGA glycoRNA profiling"
    assert receipt["records"] == ["config.yaml"]
    duplicate = runner.invoke(app, args)
    assert duplicate.exit_code != 0
    assert "already exists" in duplicate.output
