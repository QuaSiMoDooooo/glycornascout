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


def test_catalog_route_filter() -> None:
    result = CliRunner().invoke(app, ["catalog", "--route", "site"])
    assert result.exit_code == 0
    assert "cell21" in result.stdout
    assert "cell24" not in result.stdout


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
