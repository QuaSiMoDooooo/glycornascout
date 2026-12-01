import json

import pytest
from typer.testing import CliRunner

from glycornascout import cli
from glycornascout.cli import app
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
