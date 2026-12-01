import json

from typer.testing import CliRunner

from glycornascout.cli import app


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
