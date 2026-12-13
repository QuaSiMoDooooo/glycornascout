import json

import pytest
from typer.main import get_command
from typer.testing import CliRunner

import glycornascout.bootstrap as bootstrap_module
from glycornascout import cli
from glycornascout.cli import _motif_methods, app
from glycornascout.errors import ReferenceError
from glycornascout.result_contract import COMPATIBILITY_MARKER


def test_catalog_json_does_not_need_native_runtime() -> None:
    result = CliRunner().invoke(app, ["catalog", "--json"])
    assert result.exit_code == 0
    payload = json.loads(result.stdout)
    assert len(payload) == 12
    assert payload[0]["id"] == payload[0]["public_id"] == "GlycoRNA-RT-stop-mapping"
    assert payload[0]["name"] == "GlycoRNA RT-stop mapping"
    assert all("engine_key" not in workflow for workflow in payload)
    assert all("source_directory" not in workflow for workflow in payload)


def test_catalog_route_filter() -> None:
    result = CliRunner().invoke(app, ["catalog", "--route", "site"])
    assert result.exit_code == 0
    assert "GlycoRNA RT-stop mapping" in result.stdout
    assert "WGA glycoRNA profiling" not in result.stdout
    assert "GlycoRNA-RT-stop-mapping" not in result.stdout.casefold()


def test_bootstrap_defaults_to_packaged_explicit_lock(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(
        bootstrap_module.shutil,
        "which",
        lambda name: f"/bin/{name}",
    )
    prefix = tmp_path / "native-tools"

    result = CliRunner().invoke(
        app,
        [
            "bootstrap",
            "--prefix",
            str(prefix),
            "--solver",
            "mamba",
            "--json",
        ],
    )

    assert result.exit_code == 0, result.output
    payload = json.loads(result.stdout)
    assert payload["environment_file"].endswith("environment-linux-64.lock")
    assert payload["environments"][0]["command"][:4] == [
        "mamba",
        "create",
        "--yes",
        "--prefix",
    ]
    assert not prefix.exists()


def test_reference_dry_run_records_offline_policy(tmp_path) -> None:
    output = tmp_path / "reference"
    result = CliRunner().invoke(
        app,
        [
            "reference",
            "--workflow",
            "MERR HRP-seq",
            "--species",
            "human",
            "--out",
            str(output),
            "--dry-run",
            "--offline",
        ],
    )
    assert result.exit_code == 0, result.output
    effective = json.loads((output / "plan/effective.json").read_text(encoding="utf-8"))
    assert effective["allow_network"] is False
    config = json.loads((output / "plan/config.json").read_text(encoding="utf-8"))
    assert config["allow_network"] is False
    payload = json.loads(result.stdout)
    assert payload["operation"] == "reference"


def test_reference_offline_execution_forwards_network_policy(
    monkeypatch,
    tmp_path,
) -> None:
    calls: dict[str, object] = {}

    class FakePlan:
        def as_dict(self) -> dict[str, object]:
            return {"workflow": "MERR-HRP-seq"}

    class FakeManager:
        def __init__(self, runtime) -> None:
            calls["runtime"] = runtime

        def plan(self, workflow, species, output_dir, **kwargs):
            calls["workflow"] = workflow
            calls["species"] = species
            calls["output_dir"] = output_dir
            calls["plan_kwargs"] = kwargs
            return FakePlan()

        def write_spec(self, plan, destination):
            calls["write_spec"] = destination
            return destination

        def build(self, plan, **kwargs):
            calls["build_kwargs"] = kwargs
            return tmp_path / "native-reference"

    output = tmp_path / "reference"
    monkeypatch.setattr(cli, "_runtime", lambda project_root: object())
    monkeypatch.setattr(cli, "AutoBuildManager", FakeManager)
    result = CliRunner().invoke(
        app,
        [
            "reference",
            "--workflow",
            "MERR HRP-seq",
            "--species",
            "human",
            "--out",
            str(output),
            "--build",
            "--offline",
        ],
    )
    assert result.exit_code == 0, result.output
    assert calls["plan_kwargs"] == {"spec_file": None, "allow_network": False}
    assert calls["build_kwargs"] == {"allow_network": False}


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
    identify = get_command(app).commands["identify"]
    identify_params = {parameter.name: parameter for parameter in identify.params}
    identify_options = {
        option for parameter in identify.params for option in getattr(parameter, "opts", ())
    }
    assert {"--mode", "--motif", "--motif-methods"} <= identify_options
    assert identify_params["motif_methods"].default == "ame,fimo,streme"
    assert "default: ame,fimo,streme" in identify_params["motif_methods"].help.casefold()
    assert identify_params["motif_flank"].default == 25
    assert "default: 25" in identify_params["motif_flank"].help.casefold()
    assert identify_params["motif_max_per_label"].default == 10000
    assert "default: 10000" in identify_params["motif_max_per_label"].help.casefold()

    tool_result = CliRunner().invoke(
        app,
        ["tool", "--help"],
        color=False,
        env={"COLUMNS": "200", "NO_COLOR": "1", "TERM": "dumb"},
    )
    assert tool_result.exit_code == 0
    tool = get_command(app).commands["tool"]
    tool_params = {parameter.name: parameter for parameter in tool.params}
    tool_options = {
        option for parameter in tool.params for option in getattr(parameter, "opts", ())
    }
    assert {
        "--sequence-scope",
        "--blast-task",
        "--motif-methods",
        "--motif-mode",
        "--positive-fasta",
        "--control-fasta",
        "--motif-annotations",
    } <= tool_options
    assert tool_params["sequence_scope"].default == "candidate"
    assert "default: candidate" in tool_params["sequence_scope"].help.casefold()
    assert tool_params["blast_task"].default == "blastn-short"
    assert "default: blastn-short" in tool_params["blast_task"].help.casefold()
    assert tool_params["evalue"].default == 10
    assert "default: 10" in tool_params["evalue"].help.casefold()
    assert tool_params["flank"].default == 25
    assert "default: 25" in tool_params["flank"].help.casefold()
    assert tool_params["max_per_label"].default == 10000
    assert "default: 10000" in tool_params["max_per_label"].help.casefold()
    assert tool_params["motif_methods"].default == "ame,fimo,streme"
    assert "default: ame,fimo,streme" in tool_params["motif_methods"].help.casefold()
    assert tool_params["motif_mode"].default == "site"
    assert "default: site" in tool_params["motif_mode"].help.casefold()
    assert "51-nt" in tool_params["flank"].help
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
    (tmp_path / "config.json").write_text(
        '{"workflow": "WGA-glycoRNA-profiling"}\n', encoding="utf-8"
    )
    (tmp_path / "task-binding.json").touch()
    (tmp_path / COMPATIBILITY_MARKER).write_text(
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
    output = tmp_path / "reproduction.json"
    args = ["export", "--result", str(tmp_path), "--kind", "reproduction", "--out", str(output)]
    runner = CliRunner()
    assert runner.invoke(app, args).exit_code == 0
    receipt = json.loads(output.read_text(encoding="utf-8"))
    assert receipt["analysis_parameters"] == {"rpm_fold": 4}
    assert receipt["workflow"] == "WGA-glycoRNA-profiling"
    assert receipt["workflow_name"] == "WGA glycoRNA profiling"
    assert receipt["records"] == ["config.json"]
    duplicate = runner.invoke(app, args)
    assert duplicate.exit_code != 0
    assert "already exists" in duplicate.output
