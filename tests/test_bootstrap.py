import json
import subprocess
from pathlib import Path

import pytest
import yaml

import glycornascout.bootstrap as bootstrap_module
from glycornascout.bootstrap import (
    bootstrap_receipt_path,
    execute_bootstrap,
    plan_bootstrap,
    read_bootstrap_receipt,
    write_bootstrap_script,
)
from glycornascout.errors import DependencyError
from glycornascout.native_tools import doctor_native_tool_checks, resolve_native_tool
from glycornascout.runtime import RuntimePaths


def test_plan_bootstrap_uses_packaged_explicit_lock_without_creating_prefix(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    prefix = tmp_path / "tools"
    plan = plan_bootstrap(prefix, solver="micromamba")
    assert plan.action == "create"
    assert plan.environment_file.name == "environment-linux-64.lock"
    assert plan.environment_file.is_file()
    lock_text = plan.environment_file.read_text(encoding="utf-8")
    assert "@EXPLICIT" in lock_text
    assert "cd-hit-4.8.1" in lock_text
    assert "micromamba create --yes --prefix" in " ".join(plan.command)
    assert not prefix.exists()
    assert "micromamba" in plan.command
    assert [operation.name for operation in plan.operations] == [
        "primary",
        "rt_stop_bowtie2",
        "salmon",
    ]
    assert plan.salmon_environment_file.name == "salmon-1.10.0.yml"


def test_plan_bootstrap_uses_explicit_solver_command_for_custom_lock(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    lock = tmp_path / "custom.lock"
    lock.write_text("@EXPLICIT\nhttps://example.invalid/package.conda\n", encoding="utf-8")

    plan = plan_bootstrap(tmp_path / "tools", solver="mamba", environment_file=lock)

    assert plan.command[:4] == ("mamba", "create", "--yes", "--prefix")
    assert "env" not in plan.command


def test_isolated_native_environment_recipes_do_not_require_python(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")

    plan = plan_bootstrap(tmp_path / "tools", solver="mamba")

    for recipe in (plan.secondary_environment_file, plan.salmon_environment_file):
        dependencies = yaml.safe_load(recipe.read_text(encoding="utf-8"))["dependencies"]
        assert not any(str(item).startswith("python=") for item in dependencies)


def test_plan_bootstrap_uses_update_for_existing_prefix(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    prefix = tmp_path / "tools"
    (prefix / "conda-meta").mkdir(parents=True)
    environment = tmp_path / "env.yml"
    environment.write_text("name: test\n", encoding="utf-8")
    plan = plan_bootstrap(prefix, solver="conda", environment_file=environment)
    assert plan.action == "update"
    assert "env" in plan.command
    assert "update" in plan.command


def test_plan_bootstrap_offline_reuses_complete_prefix_without_solver(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: None)
    prefix = tmp_path / "tools"
    (prefix / "conda-meta").mkdir(parents=True)
    (prefix / "native/rt-stop-bowtie2-2.4.4/conda-meta").mkdir(parents=True)
    (prefix / "native/salmon-1.10.0/conda-meta").mkdir(parents=True)

    plan = plan_bootstrap(prefix, offline=True)

    assert plan.action == "reuse"
    assert plan.solver is None
    assert plan.command == ()
    assert plan.additional_commands == ()
    assert plan.rt_stop_prefix.is_dir()
    assert plan.salmon_prefix.is_dir()


def test_plan_bootstrap_rejects_missing_environment_file(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    with pytest.raises(DependencyError, match="does not exist"):
        plan_bootstrap(
            tmp_path / "tools",
            solver="mamba",
            environment_file=tmp_path / "missing.yml",
        )


def test_plan_bootstrap_offline_does_not_reuse_when_salmon_prefix_is_missing(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: None)
    prefix = tmp_path / "tools"
    (prefix / "conda-meta").mkdir(parents=True)
    (prefix / "native/rt-stop-bowtie2-2.4.4/conda-meta").mkdir(parents=True)

    with pytest.raises(DependencyError, match="No conda-compatible bootstrap solver"):
        plan_bootstrap(prefix, offline=True)


def test_execute_bootstrap_sets_tool_prefix_and_translates_failure(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    prefix = tmp_path / "tools"
    environment = tmp_path / "env.yml"
    environment.write_text("name: test\n", encoding="utf-8")
    plan = plan_bootstrap(prefix, solver="conda", environment_file=environment)
    observed: dict[str, object] = {}

    def fail(command, **kwargs):
        observed["command"] = command
        observed["env"] = kwargs["env"]
        raise OSError("solver failed")

    monkeypatch.setattr("glycornascout.bootstrap.subprocess.run", fail)
    with pytest.raises(DependencyError, match="Native bootstrap failed"):
        execute_bootstrap(plan)
    assert observed["env"]["GLYCORNASCOUT_TOOL_PREFIX"] == str(prefix)
    assert str(prefix / "bin") in observed["env"]["PATH"]
    assert not prefix.exists()
    receipt = read_bootstrap_receipt(prefix)
    assert receipt["status"] == "failed"
    assert "solver failed" in receipt["error"]
    assert bootstrap_receipt_path(prefix).parent != prefix
    assert bootstrap_receipt_path(prefix).is_file()


def test_execute_bootstrap_writes_versioned_success_receipt_and_sentinel(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    prefix = tmp_path / "tools"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "bin/quantifier.pl").write_text("#!/usr/bin/env perl\n", encoding="utf-8")
    environment = tmp_path / "env.yml"
    environment.write_text("name: test\n", encoding="utf-8")
    plan = plan_bootstrap(prefix, solver="conda", environment_file=environment)
    monkeypatch.setattr(
        bootstrap_module.subprocess,
        "run",
        lambda command, **kwargs: subprocess.CompletedProcess(
            command,
            0,
            stdout=f"completed {' '.join(command)}\n",
            stderr="",
        ),
    )
    monkeypatch.setattr(
        bootstrap_module,
        "_verify_bootstrap_tools",
        lambda selected: (
            {
                "synthetic": {
                    "mode": "bootstrap",
                    "executable": "synthetic",
                    "path": str(selected / "bin/synthetic"),
                    "sha256": "a" * 64,
                    "version": "1.0",
                    "version_output": "synthetic 1.0",
                }
            },
            "b" * 64,
        ),
    )

    completed = execute_bootstrap(plan)

    assert completed.returncode == 0
    receipt_path = bootstrap_receipt_path(prefix)
    assert receipt_path.parent != prefix
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert receipt["schema_version"] == 2
    assert receipt["status"] == "succeeded"
    assert receipt["solver"] == "conda"
    assert receipt["offline"] is False
    assert set(receipt["environment_recipes"]) == {
        "primary",
        "rt_stop_bowtie2",
        "salmon",
    }
    assert set(receipt["environments"]) == {
        "primary",
        "rt_stop_bowtie2",
        "salmon",
    }
    assert receipt["native_tool_manifest_sha256"] == "b" * 64
    assert receipt["tools"]["synthetic"]["version"] == "1.0"
    sentinel = json.loads((prefix / "install_successful").read_text(encoding="utf-8"))
    assert sentinel["schema"] == "glycornascout-prefix-install/v1"
    assert sentinel["tool"] == "mirdeep2"
    assert sentinel["version"] == "2.0.1.3"


def test_execute_bootstrap_retry_replaces_failed_receipt(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    prefix = tmp_path / "tools"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "bin/quantifier.pl").write_text("#!/usr/bin/env perl\n", encoding="utf-8")
    environment = tmp_path / "env.yml"
    environment.write_text("name: test\n", encoding="utf-8")
    plan = plan_bootstrap(prefix, solver="conda", environment_file=environment)
    attempts = 0

    def run(command, **kwargs):
        nonlocal attempts
        attempts += 1
        if attempts == 1:
            raise OSError("first attempt failed")
        return subprocess.CompletedProcess(command, 0, stdout="retry succeeded\n", stderr="")

    monkeypatch.setattr(bootstrap_module.subprocess, "run", run)
    monkeypatch.setattr(
        bootstrap_module,
        "_verify_bootstrap_tools",
        lambda selected: ({"synthetic": {"path": str(selected)}}, "c" * 64),
    )
    with pytest.raises(DependencyError, match="first attempt failed"):
        execute_bootstrap(plan)
    assert read_bootstrap_receipt(prefix)["status"] == "failed"

    execute_bootstrap(plan)

    receipt = read_bootstrap_receipt(prefix)
    assert receipt["status"] == "succeeded"
    assert receipt["stdout"].splitlines() == ["retry succeeded"] * len(plan.operations)
    assert "error" not in receipt


def test_doctor_before_bootstrap_keeps_prefix_clean_and_reuses_offline(
    tmp_path: Path, monkeypatch
) -> None:
    prefix = tmp_path / "tools"
    runtime = RuntimePaths(
        project_root=prefix,
        pipeline_root=prefix,
        webserver_root=prefix,
        unified_root=prefix,
        registry_directory=None,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=prefix,
        tool_prefix=prefix,
    )
    checks = doctor_native_tool_checks(runtime)
    assert any(
        check["name"] == "native_tool:wga_collapse" and check["status"] == "ok" for check in checks
    )
    assert any(check["name"] == "native_tool:cpup" and check["status"] == "ok" for check in checks)
    assert not prefix.exists()

    environment = tmp_path / "env.yml"
    environment.write_text("name: test\n", encoding="utf-8")
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    plan = plan_bootstrap(prefix, solver="conda", environment_file=environment)
    observations: list[bool] = []

    def run(command, **kwargs):
        del kwargs
        observations.append(prefix.exists())
        selected = Path(command[command.index("--prefix") + 1])
        (selected / "conda-meta").mkdir(parents=True, exist_ok=True)
        return subprocess.CompletedProcess(command, 0, stdout="created\n", stderr="")

    monkeypatch.setattr(bootstrap_module.subprocess, "run", run)
    monkeypatch.setattr(
        bootstrap_module,
        "_verify_bootstrap_tools",
        lambda selected: ({"synthetic": {"path": str(selected)}}, "d" * 64),
    )
    execute_bootstrap(plan)

    assert observations[0] is False
    assert read_bootstrap_receipt(prefix)["status"] == "succeeded"
    assert bootstrap_receipt_path(prefix).is_file()
    assert resolve_native_tool(runtime, "wga_collapse").path.is_file()
    assert resolve_native_tool(runtime, "cpup").path.is_file()
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: None)
    offline = plan_bootstrap(prefix, offline=True)
    assert offline.action == "reuse"
    assert offline.command == ()


def test_write_bootstrap_script_is_atomic_and_records_prefix(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("glycornascout.bootstrap.shutil.which", lambda name: f"/bin/{name}")
    environment = tmp_path / "env.yml"
    environment.write_text("name: test\n", encoding="utf-8")
    plan = plan_bootstrap(
        tmp_path / "tools",
        solver="conda",
        environment_file=environment,
    )
    output = write_bootstrap_script(plan, tmp_path / "bootstrap.sh")
    text = output.read_text(encoding="utf-8")
    assert text.startswith("#!/usr/bin/env bash\n")
    assert "set -euo pipefail" in text
    assert "GLYCORNASCOUT_TOOL_PREFIX=" in text
    assert "'glycornascout' 'bootstrap'" in text
    assert "--execute" in text
    assert "--environment-file" in text
    assert str(plan.prefix) in text
    assert "doctor" in text
