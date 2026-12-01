from pathlib import Path

import pytest

from glycornascout.errors import DependencyError
from glycornascout.runtime import RuntimePaths, activated_runtime, discover_runtime, doctor


def test_runtime_validate_requires_complete_layout(tmp_path: Path) -> None:
    webserver = tmp_path / "main/webserver"
    (webserver / "glycoserver").mkdir(parents=True)
    (webserver / "glycoserver/literature.py").write_text("", encoding="utf-8")
    unified = tmp_path / "pipeline/unified"
    (unified / "03-workflow-templates/main/src").mkdir(parents=True)
    (unified / "03-workflow-templates/main/src/unified-web-entry.py").write_text(
        "", encoding="utf-8"
    )
    registry = tmp_path / "registry"
    registry.mkdir()
    (registry / "registry.json").write_text("{}", encoding="utf-8")
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path / "pipeline",
        webserver_root=webserver,
        unified_root=unified,
        registry_directory=registry,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )
    runtime.validate()


def test_runtime_validate_reports_registry(tmp_path: Path) -> None:
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path,
        webserver_root=tmp_path,
        unified_root=tmp_path,
        registry_directory=None,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )
    with pytest.raises(DependencyError, match="registry"):
        runtime.validate()


def test_discover_runtime_and_activate(tmp_path: Path, monkeypatch) -> None:
    project = tmp_path / "GlycoRNA_webserver"
    webserver = project / "main/webserver"
    (webserver / "glycoserver").mkdir(parents=True)
    (webserver / "glycoserver/literature.py").write_text("", encoding="utf-8")
    unified = tmp_path / "pipeline/unified"
    (unified / "03-workflow-templates/main/src").mkdir(parents=True)
    (unified / "03-workflow-templates/main/src/unified-web-entry.py").write_text(
        "", encoding="utf-8"
    )
    registry = tmp_path / "registry"
    registry.mkdir()
    (registry / "registry.json").write_text("{}", encoding="utf-8")
    (webserver / "workflow").mkdir()
    (webserver / "workflow/active-unified-reference.json").write_text(
        '{"registry_directory": "' + str(registry) + '"}',
        encoding="utf-8",
    )
    monkeypatch.setenv("GLYCORNASCOUT_RUNTIME", str(project))
    monkeypatch.setenv("GLYCO_PIPELINE_ROOT", str(tmp_path / "pipeline"))
    monkeypatch.setenv("GLYCO_UNIFIED_ROOT", str(unified))
    runtime = discover_runtime()
    assert runtime.project_root == project
    with activated_runtime(runtime):
        pass


def test_doctor_reports_binary_status(tmp_path: Path, monkeypatch) -> None:
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path,
        webserver_root=tmp_path,
        unified_root=tmp_path,
        registry_directory=tmp_path,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )
    monkeypatch.setattr(RuntimePaths, "binary", lambda self, name: Path("/bin") / name)
    checks = doctor(runtime)
    assert all(check["status"] == "ok" for check in checks)
