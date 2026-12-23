import json
from pathlib import Path

import pytest

from glycornascout import native_tools as native_tools_module
from glycornascout.bootstrap import bootstrap_receipt_path
from glycornascout.errors import DependencyError
from glycornascout.native_tools import resolve_native_tool
from glycornascout.runtime import RuntimePaths


def _runtime(prefix: Path) -> RuntimePaths:
    return RuntimePaths(
        project_root=prefix,
        pipeline_root=prefix,
        webserver_root=prefix,
        unified_root=prefix,
        registry_directory=None,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=prefix,
        tool_prefix=prefix,
    )


def test_quantifier_requires_versioned_bootstrap_sentinel(tmp_path: Path) -> None:
    prefix = tmp_path / "prefix"
    executable = prefix / "bin/quantifier.pl"
    executable.parent.mkdir(parents=True)
    executable.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    executable.chmod(0o755)
    runtime = _runtime(prefix)

    with pytest.raises(DependencyError, match="verified prefix marker"):
        resolve_native_tool(runtime, "quantifier.pl")

    (prefix / "install_successful").write_text(
        json.dumps(
            {
                "schema": "glycornascout-prefix-install/v1",
                "tool": "mirdeep2",
                "version": "2.0.1.3",
            }
        ),
        encoding="utf-8",
    )
    tool = resolve_native_tool(runtime, "quantifier.pl")
    assert tool.path == executable.resolve()
    assert tool.mode == "bootstrap"


def test_bootstrap_version_probe_rejects_wrong_version(tmp_path: Path) -> None:
    prefix = tmp_path / "prefix"
    executable = prefix / "bin/bowtie2"
    executable.parent.mkdir(parents=True)
    executable.write_text("#!/bin/sh\necho 'bowtie2 version 2.4.4'\n", encoding="utf-8")
    executable.chmod(0o755)
    runtime = _runtime(prefix)

    with pytest.raises(DependencyError, match="version does not match"):
        resolve_native_tool(runtime, "bowtie2")


def test_cdhit_est_is_registered_with_an_exact_version_probe(tmp_path: Path) -> None:
    prefix = tmp_path / "prefix"
    executable = prefix / "bin/cd-hit-est"
    executable.parent.mkdir(parents=True)
    executable.write_text(
        "#!/bin/sh\necho 'CD-HIT version 4.8.1 (built on test)'\n",
        encoding="utf-8",
    )
    executable.chmod(0o755)

    tool = resolve_native_tool(_runtime(prefix), "cd-hit-est")

    assert tool.path == executable.resolve()
    assert tool.version == "4.8.1"
    assert tool.environment == "primary"


def test_unknown_native_tool_is_rejected(tmp_path: Path) -> None:
    with pytest.raises(DependencyError, match="not registered"):
        resolve_native_tool(_runtime(tmp_path / "prefix"), "unknown-tool")


def test_package_tool_materializes_beside_conda_prefix(tmp_path: Path) -> None:
    prefix = tmp_path / "prefix"

    tool = resolve_native_tool(_runtime(prefix), "wga_collapse")

    assert not prefix.exists()
    assert tool.path.parents[2] == bootstrap_receipt_path(prefix).parent
    assert tool.path.is_file()
    assert len(tool.sha256) == 64


def test_legacy_package_tool_cache_migrates_beside_conda_prefix(tmp_path: Path) -> None:
    seeded_prefix = tmp_path / "seeded"
    seeded = resolve_native_tool(_runtime(seeded_prefix), "wga_collapse")
    relative = seeded.path.relative_to(
        bootstrap_receipt_path(seeded_prefix).parent / "native-package"
    )
    legacy_prefix = tmp_path / "legacy"
    legacy = legacy_prefix / "native-package" / relative
    legacy.parent.mkdir(parents=True)
    legacy.write_bytes(seeded.path.read_bytes())
    legacy.chmod(0o755)

    migrated = resolve_native_tool(_runtime(legacy_prefix), "wga_collapse")

    assert not legacy_prefix.exists()
    assert migrated.path == (
        bootstrap_receipt_path(legacy_prefix).parent / "native-package" / relative
    )
    assert migrated.path.is_file()
    assert migrated.sha256 == seeded.sha256


def test_salmon_resolves_only_from_isolated_environment(tmp_path: Path) -> None:
    prefix = tmp_path / "prefix"
    primary = prefix / "bin/salmon"
    primary.parent.mkdir(parents=True)
    primary.write_text("#!/bin/sh\necho salmon 1.10.0\n", encoding="utf-8")
    primary.chmod(0o755)
    runtime = _runtime(prefix)

    with pytest.raises(DependencyError, match="environment 'salmon'"):
        resolve_native_tool(runtime, "salmon")

    isolated = prefix / "native/salmon-1.10.0/bin/salmon"
    isolated.parent.mkdir(parents=True)
    isolated.write_text("#!/bin/sh\necho salmon 1.10.0\n", encoding="utf-8")
    isolated.chmod(0o755)

    tool = resolve_native_tool(runtime, "salmon")
    assert tool.path == isolated.resolve()
    assert tool.environment == "salmon"
    assert tool.environment_prefix == isolated.parents[1].resolve()
    assert tool.as_dict()["environment"] == "salmon"


def _bound_kallisto_receipt(tmp_path: Path) -> tuple[dict[str, object], dict[str, object]]:
    prefix = tmp_path / "prefix"
    executable = prefix / "bin/kallisto"
    executable.parent.mkdir(parents=True)
    executable.write_text(
        "#!/bin/sh\necho 'kallisto, version 0.51.1'\n",
        encoding="utf-8",
    )
    executable.chmod(0o755)
    config: dict[str, object] = {"tools": {"kallisto": "/development/kallisto"}}
    receipt = native_tools_module.bind_native_tools(
        config,
        _runtime(prefix),
        task_root=tmp_path / "task",
    )
    return config, receipt


def test_bound_tool_receipt_allows_unrelated_manifest_growth(tmp_path: Path) -> None:
    config, receipt = _bound_kallisto_receipt(tmp_path)
    changed = json.loads(json.dumps(receipt))
    changed["manifest_sha256"] = "f" * 64
    config["web_native_tools"] = changed

    native_tools_module.verify_bound_native_tools(config, changed)


def test_bound_tool_receipt_rejects_changed_selected_definition(tmp_path: Path) -> None:
    config, receipt = _bound_kallisto_receipt(tmp_path)
    changed = json.loads(json.dumps(receipt))
    changed["tools"]["kallisto"]["definition_sha256"] = "0" * 64
    config["web_native_tools"] = changed

    with pytest.raises(DependencyError, match="definition changed"):
        native_tools_module.verify_bound_native_tools(config, changed)


def test_cpup_package_tool_has_standalone_install_identity(tmp_path: Path) -> None:
    prefix = tmp_path / "prefix"

    tool = resolve_native_tool(_runtime(prefix), "cpup")

    assert tool.mode == "package"
    assert tool.executable == "cpup"
    assert tool.sha256 == "6011886caf36559b5f131cc27d01c41d02cdea0df338c2f135b73cbd7513aff7"
    assert tool.path.is_file()
    assert not prefix.exists()
