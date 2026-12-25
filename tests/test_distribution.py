from __future__ import annotations

import hashlib
import json
import tomllib
import zipfile
from pathlib import Path

import pytest

from glycornascout.distribution import (
    MINIMUM_GLIBC,
    DistributionError,
    UnsupportedPlatformError,
    ensure_supported_platform,
    verify_wheel_runtime,
)

ROOT = Path(__file__).resolve().parents[1]


def _write_wheel(
    path: Path,
    *,
    omit_runtime_file: bool = False,
    omit_bootstrap_recipe: bool = False,
    omit_bootstrap_lock: bool = False,
    omit_web_snapshot: bool = False,
    omit_result_contract: bool = False,
    omit_package_tool: bool = False,
    tamper_package_tool: bool = False,
    unsafe_package_tool_runtime_path: bool = False,
    bytecode_in_manifest: bool = False,
    unmanifested_bytecode: bool = False,
    unsupported_elf_glibc: bool = False,
) -> None:
    elf_glibc = b"GLIBC_2.40" if unsupported_elf_glibc else b"GLIBC_2.39"
    runtime_files = {
        "web/native-helper": (
            b"\x7fELF\x02\x01\x01\x00"
            + b"\x00" * 8
            + (3).to_bytes(2, "little")
            + (62).to_bytes(2, "little")
            + b"\x00" * 44
            + elf_glibc
        ),
        "web/runtime.py": b"print('runtime')\n",
        "unified/source/tmp/helper.py": b"print('helper')\n",
    }
    if bytecode_in_manifest:
        runtime_files["web/__pycache__/runtime.cpython-310.pyc"] = b"cached\n"
    package_tool = b"#!/bin/sh\necho fixture-tool\n"
    package_tool_sha = hashlib.sha256(package_tool).hexdigest()
    manifest = {
        "schema_version": 1,
        "files": {
            relative: hashlib.sha256(data).hexdigest() for relative, data in runtime_files.items()
        },
    }
    native_tools = {
        "schema_version": 2,
        "environments": {
            "primary": {"relative_prefix": ".", "recipe": "environment.yml"},
            "salmon": {
                "relative_prefix": "native/salmon-1.10.0",
                "recipe": "salmon-1.10.0.yml",
            },
        },
        "package_tools": {
            "fixture_tool": {
                "mode": "package",
                "resource": "native-tools/fixture-tool",
                "sha256": package_tool_sha,
                "executable": "fixture-tool",
                "runtime_path": (
                    "../fixture-tool" if unsafe_package_tool_runtime_path else "bin/fixture-tool"
                ),
            }
        },
        "external_tools": {
            "salmon": {"mode": "bootstrap", "environment": "salmon"},
        },
    }
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(
            "glycornascout-0.1.0.dist-info/WHEEL",
            "\n".join(
                [
                    "Wheel-Version: 1.0",
                    "Generator: test",
                    "Root-Is-Purelib: false",
                    "Tag: py3-none-manylinux_2_39_x86_64",
                    "",
                ]
            ),
        )
        archive.writestr("glycornascout/py.typed", b"")
        archive.writestr("glycornascout/resources/adapter-contract.json", b"{}\n")
        archive.writestr("glycornascout/resources/source-lock.json", b"{}\n")
        if not omit_result_contract:
            archive.writestr("glycornascout/resources/result-contract.json", b"{}\n")
        archive.writestr("glycornascout/resources/bootstrap/environment.yml", b"name: tools\n")
        if not omit_bootstrap_lock:
            archive.writestr(
                "glycornascout/resources/bootstrap/environment-linux-64.lock",
                "# platform: linux-64\n@EXPLICIT\nhttps://example.invalid/tool.conda\n",
            )
        if not omit_bootstrap_recipe:
            archive.writestr(
                "glycornascout/resources/bootstrap/salmon-1.10.0.yml",
                b"name: salmon\n",
            )
        archive.writestr(
            "glycornascout/resources/native-tools/manifest.json",
            json.dumps(native_tools),
        )
        if not omit_package_tool:
            archive.writestr(
                "glycornascout/resources/native-tools/fixture-tool",
                b"tampered\n" if tamper_package_tool else package_tool,
            )
        archive.writestr("glycornascout/resources/workflow-contract.json", b"{}\n")
        if not omit_web_snapshot:
            archive.writestr("glycornascout/resources/web-contract-snapshot.json", b"{}\n")
        archive.writestr(
            "glycornascout/resources/examples/wga-pmn-real-subset/README.md",
            b"example\n",
        )
        for name in ("candidate-annotations.json", "candidates.tsv", "evidence.tsv"):
            archive.writestr(
                f"glycornascout/resources/examples/wga-pmn-real-subset/analysis/result/{name}",
                b"{}\n",
            )
        archive.writestr(
            "glycornascout/resources/native-runtime/manifest.json",
            json.dumps(manifest),
        )
        for relative, data in runtime_files.items():
            if omit_runtime_file and relative == "unified/source/tmp/helper.py":
                continue
            archive.writestr(
                f"glycornascout/resources/native-runtime/{relative}",
                data,
            )
        if unmanifested_bytecode:
            archive.writestr(
                "glycornascout/resources/native-runtime/web/__pycache__/extra.pyc",
                b"cached\n",
            )


def test_distribution_verifies_all_runtime_manifest_entries(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, omit_runtime_file=True)

    with pytest.raises(DistributionError, match=r"source/tmp/helper\.py"):
        verify_wheel_runtime(wheel)

    _write_wheel(wheel)
    result = verify_wheel_runtime(wheel)

    assert result.runtime_files == 3
    assert result.native_environments == 2
    assert len(result.manifest_sha256) == 64
    assert result.wheel_tag == "py3-none-manylinux_2_39_x86_64"
    assert result.root_is_purelib is False
    assert result.elf_files == 1
    assert result.max_glibc == "2.39"


def test_distribution_requires_every_bootstrap_recipe(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, omit_bootstrap_recipe=True)

    with pytest.raises(DistributionError, match=r"salmon-1\.10\.0\.yml"):
        verify_wheel_runtime(wheel)


def test_distribution_requires_the_explicit_bootstrap_lock(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, omit_bootstrap_lock=True)

    with pytest.raises(DistributionError, match=r"environment-linux-64\.lock"):
        verify_wheel_runtime(wheel)


def test_distribution_requires_the_web_contract_snapshot(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, omit_web_snapshot=True)

    with pytest.raises(DistributionError, match=r"web-contract-snapshot\.json"):
        verify_wheel_runtime(wheel)


def test_distribution_requires_the_public_result_contract(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, omit_result_contract=True)

    with pytest.raises(DistributionError, match=r"result-contract\.json"):
        verify_wheel_runtime(wheel)


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"omit_package_tool": True}, r"missing a required file.*fixture-tool"),
        ({"tamper_package_tool": True}, "checksum differs"),
        ({"unsafe_package_tool_runtime_path": True}, "Unsafe bundled runtime path"),
    ],
)
def test_distribution_verifies_packaged_native_tool_inventory(
    tmp_path: Path,
    options: dict[str, bool],
    message: str,
) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, **options)

    with pytest.raises(DistributionError, match=message):
        verify_wheel_runtime(wheel)


def test_distribution_rejects_a_generic_pure_python_wheel(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-any.whl"
    _write_wheel(wheel)
    with pytest.raises(DistributionError, match="manylinux_2_39_x86_64"):
        verify_wheel_runtime(wheel)


def test_distribution_rejects_manifest_bytecode(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, bytecode_in_manifest=True)

    with pytest.raises(DistributionError, match="bytecode"):
        verify_wheel_runtime(wheel)


def test_distribution_rejects_unmanifested_runtime_bytecode(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, unmanifested_bytecode=True)

    with pytest.raises(DistributionError, match=r"native-runtime.*__pycache__"):
        verify_wheel_runtime(wheel)


def test_distribution_rejects_elf_newer_than_the_wheel_glibc_contract(tmp_path: Path) -> None:
    wheel = tmp_path / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    _write_wheel(wheel, unsupported_elf_glibc=True)

    with pytest.raises(DistributionError, match=r"GLIBC 2\.40.*2\.39"):
        verify_wheel_runtime(wheel)


@pytest.mark.parametrize(
    ("system", "machine", "glibc", "message"),
    [
        ("win32", "AMD64", (2, 39), "Linux x86-64"),
        ("linux", "aarch64", (2, 39), "Linux x86-64"),
        ("linux", "x86_64", (2, 38), "glibc 2.39"),
    ],
)
def test_platform_guard_rejects_unsupported_hosts(
    system: str,
    machine: str,
    glibc: tuple[int, int],
    message: str,
) -> None:
    with pytest.raises(UnsupportedPlatformError, match=message):
        ensure_supported_platform(system=system, machine=machine, glibc=glibc)


def test_platform_guard_accepts_linux_x86_64_with_supported_glibc() -> None:
    ensure_supported_platform(system="linux", machine="x86_64", glibc=(2, 39))


def test_release_platform_contract_and_auditwheel_gate_are_consistent() -> None:
    expected_tag = "py3-none-manylinux_2_39_x86_64"
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert MINIMUM_GLIBC == (2, 39)
    assert any(
        requirement.startswith("auditwheel>=")
        for requirement in project["project"]["optional-dependencies"]["dev"]
    )
    assert expected_tag in (ROOT / "hatch_build.py").read_text(encoding="utf-8")
    assert expected_tag in (ROOT / "src/glycornascout/distribution.py").read_text(encoding="utf-8")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "Linux x86-64" in readme
    assert "glibc 2.39" in readme
    assert "docs/installation.md" in readme
    for relative in ("docs/installation.md", "docs/installation.zh.md"):
        assert expected_tag in (ROOT / relative).read_text(encoding="utf-8")
    workflow = (ROOT / ".github/workflows/wheel-gate.yml").read_text(encoding="utf-8")
    assert "auditwheel show dist/*.whl" in workflow
    assert 'manylinux_2_39_x86_64"' in workflow


def test_distribution_build_excludes_editor_backups_and_transient_files() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    build = project["tool"]["hatch"]["build"]
    excludes = set(build["exclude"])
    assert {
        "**/__pycache__/**",
        "**/*.pyc",
        "**/*.pyo",
        "**/*.orig",
        "**/*.part",
        "**/*.tmp",
    } <= excludes
    artifacts = set(build["artifacts"])
    assert {
        "!src/glycornascout/resources/native-runtime/**/__pycache__/**",
        "!src/glycornascout/resources/native-runtime/**/*.pyc",
        "!src/glycornascout/resources/native-runtime/**/*.pyo",
        "!src/glycornascout/resources/native-runtime/**/*.orig",
        "!src/glycornascout/resources/native-runtime/**/*.part",
        "!src/glycornascout/resources/native-runtime/**/*.tmp",
    } <= artifacts
