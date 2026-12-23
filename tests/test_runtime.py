import gzip
import hashlib
import importlib
import io
import json
import os
import subprocess
import sys
import tarfile
import threading
import time
import zipfile
from dataclasses import replace
from pathlib import Path

import pytest

import glycornascout.bootstrap as bootstrap_module
import glycornascout.native_tools as native_tools_module
import glycornascout.runtime as runtime_module
from glycornascout.errors import DependencyError
from glycornascout.motif_library import prepare_motif_library
from glycornascout.runtime import RuntimePaths, activated_runtime, discover_runtime, doctor


def test_packaged_native_runtime_manifest_matches_every_file() -> None:
    package_root = Path(runtime_module.__file__).resolve().parent
    runtime_root = package_root / "resources/native-runtime"
    manifest = json.loads((runtime_root / "manifest.json").read_text(encoding="utf-8"))
    missing = [
        relative for relative in manifest["files"] if not (runtime_root / relative).is_file()
    ]
    mismatched = [
        relative
        for relative, expected in manifest["files"].items()
        if (runtime_root / relative).is_file()
        and hashlib.sha256((runtime_root / relative).read_bytes()).hexdigest() != expected
    ]
    assert missing == []
    assert mismatched == []


def _write_tar_gz(
    path: Path,
    members: list[tuple[tarfile.TarInfo, bytes | None]],
) -> None:
    with (
        path.open("wb") as raw,
        gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as compressed,
        tarfile.open(fileobj=compressed, mode="w") as archive,
    ):
        for info, payload in members:
            if payload is not None:
                info.size = len(payload)
                archive.addfile(info, io.BytesIO(payload))
            else:
                archive.addfile(info)


def _regular_member(name: str) -> tarfile.TarInfo:
    info = tarfile.TarInfo(name)
    info.mode = 0o644
    info.mtime = 0
    return info


def _official_motif_source(path: Path) -> Path:
    (path / "pwms").mkdir(parents=True, exist_ok=True)
    (path / "RBP_Information.txt").write_text(
        "Motif_ID\tRBP_Status\tRBP_Species\tRBP_Name\tMSource_Type\n"
        "M001_2.00\tD\tHomo_sapiens\tExample RBP\tPBM\n",
        encoding="utf-8",
    )
    (path / "pwms/M001_2.00.txt").write_text(
        "Pos\tA\tC\tG\tU\n1\t0.25\t0.25\t0.25\t0.25\n",
        encoding="utf-8",
    )
    return path


def test_materialize_runtime_is_atomic_across_processes(tmp_path: Path) -> None:
    source = tmp_path / "resource"
    web = source / "web/payload.txt"
    unified_file = source / "unified/03-workflow-templates/main/payload.txt"
    registry = source / "registry"
    web.parent.mkdir(parents=True)
    unified_file.parent.mkdir(parents=True)
    registry.mkdir(parents=True)
    web.write_bytes(b"web\n" * 200_000)
    unified_file.write_text("unified\n", encoding="utf-8")
    source_unified = source / "unified"
    (registry / "registry.json").write_text(
        json.dumps(
            {"inputs": {str(unified_file): hashlib.sha256(unified_file.read_bytes()).hexdigest()}}
        ),
        encoding="utf-8",
    )
    (registry / "complete.json").write_text("{}\n", encoding="utf-8")
    manifest = {
        "files": {
            "web/payload.txt": hashlib.sha256(web.read_bytes()).hexdigest(),
            "unified/03-workflow-templates/main/payload.txt": hashlib.sha256(
                unified_file.read_bytes()
            ).hexdigest(),
        },
        "source_roots": {"unified_root": str(source_unified)},
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    destination = tmp_path / "cache/runtime"
    source_lock_bytes = b'{"schema_version":2}\n'
    source_lock_sha256 = hashlib.sha256(source_lock_bytes).hexdigest()
    code = (
        "import json,time\n"
        "from pathlib import Path\n"
        "import glycornascout.runtime as runtime\n"
        f"source=Path({str(source)!r})\n"
        f"destination=Path({str(destination)!r})\n"
        f"manifest=json.loads(Path({str(manifest_path)!r}).read_text())\n"
        f"source_lock={source_lock_bytes!r}\n"
        f"source_lock_sha256={source_lock_sha256!r}\n"
        "copy=runtime._copy_resource_tree\n"
        "def delayed(*args,**kwargs):\n"
        " time.sleep(0.25)\n"
        " return copy(*args,**kwargs)\n"
        "runtime._copy_resource_tree=delayed\n"
        "runtime._materialize_runtime(source,destination,manifest=manifest,manifest_sha='test',"
        "source_lock_bytes=source_lock,source_lock_sha256=source_lock_sha256)\n"
    )
    environment = dict(
        os.environ,
        PYTHONPATH=str(Path(__file__).parents[1] / "src")
        + (os.pathsep + os.environ["PYTHONPATH"] if os.environ.get("PYTHONPATH") else ""),
    )
    processes = [
        subprocess.Popen(
            [sys.executable, "-c", code],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=environment,
        )
        for _ in range(4)
    ]
    for process in processes:
        stdout, stderr = process.communicate(timeout=30)
        assert process.returncode == 0, (stdout, stderr)
    assert (destination / "web/payload.txt").read_bytes() == web.read_bytes()
    marker = json.loads((destination / ".glycornascout-runtime.json").read_text(encoding="utf-8"))
    assert marker["manifest_sha256"] == "test"
    assert marker["source_lock_sha256"] == source_lock_sha256
    assert (destination / "source-lock.json").read_bytes() == source_lock_bytes
    assert (
        marker["registry_sha256"]
        == hashlib.sha256((destination / "registry/registry.json").read_bytes()).hexdigest()
    )


def _external_runtime(tmp_path: Path, name: str) -> RuntimePaths:
    project = tmp_path / name
    webserver = project / "main/webserver"
    package = webserver / "glycoserver"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text(f'SOURCE = "{name}"\n', encoding="utf-8")
    (package / "literature.py").write_text("", encoding="utf-8")
    unified = tmp_path / f"{name}-unified"
    (unified / "03-workflow-templates/main/src").mkdir(parents=True)
    (unified / "03-workflow-templates/main/src/unified-web-entry.py").write_text(
        "", encoding="utf-8"
    )
    registry = tmp_path / f"{name}-registry"
    registry.mkdir()
    (registry / "registry.json").write_text("{}", encoding="utf-8")
    return RuntimePaths(
        project_root=project,
        pipeline_root=tmp_path / f"{name}-pipeline",
        webserver_root=webserver,
        unified_root=unified,
        registry_directory=registry,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )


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
    tool_prefix = tmp_path / "tools"
    monkeypatch.setenv("GLYCORNASCOUT_TOOL_PREFIX", str(tool_prefix))
    runtime = discover_runtime()
    assert runtime.project_root == project
    with activated_runtime(runtime):
        assert str(tool_prefix / "native/rt-stop-bowtie2-2.4.4/bin") in os.environ["PATH"]
        assert str(tool_prefix / "native/salmon-1.10.0/bin") in os.environ["PATH"]


def test_discover_runtime_rejects_invalid_explicit_path_without_fallback(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setenv("GLYCORNASCOUT_RUNTIME", str(tmp_path / "missing"))
    with pytest.raises(DependencyError, match="Explicit GlycoRNA native runtime is invalid"):
        discover_runtime()


def test_bundled_runtime_activates_scientific_modules_without_web_factory(
    tmp_path: Path, monkeypatch
) -> None:
    for name in (
        "GLYCORNASCOUT_RUNTIME",
        "GLYCOSERVER_ROOT",
        "GLYCO_PIPELINE_ROOT",
        "GLYCO_UNIFIED_ROOT",
        "GLYCO_UNIFIED_REGISTRY",
    ):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "home"))

    runtime = discover_runtime()
    assert runtime.source == "bundled"
    assert runtime.project_root.is_relative_to(tmp_path / "home")
    assert runtime.manifest_sha256 is not None
    source_selection = json.loads(runtime.active_selection_file.read_text(encoding="utf-8"))
    selection_metadata = runtime.metadata()["selection"]
    assert isinstance(selection_metadata, dict)
    assert selection_metadata["unified_root"] == str(runtime.unified_root)
    assert selection_metadata["registry_directory"] == str(runtime.registry_directory)
    assert selection_metadata["source_unified_root"] == source_selection["unified_root"]
    assert selection_metadata["source_registry_directory"] == source_selection["registry_directory"]
    marker = json.loads(
        (runtime.project_root / ".glycornascout-runtime.json").read_text(encoding="utf-8")
    )
    assert marker["schema_version"] == 4
    registry_path = runtime.registry_directory
    assert registry_path is not None
    registry = json.loads((registry_path / "registry.json").read_text(encoding="utf-8"))
    sealed_workflow = runtime.unified_root / "03-workflow-templates/main/config/workflows.json"
    sealed_key = str(sealed_workflow.resolve())
    assert (
        registry["inputs"][sealed_key] == hashlib.sha256(sealed_workflow.read_bytes()).hexdigest()
    )
    assert all(Path(key).is_relative_to(runtime.project_root) for key in registry["inputs"])

    with activated_runtime(runtime):
        package = importlib.import_module("glycoserver")
        identities = importlib.import_module("glycoserver.workflow_identity")
        workflow = importlib.import_module("glycoserver.workflow")
        selection = importlib.import_module("glycoserver.workflow_selection")
        importlib.import_module("workflow.site_statistics")
        assert not hasattr(package, "create_app")
        assert len(identities.IDENTITIES) == 12
        executable = (
            runtime.unified_root / "03-workflow-templates/main/01-build-templates/result/templates/"
            "complete-source-upload-v2/21-Cell-GSE136967/main/src/fasta_to_fastq.pl"
        )
        assert executable.stat().st_mode & 0o111
        normalized = identities.normalize_reference_manifest(
            {
                "contract_version": 3,
                "workflow_id": "GlycoRNA-RT-stop-mapping",
                "species": "human",
            }
        )
        assert normalized["pipeline_id"] == "cell21"
        assert "workflow_id" not in normalized
        with pytest.raises(ValueError, match="not registered"):
            identities.normalize_reference_manifest(
                {"contract_version": 3, "workflow_id": "unknown-workflow"}
            )
        assert runtime.webserver_root == workflow.ROOT
        assert Path(package.__file__).is_relative_to(runtime.webserver_root)
        from flask import Flask

        app = Flask("bundled-runtime-test")
        app.config.update(
            UNIFIED_ROOT=str(runtime.unified_root),
            UNIFIED_REGISTRY=str(runtime.registry_directory),
        )
        with app.app_context():
            entry = selection.current_entry()
            assert entry is not None
            template = entry.template(
                "cell21",
                "custom",
                example=False,
                include_downloads=False,
            )
            assert template["reference"] == "custom"
            assert template["species"] == "custom"

    assert "glycoserver" not in sys.modules


def test_bundled_runtime_binds_python_to_explicit_tool_prefix(
    tmp_path: Path,
    monkeypatch,
) -> None:
    for name in (
        "GLYCORNASCOUT_RUNTIME",
        "GLYCOSERVER_ROOT",
        "GLYCO_PIPELINE_ROOT",
        "GLYCO_UNIFIED_ROOT",
        "GLYCO_UNIFIED_REGISTRY",
        "GLYCORNASCOUT_PYTHON",
    ):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "home"))
    tool_prefix = tmp_path / "native-tools"
    (tool_prefix / "bin").mkdir(parents=True)
    (tool_prefix / "bin/python").symlink_to(Path(sys.executable))
    monkeypatch.setenv("GLYCORNASCOUT_TOOL_PREFIX", str(tool_prefix))

    runtime = discover_runtime()

    assert runtime.source == "bundled"
    assert runtime.tool_prefix == tool_prefix.resolve()
    assert runtime.python_executable == (tool_prefix / "bin/python").resolve()
    assert runtime.environment_prefix == tool_prefix.resolve()


def test_activated_runtime_switches_same_named_package_without_module_leak(
    tmp_path: Path,
) -> None:
    first = _external_runtime(tmp_path, "first")
    second = _external_runtime(tmp_path, "second")
    first.validate()
    second.validate()

    with activated_runtime(first):
        module = importlib.import_module("glycoserver")
        assert module.SOURCE == "first"
        assert Path(module.__file__).is_relative_to(first.webserver_root)

    with activated_runtime(second):
        module = importlib.import_module("glycoserver")
        assert module.SOURCE == "second"
        assert Path(module.__file__).is_relative_to(second.webserver_root)
        assert os.environ["GLYCORNASCOUT_RUNTIME_SOURCE"] == "external"

    assert "glycoserver" not in sys.modules


def test_source_reference_bundle_accepts_registered_public_or_native_identity(
    tmp_path: Path,
) -> None:
    for manifest in (
        {"workflow_id": "WGA-glycoRNA-profiling"},
        {"pipeline_id": "cell24"},
    ):
        bundle = tmp_path / "source.zip"
        with zipfile.ZipFile(bundle, "w") as archive:
            archive.writestr("web-reference.json", json.dumps(manifest))
        assert runtime_module.source_reference_bundle(bundle, "WGA-glycoRNA-profiling") == bundle


def test_source_reference_bundle_rejects_unregistered_or_mismatched_identity(
    tmp_path: Path,
) -> None:
    for manifest, message in (
        ({}, "must declare a workflow identity"),
        ({"pipeline_id": "cell21"}, "does not match the selected workflow"),
        ({"workflow_id": "GlycoRNA-RT-stop-mapping"}, "public workflow ID does not match"),
    ):
        bundle = tmp_path / "source.zip"
        with zipfile.ZipFile(bundle, "w") as archive:
            archive.writestr("web-reference.json", json.dumps(manifest))
        with pytest.raises(runtime_module.ConfigurationError, match=message):
            runtime_module.source_reference_bundle(bundle, "WGA-glycoRNA-profiling")


def test_bundled_reference_upload_maps_public_workflow_without_external_runtime(
    tmp_path: Path, monkeypatch
) -> None:
    for name in (
        "GLYCORNASCOUT_RUNTIME",
        "GLYCOSERVER_ROOT",
        "GLYCO_PIPELINE_ROOT",
        "GLYCO_UNIFIED_ROOT",
        "GLYCO_UNIFIED_REGISTRY",
    ):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "home"))
    runtime = discover_runtime()
    bundle = tmp_path / "public-reference.zip"
    with activated_runtime(runtime):
        from glycoserver.reference_contracts import optional_roles, required_roles
        from glycoserver.reference_uploads import inspect_bundle

        roles = set(required_roles("cell21", "human", "unified-2026-11-07-v1", None)) | set(
            optional_roles("cell21", "unified-2026-11-07-v1")
        )
        files = [
            {
                "role": role,
                "path": f"sources/{role}.fa",
                "format": "FASTA",
                "required": True,
            }
            for role in sorted(roles)
        ]
        manifest = {
            "contract_version": 3,
            "workflow_id": "GlycoRNA-RT-stop-mapping",
            "species": "human",
            "reference_snapshot": "unified-2026-11-07-v1",
            "reference_root": "reference",
            "assembly": "GRCh38.p14",
            "files": files,
        }
        with zipfile.ZipFile(bundle, "w") as archive:
            archive.writestr("web-reference.json", json.dumps(manifest))
            for row in files:
                archive.writestr(f"reference/{row['path']}", ">reference\nACGU\n")

        profile = inspect_bundle(
            bundle,
            {
                "pipeline_id": "cell21",
                "species": "custom",
                "assembly": "GRCh38.p14",
            },
        )

    assert profile["pipeline_id"] == "cell21"
    assert "workflow_id" not in profile
    with zipfile.ZipFile(bundle) as archive:
        stored = json.loads(archive.read("web-reference.json"))
    assert stored["workflow_id"] == "GlycoRNA-RT-stop-mapping"
    assert "pipeline_id" not in stored


def test_activated_runtime_clears_inherited_registry_when_runtime_has_none(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.setenv("GLYCO_UNIFIED_REGISTRY", "stale-registry")
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path / "pipeline",
        webserver_root=tmp_path / "webserver",
        unified_root=tmp_path / "unified",
        registry_directory=None,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )
    with activated_runtime(runtime):
        assert "GLYCO_UNIFIED_REGISTRY" not in os.environ
    assert os.environ["GLYCO_UNIFIED_REGISTRY"] == "stale-registry"


def test_activated_runtime_disables_bytecode_writes_and_restores_state(
    tmp_path: Path, monkeypatch
) -> None:
    monkeypatch.delenv("PYTHONDONTWRITEBYTECODE", raising=False)
    previous_dont_write_bytecode = sys.dont_write_bytecode
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path / "pipeline",
        webserver_root=tmp_path / "webserver",
        unified_root=tmp_path / "unified",
        registry_directory=None,
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )

    with activated_runtime(runtime):
        assert sys.dont_write_bytecode is True
        assert os.environ["PYTHONDONTWRITEBYTECODE"] == "1"

    assert sys.dont_write_bytecode is previous_dont_write_bytecode
    assert "PYTHONDONTWRITEBYTECODE" not in os.environ


def test_activated_runtime_binds_general_tools_from_tool_prefix(
    tmp_path: Path, monkeypatch
) -> None:
    for variable in (
        "GLYCO_BOWTIE2",
        "GLYCO_BOWTIE2_BUILD",
        "GLYCO_CUTADAPT",
    ):
        monkeypatch.delenv(variable, raising=False)
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "home"))
    prefix = tmp_path / "tools"
    (prefix / "bin").mkdir(parents=True)
    for name in ("bowtie2", "bowtie2-build", "cutadapt"):
        executable = prefix / "bin" / name
        executable.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        executable.chmod(0o755)

    runtime = replace(discover_runtime(), tool_prefix=prefix, environment_prefix=prefix)
    with activated_runtime(runtime):
        assert os.environ["GLYCO_BOWTIE2"] == str(prefix / "bin/bowtie2")
        assert os.environ["GLYCO_BOWTIE2_BUILD"] == str(prefix / "bin/bowtie2-build")
        assert os.environ["GLYCO_CUTADAPT"] == str(prefix / "bin/cutadapt")
        general_tools = importlib.import_module("glycoserver.general_tools")
        assert (
            Path(general_tools.resolve("bowtie2-build")) == (prefix / "bin/bowtie2-build").resolve()
        )

    assert "GLYCO_BOWTIE2" not in os.environ
    assert "GLYCO_BOWTIE2_BUILD" not in os.environ
    assert "GLYCO_CUTADAPT" not in os.environ


def test_activated_runtime_serializes_concurrent_process_state(tmp_path: Path) -> None:
    first = RuntimePaths(
        project_root=tmp_path / "first",
        pipeline_root=tmp_path / "first-pipeline",
        webserver_root=tmp_path / "first-webserver",
        unified_root=tmp_path / "first-unified",
        registry_directory=tmp_path / "first-registry",
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )
    second = RuntimePaths(
        project_root=tmp_path / "second",
        pipeline_root=tmp_path / "second-pipeline",
        webserver_root=tmp_path / "second-webserver",
        unified_root=tmp_path / "second-unified",
        registry_directory=tmp_path / "second-registry",
        python_executable=Path("/usr/bin/python"),
        environment_prefix=Path("/usr"),
    )
    barrier = threading.Barrier(2)
    guard = threading.Lock()
    active = 0
    maximum = 0

    def worker(runtime: RuntimePaths) -> None:
        nonlocal active, maximum
        barrier.wait()
        with activated_runtime(runtime):
            with guard:
                active += 1
                maximum = max(maximum, active)
            time.sleep(0.05)
            with guard:
                active -= 1

    threads = [
        threading.Thread(target=worker, args=(first,)),
        threading.Thread(target=worker, args=(second,)),
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert maximum == 1


def test_runtime_motif_resources_does_not_materialize_a_bundled_archive(
    tmp_path: Path,
) -> None:
    webserver = tmp_path / "webserver"
    runtime_directory = webserver / "runtime"
    runtime_directory.mkdir(parents=True)
    archive = runtime_directory / "motif-resources.tar.gz"
    archive.write_bytes(b"legacy bytes are not materialized")
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path,
        webserver_root=webserver,
        unified_root=tmp_path,
        registry_directory=None,
        python_executable=Path(sys.executable),
        environment_prefix=Path(sys.prefix),
    )

    resource = runtime.motif_resources

    assert resource == webserver / "runtime/motif-resources"
    assert not (tmp_path / "motif-resources").exists()
    assert archive.read_bytes() == b"legacy bytes are not materialized"


def test_doctor_reports_binary_status(tmp_path: Path, monkeypatch) -> None:
    webserver = tmp_path / "webserver"
    (webserver / "glycoserver").mkdir(parents=True)
    (webserver / "glycoserver/literature.py").write_text("", encoding="utf-8")
    (webserver / "workflow").mkdir()
    (webserver / "workflow/active-unified-reference.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "unified_root": str(tmp_path / "unified"),
                "registry_directory": str(tmp_path / "registry"),
                "registry_sha256": "a" * 64,
            }
        ),
        encoding="utf-8",
    )
    unified = tmp_path / "unified"
    (unified / "03-workflow-templates/main/src").mkdir(parents=True)
    (unified / "03-workflow-templates/main/src/unified-web-entry.py").write_text(
        "",
        encoding="utf-8",
    )
    registry = tmp_path / "registry"
    registry.mkdir()
    (registry / "registry.json").write_text("{}", encoding="utf-8")
    tool_prefix = tmp_path / "tools"
    tool_prefix.mkdir()
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "cache"))
    runtime = RuntimePaths(
        project_root=tmp_path,
        pipeline_root=tmp_path,
        webserver_root=webserver,
        unified_root=unified,
        registry_directory=registry,
        python_executable=Path(sys.executable),
        environment_prefix=tmp_path / "environment",
        tool_prefix=tool_prefix,
    )
    monkeypatch.setattr(runtime_module, "_import_module", lambda name: object())
    monkeypatch.setattr(
        native_tools_module,
        "doctor_native_tool_checks",
        lambda runtime: [
            {
                "name": "native_tool:synthetic",
                "status": "ok",
                "detail": "synthetic",
                "remediation": "",
            }
        ],
    )
    monkeypatch.setattr(
        bootstrap_module,
        "validate_bootstrap_receipt",
        lambda prefix: {
            "status": "succeeded",
            "completed_at": "2026-01-01T00:00:00+00:00",
            "solver": "conda",
        },
    )
    monkeypatch.setattr(RuntimePaths, "binary", lambda self, name: Path("/bin") / name)
    monkeypatch.setattr(
        runtime_module.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(
            args[0],
            0,
            stdout="2.7.2\n",
            stderr="",
        ),
    )
    missing_checks = doctor(runtime)
    motif_missing = next(check for check in missing_checks if check["name"] == "motif_resources")
    assert motif_missing["status"] == "missing"
    assert motif_missing["required"] is False
    assert all(
        check["status"] == "ok" for check in missing_checks if check["name"] != "motif_resources"
    )

    prepared = prepare_motif_library(
        "human",
        _official_motif_source(tmp_path / "motif-source"),
    )
    checks = doctor(runtime)
    assert all(check["status"] == "ok" for check in checks)
    assert all("remediation" in check for check in checks)
    motif_check = next(check for check in checks if check["name"] == "motif_resources")
    assert motif_check["required"] is False
    assert any(check["name"] == "native_python_imports" for check in checks)

    manifest_path = Path(str(prepared["path"])) / "manifest.json"
    manifest_path.write_text("{}", encoding="utf-8")
    invalid_checks = doctor(runtime)
    motif_invalid = next(check for check in invalid_checks if check["name"] == "motif_resources")
    assert motif_invalid["status"] == "invalid"
    assert motif_invalid["required"] is False
    assert all(
        check["status"] == "ok" for check in invalid_checks if check.get("required") is not False
    )


def test_bundled_runtime_materializes_and_repairs_cpup_for_rpal(
    tmp_path: Path,
    monkeypatch,
) -> None:
    for name in (
        "GLYCORNASCOUT_RUNTIME",
        "GLYCOSERVER_ROOT",
        "GLYCO_PIPELINE_ROOT",
        "GLYCO_UNIFIED_ROOT",
        "GLYCO_UNIFIED_REGISTRY",
        "GLYCORNASCOUT_PYTHON",
        "GLYCORNASCOUT_TOOL_PREFIX",
    ):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("GLYCORNASCOUT_HOME", str(tmp_path / "home"))
    expected = "6011886caf36559b5f131cc27d01c41d02cdea0df338c2f135b73cbd7513aff7"

    runtime = discover_runtime()
    cpup = runtime.project_root / "bin/rpal-cpup-source/cpup"
    assert cpup.is_file()
    assert os.access(cpup, os.X_OK)
    assert hashlib.sha256(cpup.read_bytes()).hexdigest() == expected

    cpup.write_bytes(b"tampered executable")
    repaired = discover_runtime()
    assert repaired.project_root == runtime.project_root
    assert cpup.is_file()
    assert os.access(cpup, os.X_OK)
    assert hashlib.sha256(cpup.read_bytes()).hexdigest() == expected

    task = tmp_path / "task"
    task.mkdir()
    with activated_runtime(repaired):
        from glycoserver.literature_worker import prepare_rpal_cpup

        source, executable = prepare_rpal_cpup(task, {"project_root": str(task)})
    assert source == cpup
    assert executable == task / "bin/rpal-cpup-source/cpup"
    assert executable.is_file()
    assert hashlib.sha256(executable.read_bytes()).hexdigest() == expected
