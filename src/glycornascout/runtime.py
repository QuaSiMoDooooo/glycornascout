"""Discovery and activation of the validated GlycoRNA native runtime."""

from __future__ import annotations

import json
import os
import shutil
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

from glycornascout.errors import DependencyError

DEFAULT_PROJECT_ROOT = Path("/mnt/raid/wutian/project/GlycoRNA_webserver")
DEFAULT_PIPELINE_ROOT = Path("/mnt/raid/wutian/project/GlycoRNA_pipeline")
DEFAULT_NATIVE_PYTHON = Path("/mnt/raid/wutian/.conda/envs/glycorna/bin/python")


@dataclass(frozen=True)
class RuntimePaths:
    """Resolved locations for the Web server and adjacent unified Pipeline."""

    project_root: Path
    pipeline_root: Path
    webserver_root: Path
    unified_root: Path
    registry_directory: Path | None
    python_executable: Path
    environment_prefix: Path

    @property
    def glycoserver_root(self) -> Path:
        """Return the import root containing the ``glycoserver`` package."""
        return self.webserver_root

    @property
    def active_selection_file(self) -> Path:
        """Return the persisted unified-reference selection."""
        return self.webserver_root / "workflow/active-unified-reference.json"

    @property
    def runtime_directory(self) -> Path:
        """Return the Web server runtime directory."""
        return self.webserver_root / "runtime"

    def binary(self, name: str) -> Path | None:
        """Resolve an external executable from the active Python environment."""
        candidate = self.environment_prefix / "bin" / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
        located = shutil.which(name)
        return Path(located) if located else None

    def validate(self) -> None:
        """Validate all paths required for native workflow execution."""
        required = {
            "glycoserver package": self.webserver_root / "glycoserver",
            "native workflow module": self.webserver_root / "glycoserver/literature.py",
            "unified Pipeline": self.unified_root,
            "unified Web entry": self.unified_root
            / "03-workflow-templates/main/src/unified-web-entry.py",
        }
        missing = [f"{label}: {path}" for label, path in required.items() if not path.exists()]
        if self.registry_directory is None:
            missing.append("unified workflow registry: not configured")
        elif not (self.registry_directory / "registry.json").is_file():
            missing.append(
                f"unified workflow registry: {self.registry_directory / 'registry.json'}"
            )
        if missing:
            raise DependencyError(
                "GlycoRNAScout native runtime is incomplete:\n- " + "\n- ".join(missing)
            )

    def metadata(self) -> dict[str, object]:
        """Return non-secret runtime paths and registry identity for provenance."""
        result: dict[str, object] = {
            "project_root": str(self.project_root),
            "pipeline_root": str(self.pipeline_root),
            "unified_root": str(self.unified_root),
            "python_executable": str(self.python_executable),
        }
        if self.active_selection_file.is_file():
            result["selection"] = json.loads(self.active_selection_file.read_text(encoding="utf-8"))
        return result


def _registry_from_file(path: Path) -> Path | None:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return None
    value = payload.get("registry_directory")
    return Path(value) if isinstance(value, str) and value else None


def discover_runtime(
    project_root: str | Path | None = None,
    *,
    pipeline_root: str | Path | None = None,
    unified_root: str | Path | None = None,
    registry_directory: str | Path | None = None,
    python_executable: str | Path | None = None,
) -> RuntimePaths:
    """Locate the validated native runtime from explicit paths or environment."""
    explicit = (
        project_root
        or os.environ.get("GLYCORNASCOUT_RUNTIME")
        or os.environ.get("GLYCOSERVER_ROOT")
    )
    candidates = [Path(explicit)] if explicit else []
    candidates.extend(
        [
            DEFAULT_PROJECT_ROOT,
            *(parent / "GlycoRNA_webserver" for parent in Path(__file__).resolve().parents),
        ]
    )
    selected: Path | None = None
    for candidate in candidates:
        root = candidate.resolve()
        if (root / "main/webserver/glycoserver").is_dir():
            selected = root
            break
        if root.name == "webserver" and (root / "glycoserver").is_dir():
            selected = root.parent.parent
            break
    if selected is None:
        raise DependencyError(
            "Could not locate GlycoRNA_webserver. Set GLYCORNASCOUT_RUNTIME or pass --project-root."
        )

    webserver = selected / "main/webserver"
    adjacent = pipeline_root or os.environ.get("GLYCO_PIPELINE_ROOT") or DEFAULT_PIPELINE_ROOT
    pipeline = Path(adjacent).resolve()
    unified = Path(
        unified_root
        or os.environ.get("GLYCO_UNIFIED_ROOT")
        or pipeline / "test/multi-species-pipeline-unified-version"
    ).resolve()
    registry_value = registry_directory or os.environ.get("GLYCO_UNIFIED_REGISTRY")
    registry = (
        Path(registry_value).resolve()
        if registry_value
        else _registry_from_file(webserver / "workflow/active-unified-reference.json")
    )
    configured_python = (
        python_executable
        or os.environ.get("GLYCORNASCOUT_PYTHON")
        or (os.environ.get("CONDA_PREFIX") or "").strip()
    )
    python_candidates: list[Path] = []
    if configured_python:
        configured = Path(configured_python)
        python_candidates.append(
            configured if configured.name.startswith("python") else configured / "bin/python"
        )
    python_candidates.extend([DEFAULT_NATIVE_PYTHON, Path(sys.executable)])
    executable = next(
        (candidate.resolve() for candidate in python_candidates if candidate.is_file()),
        Path(sys.executable).resolve(),
    )
    runtime = RuntimePaths(
        project_root=selected,
        pipeline_root=pipeline,
        webserver_root=webserver,
        unified_root=unified,
        registry_directory=registry,
        python_executable=executable,
        environment_prefix=executable.parent.parent,
    )
    runtime.validate()
    return runtime


@contextmanager
def native_python(runtime: RuntimePaths) -> Iterator[None]:
    """Temporarily expose the native environment through ``sys.executable``."""
    previous = sys.executable
    sys.executable = str(runtime.python_executable)
    try:
        yield
    finally:
        sys.executable = previous


@contextmanager
def activated_runtime(runtime: RuntimePaths) -> Iterator[RuntimePaths]:
    """Temporarily bind imports and native tools to one explicit runtime."""
    previous = {
        "GLYCO_PIPELINE_ROOT": os.environ.get("GLYCO_PIPELINE_ROOT"),
        "GLYCO_UNIFIED_ROOT": os.environ.get("GLYCO_UNIFIED_ROOT"),
        "GLYCO_UNIFIED_REGISTRY": os.environ.get("GLYCO_UNIFIED_REGISTRY"),
        "PATH": os.environ.get("PATH"),
    }
    os.environ["GLYCO_PIPELINE_ROOT"] = str(runtime.pipeline_root)
    os.environ["GLYCO_UNIFIED_ROOT"] = str(runtime.unified_root)
    if runtime.registry_directory is not None:
        os.environ["GLYCO_UNIFIED_REGISTRY"] = str(runtime.registry_directory)
    os.environ["PATH"] = (
        str(runtime.environment_prefix / "bin") + os.pathsep + os.environ.get("PATH", "")
    )
    sys.path.insert(0, str(runtime.glycoserver_root))
    try:
        yield runtime
    finally:
        sys.path.remove(str(runtime.glycoserver_root))
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def doctor(runtime: RuntimePaths) -> list[dict[str, object]]:
    """Return a machine-readable environment check."""
    checks: list[dict[str, object]] = [
        {"name": "python", "status": "ok", "detail": sys.version.split()[0]},
        {
            "name": "webserver",
            "status": "ok",
            "detail": str(runtime.webserver_root),
        },
        {
            "name": "pipeline",
            "status": "ok" if runtime.pipeline_root.is_dir() else "missing",
            "detail": str(runtime.pipeline_root),
        },
        {
            "name": "unified_registry",
            "status": "ok" if runtime.registry_directory is not None else "missing",
            "detail": str(runtime.registry_directory or ""),
        },
    ]
    for name in (
        "snakemake",
        "bowtie2",
        "bowtie",
        "samtools",
        "blastn",
        "RNAfold",
        "RNAforester",
        "RNAdistance",
        "ame",
        "fimo",
        "streme",
    ):
        path = runtime.binary(name)
        checks.append(
            {
                "name": name,
                "status": "ok" if path else "missing",
                "detail": str(path or ""),
            }
        )
    return checks
