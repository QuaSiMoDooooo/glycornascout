"""Materialize a sealed native task with package-owned configuration."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import shutil
from copy import deepcopy
from pathlib import Path, PurePosixPath
from types import ModuleType
from typing import Any

import yaml

from glycornascout.adapter_contract import adapter_parameters, adapter_spec
from glycornascout.errors import ReferenceError, WorkflowError
from glycornascout.native_tools import bind_native_tools
from glycornascout.prepared_roles import COORDINATE_REQUIRED
from glycornascout.runtime import RuntimePaths, workflow_from_engine

_TASK_MODULE_SHA = "1b3ec6e7744f6cd5137cc7056b1167de792a29b81fd62f9211005f48a5f32ecb"
_PAPERLIKE_REVISION = "paperlike-unified-sources-v3"
_PAPERLIKE_SCHEMA = "cell21-paperlike-repeat-trna-v1"
_CELL21_HUMAN_FILTERS = {"repeat": "30", "trna": "unique", "genome": "30"}


def _task_helpers(base: Path) -> ModuleType:
    """Use the sealed entry's helpers, never its text-based local resolver."""
    source = base / "03-workflow-templates/main/src/unified-task-config.py"
    if hashlib.sha256(source.read_bytes()).hexdigest() != _TASK_MODULE_SHA:
        raise WorkflowError(
            "Uploaded-reference staging requires the verified template helper version"
        )
    spec = importlib.util.spec_from_file_location("glycornascout_sealed_task_helpers", source)
    if spec is None or spec.loader is None:
        raise WorkflowError("Cannot load the verified template staging helpers")
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def check_upload_publication_roles(pid: str, manifest: dict[str, Any]) -> None:
    """Require data consumed by result publication before starting native work."""
    if workflow_from_engine(pid).public_id in COORDINATE_REQUIRED and not any(
        row.get("role") == "rna_coordinates" for row in manifest["files"]
    ):
        raise ReferenceError("The source-only ZIP must supply the rna_coordinates sidecar")


def make_sealed_task(
    selected: Any,
    directory: Path,
    design: dict[str, Any],
    paths: dict[str, str],
    *,
    runtime: RuntimePaths | None = None,
) -> Path:
    """Create native configuration using the exact sealed sample and reference roles."""
    from glycoserver.workflow_selection import _group_aware_validation, _native_role_design

    raw = selected.raw
    design = _native_role_design(design, raw)
    base = Path(raw.base)
    helpers = _task_helpers(base)
    registry = helpers.REGISTRY
    pid, species = design["pipeline_id"], design["species"]
    custom = design["reference_source"] == "custom"
    entry = raw.entry(pid)
    profile = None
    prepared_contract = None
    with _group_aware_validation(raw):
        raw.validate(design)
        if custom:
            manifest = raw.inspect_bundle(paths["reference_bundle"], design)
            check_upload_publication_roles(pid, manifest)
        else:
            profile = entry["references"][species]
            prepared_contract = raw.prepared_contract(pid, species)
            manifest = deepcopy(prepared_contract["manifest"])
            if (
                prepared_contract["native_manifest_sha256"] != profile["native_manifest_sha256"]
                or prepared_contract["bundle_complete_sha256"] != profile["bundle_complete_sha256"]
                or manifest.get("reference_snapshot") != registry.SNAPSHOT
            ):
                raise ReferenceError("Prepared reference differs from the selected registry")
        identity = ("pipeline_id", "species", "assembly")
        if manifest.get("contract_version") != 3 or any(
            manifest.get(field) != design.get(field) for field in identity
        ):
            raise WorkflowError("Reference identity differs from the submitted design")
        prefix = manifest["reference_root"]
        if (
            not isinstance(prefix, str)
            or not prefix
            or PurePosixPath(prefix).is_absolute()
            or "\\" in prefix
            or set(prefix.split("/")) & {"", ".", ".."}
        ):
            raise WorkflowError("Reference manifest root must be a safe relative directory")
        binding = dict(entry["delivery_template"], pipeline_id=pid)
        original = registry.local(base, binding["path"], file=False)
        if directory.is_relative_to(original) or original.is_relative_to(directory):
            raise WorkflowError("Task staging cannot overlap the sealed template")
        with (original / "main/config/samples.tsv").open(encoding="utf-8") as stream:
            frozen = list(csv.DictReader(stream, delimiter="\t"))
        rows = helpers.native_samples(design, frozen, paths, raw.validate_groups)

    revision = manifest.get("reference_revision")
    schema = manifest.get("reference_schema")
    if revision == _PAPERLIKE_REVISION or schema == _PAPERLIKE_SCHEMA:
        if (
            pid != "cell21"
            or species != "human"
            or revision not in (None, _PAPERLIKE_REVISION)
            or schema not in (None, _PAPERLIKE_SCHEMA)
        ):
            raise ReferenceError(
                "The selected Cell21 reference schema is human-specific or incompatible"
            )
        if revision is None:
            manifest["reference_revision"] = _PAPERLIKE_REVISION
        if schema is None:
            manifest["reference_schema"] = _PAPERLIKE_SCHEMA
    for field in ("reference_snapshot", "reference_revision", "reference_schema"):
        expected = design.get(field)
        actual = manifest.get(field)
        if expected is not None and actual is not None and expected != actual:
            raise ReferenceError(f"Reference {field} differs from the submitted design")
        if actual is not None:
            design[field] = actual
    snapshot = registry.stage_template(base, binding, directory / "native-template")
    before = _hashes(snapshot, registry)
    native_config = snapshot / "main/config/config.json"
    cfg = helpers.rebind(registry.read(native_config), original, snapshot)
    submitted = design.get("adapter_parameters", design["analysis_parameters"])
    if not isinstance(submitted, dict):
        raise WorkflowError("Native adapter parameters must be an object")
    values = adapter_parameters(pid, submitted)
    cfg["adapter_parameters"] = values
    if pid == "cell21" and manifest.get("reference_schema") == _PAPERLIKE_SCHEMA:
        if values.get("mapq") != 30:
            raise WorkflowError(
                "Human Cell21 analyses require MAPQ 30 for Repeat and genome; "
                "tRNA uses unique mapping"
            )
        parameters = cfg.setdefault("parameters", {})
        if not isinstance(parameters, dict):
            raise WorkflowError("Native configuration parameters must be an object")
        parameters["cell21_rtstop_filters"] = dict(_CELL21_HUMAN_FILTERS)
    adapter = adapter_spec(pid)
    cfg["adapter_contract"] = {
        "schema_version": 1,
        "engine_key": pid,
        "public_id": adapter.public_id,
        "replicate_mode": adapter.replicate_mode,
    }
    # Cell24's external Snakefile consumes this derived file, not a rewritten
    # source anchor. Keep its values sourced from the public adapter contract.
    if pid == "cell24":
        policy = cfg["cell24_identification"]
        policy.update(
            counts_per_library=values["counts_per_library"],
            FDR_strictly_less_than=values["fdr"],
            RPM_fold_at_least=values["rpm_fold"],
            author_benchmark=None,
        )
        policy_path = native_config.with_name("cell24-identification.json")
        _write_json(policy_path, policy)
        cfg.update(cell24_identification_file=str(policy_path), cell24_author_benchmark=None)
    if custom:
        reference = directory / "custom-reference" / prefix
    else:
        assert profile is not None
        reference = registry.local(base, profile["native_reference"], file=False)
        if registry.sha(reference / "complete.json") != profile["native_manifest_sha256"]:
            raise ReferenceError("Prepared native reference changed before task binding")
    samples = directory / "native-samples.tsv"
    for path in (samples, native_config.with_name("samples.tsv")):
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    cfg.update(
        project_root=str(directory),
        source_workflow=str(snapshot / "source"),
        references={species: str(reference)},
        samples=str(samples),
        output=str(directory / "analysis/native"),
        threads=4,
        species=species,
        web_design=deepcopy(design),
        files=paths,
        reference_snapshot=manifest.get("reference_snapshot"),
        reference_revision=manifest.get("reference_revision"),
        reference_schema=manifest.get("reference_schema"),
    )
    if custom:
        cfg["web_reference_profile"] = manifest
        cfg["uploaded_reference"] = {
            "schema_version": 1,
            "workflow": pid,
            "species": species,
            "snapshot": manifest.get("reference_snapshot"),
            "revision": manifest.get("reference_revision"),
            "schema": manifest.get("reference_schema"),
            "root": str(reference),
        }
    cfg["web_source_binding"] = helpers.SOURCES.write_binding(
        directory,
        cfg,
        manifest,
        prepared_contract=prepared_contract,
        profile=profile,
        base=base,
    )
    runtime_directory = directory / "reference-runtime"
    runtime_directory.mkdir()
    if helpers.__file__ is None:
        raise WorkflowError("Verified template staging helpers have no source path")
    for name in helpers.RUNTIME_FILES:
        shutil.copy2(Path(helpers.__file__).with_name(name), runtime_directory / name)
    cfg["web_source_runtime"] = {
        "schema_version": 2,
        "directory": runtime_directory.name,
        "entry": "unified-job-runtime.py",
        "sha256": _hashes(runtime_directory, registry),
    }
    native_tools: dict[str, Any] | None = None
    if isinstance(cfg.get("tools"), dict) and cfg["tools"]:
        cfg["tools"].setdefault("cell24_collapse", "collapse-fastq")
        selected_runtime = runtime
        if selected_runtime is None:
            from glycornascout.runtime import discover_runtime

            selected_runtime = discover_runtime()
        native_tools = bind_native_tools(
            cfg,
            selected_runtime,
            task_root=directory,
        )
    _write_json(native_config, cfg)
    _write_json(
        native_config.with_name("references.json"),
        {
            "reference_snapshot": cfg["reference_snapshot"],
            "reference_revision": cfg["reference_revision"],
            "reference_schema": cfg["reference_schema"],
            "references": cfg["references"],
        },
    )
    source_report = native_config.with_name("source-workflow.json")
    if source_report.is_file():
        _write_json(source_report, helpers.rebind(registry.read(source_report), original, snapshot))
    after = _hashes(snapshot, registry)
    changes = {
        name: {"before": before.get(name), "after": value}
        for name, value in after.items()
        if value != before.get(name)
    }
    manifest_sha = helpers.json_sha(manifest)
    cfg["web_provenance"] = {
        "template": binding,
        "original_payload_sha256": before,
        "task_payload_sha256": after,
        "task_changes": changes,
        "adapter_contract": {
            "engine_key": pid,
            "replicate_mode": adapter.replicate_mode,
        },
        "source_manifest_sha256": manifest_sha,
        "baseline_parameters": raw.defaults[pid],
    }
    config_path = directory / "config.yaml"
    config_path.write_text(
        yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8"
    )
    _write_json(
        directory / "task-binding.json",
        {
            "status": "task_configuration_bound_not_scientific_execution_accepted",
            "pipeline_id": pid,
            "species": species,
            "mode": "custom" if custom else "prepared",
            "reference_snapshot": cfg["reference_snapshot"],
            "reference_revision": cfg["reference_revision"],
            "reference_schema": cfg["reference_schema"],
            "source_manifest_sha256": manifest_sha,
            "template": binding,
            "config_sha256": registry.sha(config_path),
            "samples_sha256": registry.sha(samples),
            "task_changes": changes,
            "source_binding": cfg["web_source_binding"],
            "source_runtime": cfg["web_source_runtime"],
            "native_tools": native_tools,
            "production_cutover": False,
        },
    )
    return config_path


def _hashes(directory: Path, registry: Any) -> dict[str, str]:
    return {
        path.relative_to(directory).as_posix(): registry.sha(path)
        for path in directory.rglob("*")
        if path.is_file()
    }
