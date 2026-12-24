"""Bridge from GlycoRNAScout configuration to the validated native workflow runtime."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import zipfile
from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import AbstractContextManager, contextmanager
from copy import deepcopy
from dataclasses import asdict, dataclass, replace
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, cast

import yaml

from glycornascout.autobuild import AutoBuildManager, resolve_species
from glycornascout.catalog import GENERAL_PIPELINE, RT_STOP, Workflow, workflow_by_id
from glycornascout.config import (
    AnalysisConfig,
    SampleConfig,
    public_species,
    validate_custom_reference_root,
    validate_custom_reference_source,
)
from glycornascout.contract import (
    public_scoops_condition,
    validate_scoops_groups,
    workflow_contract,
)
from glycornascout.distribution import ensure_supported_platform
from glycornascout.errors import (
    ConfigurationError,
    GlycoRNAScoutError,
    MissingReferenceRolesError,
    ReferenceError,
    ResultError,
    WorkflowError,
)
from glycornascout.execution import (
    OutputDirectoryLock,
    OutputDirectoryTransaction,
    normalize_absolute_path,
    open_utf8_text,
    read_utf8_text,
    write_text_atomic,
)
from glycornascout.general_runtime import (
    REFERENCE_ROLES,
    SOURCE_ROLES,
    extract_general_bundle,
    resolve_preprocessing,
    sanitize_general_outputs,
    selection_from_root,
)
from glycornascout.logging import get_logger
from glycornascout.paths import assert_physical_paths_disjoint
from glycornascout.report import generate_result_report
from glycornascout.result_annotation_compat import (
    refresh_cell24_annotations,
    refresh_scoped_small_rna_annotations,
)
from glycornascout.result_contract import (
    PUBLIC_RESULT_DIRECTORY,
    build_artifact_inventory,
    resolve_result_receipt,
)
from glycornascout.results import ResultRepository
from glycornascout.runtime import (
    RuntimePaths,
    activated_runtime,
    discover_runtime,
    engine_key,
    native_assay,
    public_native_label,
    public_native_record,
    source_reference_bundle,
)
from glycornascout.task_plan import (
    ANALYSIS_RUN_LOCK,
    ANALYSIS_RUN_RECEIPT,
    ANALYSIS_RUN_STATE,
    EffectiveConfig,
    TaskPlan,
    analysis_contract_sha256,
    analysis_input_signatures,
    read_effective,
    save_bound_effective,
)
from glycornascout.template_adapter import (
    _source_inventory,
    _zip_inventory,
    bound_reference_source_record,
    materialize_native_template,
    record_bound_reference_source,
    verify_bound_task,
)

LOGGER = get_logger("engine")

_RUN_RECEIPT = ANALYSIS_RUN_RECEIPT
_RUN_STATE = ANALYSIS_RUN_STATE
_RUN_LOCK = ANALYSIS_RUN_LOCK
_PUBLIC_RESULTS = PUBLIC_RESULT_DIRECTORY
_PUBLISH_TEMP_PREFIX = ".glycornascout-publish-"
_REFERENCE_SOURCE_DIRECTORY = Path("analysis/reference-source")
_REFERENCE_ROOT_SNAPSHOT = _REFERENCE_SOURCE_DIRECTORY / "reference-root.zip"


@contextmanager
def _general_thread_environment(threads: int) -> Iterator[None]:
    """Expose the validated public thread count to the General native runtime."""
    previous = os.environ.get("GLYCO_GENERAL_THREADS")
    os.environ["GLYCO_GENERAL_THREADS"] = str(threads)
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("GLYCO_GENERAL_THREADS", None)
        else:
            os.environ["GLYCO_GENERAL_THREADS"] = previous


@contextmanager
def _native_group_count_compatibility(output: Path, design: Mapping[str, Any]) -> Iterator[None]:
    """Map scoped public small-RNA candidates to each group's native count keys."""
    if design.get("pipeline_id") not in {"spcgrna", "tnorna"}:
        yield
        return
    from glycoserver import result_distributions
    from glycoserver.result_groups import public_samples

    samples = public_samples(design)
    groups = {
        str(sample.get("sample_id")): str(sample.get("group_id") or "Unassigned")
        for sample in samples
    }
    if len(set(groups.values())) <= 1:
        yield
        return
    candidates = output / "analysis/result/candidates.tsv"
    if not candidates.is_file():
        yield
        return
    prefixed: dict[str, set[str]] = {}
    with candidates.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            group = str(row.get("group_id") or "")
            identity = str(row.get("rna_id") or row.get("candidate_id") or "")
            if group and identity.startswith(group + ":"):
                prefixed.setdefault(group, set()).add(identity)
    if not prefixed:
        yield
        return

    original_rows = result_distributions._rows

    def scoped_rows(path: Path) -> Iterator[dict[str, Any]]:
        path = Path(path)
        group = None
        if path.name == "counts.tsv" and path.parent.parent.name == "samples":
            group = groups.get(path.parent.name)
        for row in original_rows(path):
            feature = str(row.get("feature_id") or "")
            if group and feature and not feature.startswith(group + ":"):
                qualified = group + ":" + feature
                if qualified in prefixed.get(group, set()):
                    row = dict(row, feature_id=qualified)
            yield row

    result_distributions._rows = scoped_rows
    try:
        yield
    finally:
        result_distributions._rows = original_rows


@dataclass(frozen=True)
class AnalysisResult:
    """Result locations returned by the Python API and CLI."""

    job_directory: Path
    workflow: str
    species: str
    route: str
    candidates: Path | None
    evidence: Path | None
    annotations: Path | None
    configuration: Path
    report: Path | None = None
    motif_directory: Path | None = None
    motif_receipt: Path | None = None

    def as_dict(self) -> dict[str, str]:
        """Return string paths for logging and JSON output."""
        fields = {key: "" if value is None else str(value) for key, value in asdict(self).items()}
        fields["workflow_name"] = workflow_by_id(self.workflow).name
        return fields


def _sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _general_reference_receipt(
    *,
    species: str,
    assembly: str,
    runtime_files: Mapping[str, Path],
    source_files: Mapping[str, Path],
    reference_snapshot: str,
    reference_revision: str,
    selection_kind: str,
    reference: str | None = None,
    reference_source: str | None = None,
    source_species: str | None = None,
    provider: str | None = None,
    release: str | None = None,
    assembly_accession: str | None = None,
) -> dict[str, object]:
    roles = [
        {
            "role": role,
            "bytes": Path(runtime_files[role]).stat().st_size,
            "sha256": _sha256_path(Path(runtime_files[role])),
        }
        for role in REFERENCE_ROLES
    ]
    source_roles = [
        {
            "role": role,
            "bytes": Path(source_files[role]).stat().st_size,
            "sha256": _sha256_path(Path(source_files[role])),
        }
        for role in SOURCE_ROLES
    ]
    receipt: dict[str, object] = {
        "schema_version": 1,
        "workflow": GENERAL_PIPELINE,
        "species": species,
        "assembly": assembly,
        "reference_snapshot": reference_snapshot,
        "reference_revision": reference_revision,
        "selection_kind": selection_kind,
        "files": roles,
        "source_files": source_roles,
    }
    for key, value in {
        "reference": reference,
        "reference_source": reference_source,
        "source_species": source_species,
        "provider": provider,
        "release": release,
        "assembly_accession": assembly_accession,
    }.items():
        if value:
            receipt[key] = value
    return receipt


def _general_input_records(input_files: Mapping[str, str]) -> dict[str, dict[str, object]]:
    """Snapshot each external input FASTQ before a General task is marked bound."""
    if not input_files:
        raise WorkflowError("General task binding requires at least one input FASTQ")
    records: dict[str, dict[str, object]] = {}
    try:
        for key, value in sorted(input_files.items()):
            path = Path(value)
            if not path.is_absolute() or path.is_symlink() or not path.is_file():
                raise WorkflowError(f"General input FASTQ must be an existing absolute file: {key}")
            records[str(key)] = {
                "path": str(path),
                "bytes": path.stat().st_size,
                "sha256": _sha256_path(path),
            }
    except OSError as error:
        raise WorkflowError(
            f"Could not bind General input FASTQ: {public_native_label(str(error))}"
        ) from None
    return records


def _write_general_binding(
    output: Path,
    *,
    config: AnalysisConfig,
    validated_design: Mapping[str, Any],
    assembly: str,
    runtime_files: Mapping[str, Path],
    config_path: Path,
    input_files: Mapping[str, str],
    source_input: Mapping[str, object] | None = None,
) -> None:
    """Bind the materialized General configuration and reference before execution."""
    import hashlib

    input_rows = _general_input_records(input_files)
    reference_rows = {
        role: {
            "bytes": Path(path).stat().st_size,
            "sha256": _sha256_path(Path(path)),
        }
        for role, path in sorted(runtime_files.items())
    }
    if config.reference.mode == "custom" and source_input is None:
        raise WorkflowError("General custom binding requires a source reference receipt")
    if config.reference.mode != "custom" and source_input is not None:
        raise WorkflowError("General source reference receipt requires a custom reference")
    payload = {
        "schema_version": 1,
        "status": "task_configuration_bound_not_scientific_execution_accepted",
        "workflow": GENERAL_PIPELINE,
        "species": public_species(config.species),
        "requested_species": (
            config.species if public_species(config.species) != config.species else None
        ),
        "source_species": str(validated_design.get("species") or config.species),
        "assembly": assembly,
        "reference_mode": config.reference.mode,
        "reference": validated_design.get("reference"),
        "reference_source": validated_design.get("reference_source"),
        "reference_snapshot": validated_design.get("reference_snapshot"),
        "reference_revision": validated_design.get("reference_revision"),
        "config_sha256": hashlib.sha256(config_path.read_bytes()).hexdigest(),
        "design_sha256": hashlib.sha256(
            json.dumps(validated_design, sort_keys=True, separators=(",", ":")).encode("utf-8")
        ).hexdigest(),
        "reference_files": reference_rows,
        "input_files": input_rows,
    }
    if source_input is not None:
        payload["source_input"] = dict(source_input)
    write_text_atomic(
        output / "task-binding.json",
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        error_type=WorkflowError,
        context="General task binding receipt",
    )
    effective = read_effective(output)
    bound_effective = EffectiveConfig.model_validate(
        {
            **effective.model_dump(mode="python"),
            "status": "bound",
            "assembly": assembly,
            "comparisons": public_native_record(validated_design.get("comparison_plan", [])),
        }
    )
    save_bound_effective(output, bound_effective)


def _runtime_for(config: AnalysisConfig) -> RuntimePaths:
    explicit = config.runtime
    return discover_runtime(
        explicit.project_root if explicit else None,
        pipeline_root=explicit.pipeline_root if explicit else None,
        unified_root=explicit.unified_root if explicit else None,
        registry_directory=explicit.registry_directory if explicit else None,
        python_executable=explicit.python_executable if explicit else None,
    )


def _remove_intermediate_data(output: Path) -> bool:
    """Remove task-local bulk intermediates after their scientific outputs exist."""
    data = output / "analysis/native/data"
    if not data.is_dir():
        return False
    shutil.rmtree(data)
    return True


def _archive_reference_root(root: Path, destination: Path) -> Path:
    """Package a task-local source reference directory without following links."""
    source = Path(os.path.abspath(root.expanduser()))  # noqa: PTH100
    if source.is_symlink() or not source.is_dir():
        raise ReferenceError(f"Custom reference root must be a directory: {source}")
    manifest = source / "web-reference.json"
    if manifest.is_symlink() or not manifest.is_file():
        raise ReferenceError("Custom reference root must contain web-reference.json")
    try:
        validate_custom_reference_root(source)
    except ValueError as error:
        raise ReferenceError(str(error)) from None
    if destination.is_symlink() or (destination.exists() and not destination.is_file()):
        raise ReferenceError(f"Reference snapshot must be a regular file: {destination}")
    if destination.is_file():
        try:
            matches = _zip_inventory(destination) == _source_inventory(source)
        except (OSError, ValueError, zipfile.BadZipFile, WorkflowError) as error:
            raise ReferenceError(
                f"Could not verify the existing reference snapshot: "
                f"{public_native_label(str(error))}"
            ) from None
        if not matches:
            raise ReferenceError(
                "Existing task-local reference snapshot differs from the selected "
                "custom reference source; choose a new output directory"
            )
        return destination
    temporary = destination.with_name(f".{destination.name}.part")
    entries: list[tuple[Path, zipfile.ZipInfo]] = []
    for path in sorted(source.rglob("*")):
        if path.is_symlink():
            raise ReferenceError(f"Custom reference root contains a symlink: {path}")
        if path.is_dir():
            continue
        if not path.is_file():
            raise ReferenceError(f"Custom reference root contains a non-regular entry: {path}")
        relative = path.relative_to(source)
        if any(part in {"", ".", ".."} for part in relative.parts):
            raise ReferenceError(f"Unsafe custom reference path: {relative}")
        info = zipfile.ZipInfo(relative.as_posix(), date_time=(1980, 1, 1, 0, 0, 0))
        info.compress_type = zipfile.ZIP_STORED
        info.external_attr = 0o600 << 16
        entries.append((path, info))
    try:
        with OutputDirectoryTransaction(destination.parent, error_type=ReferenceError):
            temporary.unlink(missing_ok=True)
            try:
                with zipfile.ZipFile(
                    temporary, "w", compression=zipfile.ZIP_STORED, allowZip64=True
                ) as archive:
                    for path, info in entries:
                        with (
                            path.open("rb") as reader,
                            archive.open(info, "w", force_zip64=True) as writer,
                        ):
                            shutil.copyfileobj(reader, writer, 8 * 1024 * 1024)
                temporary.replace(destination)
            finally:
                temporary.unlink(missing_ok=True)
    except ReferenceError:
        raise
    except (OSError, UnicodeError, zipfile.BadZipFile) as error:
        message = public_native_label(str(error))
        raise ReferenceError(f"Could not archive custom reference root: {message}") from None
    return destination


def _planned_result(task: TaskPlan, configuration: Path) -> AnalysisResult:
    """Project a task plan into the public result shape without running it."""
    return AnalysisResult(
        job_directory=task.output,
        workflow=task.workflow.public_id,
        species=public_species(task.config.species),
        route=task.workflow.route,
        candidates=None,
        evidence=None,
        annotations=None,
        configuration=configuration,
    )


def _run_configured_motif(
    config: AnalysisConfig,
    result: AnalysisResult,
    runtime: RuntimePaths,
) -> tuple[Path, Path]:
    """Run the validated motif stage after site-level identification."""
    motif = config.motif
    if motif is None:
        raise ConfigurationError("motif configuration is missing")
    from glycornascout.site_evidence import prepare_site_motif_inputs
    from glycornascout.tools import MotifTool

    root = result.job_directory / "analysis/motif"
    motif_directory = root / "run"
    with tempfile.TemporaryDirectory(prefix="glycornascout-motif-preparation-") as temporary:
        staging = Path(temporary)
        preparation_directory = staging / "preparation"
        preparation = prepare_site_motif_inputs(
            result.job_directory,
            runtime=runtime,
            output_dir=preparation_directory,
            cohort=motif.cohort,
            flank=motif.flank,
            max_per_label=motif.max_per_label,
            reference_cache=motif.reference_cache,
        )
        materialized_inputs: dict[str, str] = {}
        for path in sorted(preparation_directory.rglob("*")):
            if not path.is_file():
                continue
            relative = path.relative_to(preparation_directory)
            destination = (
                relative.as_posix()
                if relative.as_posix() in {"sequences.fasta", "sites.tsv"}
                else f"inputs/{relative.as_posix()}"
            )
            materialized_inputs[destination] = read_utf8_text(
                path,
                error_type=WorkflowError,
                context=f"temporary motif preparation {relative.as_posix()}",
            )
        payload = MotifTool(
            runtime,
            materialized_inputs=materialized_inputs,
        ).run(
            workflow=preparation.workflow,
            species=preparation.species,
            sequences=preparation.sequences,
            sites=preparation.sites,
            output_dir=motif_directory,
            methods=tuple(motif.methods),
            resource_directory=motif.resource_directory,
        )
    preparation_record = preparation.as_dict()
    for key in ("sequences", "sites"):
        preparation_record[key] = str(motif_directory / Path(str(preparation_record[key])).name)
    if "summary" in preparation_record:
        preparation_record["summary"] = str(
            root / "run/inputs" / Path(str(preparation_record["summary"])).name
        )
    receipt = root / "motif-result.json"
    write_text_atomic(
        receipt,
        json.dumps(
            {
                "configuration": str(result.configuration),
                "input_preparation": preparation_record,
                "result": payload,
            },
            indent=2,
            default=str,
        )
        + "\n",
        error_type=WorkflowError,
        context="motif result receipt",
    )
    return motif_directory, receipt


def _sample_design(
    workflow: str,
    sample: SampleConfig,
    index: int,
) -> tuple[dict[str, Any], dict[str, str]]:
    role = None
    if sample.template_role is not None:
        contract = workflow_contract(workflow)
        contract.check_sample_roles([sample])
        role = contract.role(sample.template_role)
    group, condition = sample.group, sample.condition
    if condition and workflow == "SCOOPS-seq":
        condition, group = public_scoops_condition(condition, group)
    if (
        workflow in {"SPCgRNA-N-glycoRNA", "TnORNA-Tn-type-O-glycoRNA"}
        and role is not None
        and condition in {"cancerous", "paracancerous"}
        and group != condition
    ):
        group = condition if group == "default" else f"{group}-{condition}"
    r1_keys = [f"s{index}_r1_{offset + 1}" for offset in range(len(sample.fastq1_files))]
    r2_keys = [f"s{index}_r2_{offset + 1}" for offset in range(len(sample.fastq2_files))]
    paths = {
        key: str(
            normalize_absolute_path(
                path,
                error_type=WorkflowError,
                context=f"sample FASTQ {key}",
            )
        )
        for key, path in zip(r1_keys, sample.fastq1_files, strict=True)
    }
    paths.update(
        {
            key: str(
                normalize_absolute_path(
                    path,
                    error_type=WorkflowError,
                    context=f"sample FASTQ {key}",
                )
            )
            for key, path in zip(r2_keys, sample.fastq2_files, strict=True)
        }
    )
    row = {
        "sample_id": sample.sample_id,
        "run_id": sample.sample_id,
        "group_id": group,
        "condition": condition,
        "replicate_id": sample.replicate,
        "replicate_provided": sample.replicate is not None,
        "assay": native_assay(workflow) if sample.assay is not None else None,
        "library_structure": sample.library_structure or (role.library_structure if role else ""),
        "file_key": r1_keys[0],
        "read1_keys": r1_keys,
        "read2_keys": r2_keys,
        "paired_end": bool(r2_keys),
        "slot_id": index,
    }
    return row, paths


def build_design(
    config: AnalysisConfig,
    template: dict[str, Any],
    reference_source: str,
    reference: str,
    assembly: str,
    *,
    reference_snapshot: str | None,
    reference_revision: str | None,
    reference_schema: str | None = None,
    design_species: str | None = None,
    adapter_parameters: dict[str, int | float] | None = None,
    replicate_mode: str | None = None,
) -> tuple[dict[str, Any], dict[str, str]]:
    """Convert the package YAML into the exact Web/native design contract."""
    if config.workflow_id == "SCOOPS-seq":
        validate_scoops_groups(config.samples)
    samples: list[dict[str, Any]] = []
    paths: dict[str, str] = {}
    for index, sample in enumerate(config.samples, 1):
        row, files = _sample_design(config.workflow_id, sample, index)
        samples.append(row)
        paths.update(files)
    design = deepcopy(template)
    design.update(
        project_name="",
        experiment_name=config.analysis_name,
        pipeline_id=engine_key(config.workflow_id),
        species=design_species or config.species,
        reference_source=reference_source,
        reference=reference,
        assembly=assembly,
        reference_snapshot=reference_snapshot,
        reference_revision=reference_revision,
        reference_schema=reference_schema,
        sample_source=None,
        example_mode=None,
        example_start="fastq",
        samples=samples,
        comparisons=[],
        analysis_parameters=dict(config.parameters),
    )
    if adapter_parameters is not None:
        design["adapter_parameters"] = dict(adapter_parameters)
    if replicate_mode is not None:
        design["replicate_mode"] = replicate_mode
    if config.target_rna_types is not None:
        design["target_rna_types"] = list(config.target_rna_types)
    else:
        design.pop("target_rna_types", None)
    return design, paths


def _bind_fastq_names(
    design: dict[str, Any], paths: Mapping[str, str], samples: Sequence[SampleConfig]
) -> None:
    """Check named uploads through the Web contract and keep legacy manual inputs."""
    selected = {sample.sample_id: sample for sample in samples}
    named = []
    entries: dict[str, Any] = {}
    seen: dict[str, str] = {}
    contract = design.get("sample_schema") or design["pipeline_id"]
    for row in design["samples"]:
        sample_id = row["sample_id"]
        sample = selected[sample_id]
        keys = [*row["read1_keys"], *row["read2_keys"]]
        filenames = [p.name for p in [*sample.fastq1_files, *sample.fastq2_files]]
        for key, name in zip(keys, filenames, strict=True):
            if (previous := seen.get(paths[key])) is not None:
                raise ConfigurationError(f"{sample_id}: {name} is already assigned to {previous}")
            seen[paths[key]] = sample_id
        uses_contract = [name.startswith("sample=") for name in filenames]
        if not any(uses_contract):
            continue
        if not all(uses_contract):
            raise ConfigurationError(f"{sample_id}: use one FASTQ naming convention per library")
        from glycoserver.sample_schema import parse_filename

        try:
            for key, name in zip(keys, filenames, strict=True):
                _, parsed = parse_filename(name, contract)
                entries[key] = {"name": name, "parsed": parsed}
        except ValueError as error:
            raise ConfigurationError(f"{sample_id}: {error}") from error
        named.append(row)
    if named:
        from glycoserver.sample_schema import validate_file_assignments

        try:
            validate_file_assignments(named, {key: key for key in entries}, entries, contract)
        except ValueError as error:
            raise ConfigurationError(str(error)) from error


def _check_fastq_pairs_by_run(design: dict[str, Any], paths: dict[str, str]) -> None:
    """Validate each technical run separately so mate offsets cannot cross runs."""
    from glycoserver.literature_worker import check_pairs

    pairs = []
    for sample in design["samples"]:
        if not sample["read2_keys"]:
            continue
        for index, (left, right) in enumerate(
            zip(sample["read1_keys"], sample["read2_keys"], strict=True), start=1
        ):
            pairs.append(
                {
                    "sample_id": f"{sample['sample_id']} (run {index})",
                    "read1_keys": [left],
                    "read2_keys": [right],
                }
            )
    if pairs:
        try:
            check_pairs({"samples": pairs}, paths)
        except ValueError as error:
            raise ConfigurationError(str(error)) from error


def _execute_native(
    output: Path,
    design: dict[str, Any],
    config_path: Path,
    cfg: dict[str, Any],
    bound: Any,
    threads: int,
    *,
    runner: Callable[..., subprocess.CompletedProcess[Any]] | None = None,
) -> Path:
    from glycoserver import group_runtime
    from glycoserver.literature_results import convert, finish

    def run(
        command: Sequence[str],
        *,
        cwd: Path,
        log_path: Path,
        environment: Mapping[str, str],
    ) -> subprocess.CompletedProcess[Any]:
        command = list(command)
        command[command.index("--cores") + 1] = str(threads)
        environment = dict(environment)
        environment["GLYCORNASCOUT_EFFECTIVE_CONFIG"] = str(output / "effective.json")
        environment["GLYCORNASCOUT_TASK_ROOT"] = str(output)
        environment["GLYCORNASCOUT_ADAPTER_DIR"] = str(output / "native-template/main/src")
        with log_path.open("a", encoding="utf-8") as log:
            return (runner or subprocess.run)(
                command,
                cwd=cwd,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=environment,
                check=False,
            )

    if group_runtime.requires_fanout(design):

        def convert_group(
            directory: Path,
            group_design: dict[str, Any],
            native: Path,
            result: Path,
        ) -> Any:
            if bound is not None:
                return bound.convert(group_design, native=native, output=result, finalize=False)
            return convert(directory, group_design, native=native, output=result, finalize=False)

        def finish_groups(native: Path, complete_design: dict[str, Any]) -> Any:
            with _native_group_count_compatibility(output, complete_design):
                if bound is not None:
                    return bound.finish(output, native, complete_design)
                return finish(output, native, complete_design)

        return cast(
            Path,
            group_runtime.execute(
                output,
                design,
                output.name,
                None,
                converter=convert_group,
                finisher=finish_groups,
                runner=run,
                logger=lambda _directory, message: LOGGER.info(public_native_label(message)),
            ),
        )

    environment_prefix = Path(cfg["environment_prefix"])
    command = [
        str(environment_prefix / "bin/snakemake"),
        "-s",
        str(output / "native-template/main/Snakefile"),
        "--configfile",
        str(config_path),
        "--cores",
        str(threads),
        "--resources",
        "mem_mb=128000",
        "--rerun-incomplete",
        "--quiet",
        "progress",
    ]
    environment = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    environment["PATH"] = str(environment_prefix / "bin") + os.pathsep + environment.get("PATH", "")
    log_path = output / "workflow.log"
    process = run(command, cwd=output, log_path=log_path, environment=environment)
    if process.returncode:
        raise WorkflowError(
            f"Native workflow exited with {process.returncode}; "
            "inspect workflow.log in the task output directory"
        )
    return cast(Path, bound.convert(design) if bound is not None else convert(output, design))


def _publish_result_sections(output: Path, design: dict[str, Any], cfg: dict[str, Any]) -> None:
    from glycoserver.result_alignment import save as save_alignment
    from glycoserver.screening_overview import publish as publish_screening

    if public_native_label(design["pipeline_id"]) == RT_STOP:
        from glycoserver.cell21_statistics import publish

        publish(output, design, rscript=Path(cfg["environment_prefix"]) / "bin/Rscript")
    try:
        save_alignment(output, design)
    except (OSError, ValueError, TypeError) as error:
        LOGGER.warning("Alignment summary unavailable: %s", public_native_label(str(error)))
    try:
        publish_screening(output, design)
    except (OSError, ValueError, TypeError, KeyError, sqlite3.Error) as error:
        LOGGER.warning("Screening overview unavailable: %s", public_native_label(str(error)))


def _stage_public_results(
    output: Path,
    repository: ResultRepository,
    staging: Path,
) -> tuple[Path, dict[str, dict[str, Any]], dict[str, Any]]:
    """Stage all required public exports before the run can be committed."""
    for name in ("candidates.tsv", "evidence.tsv"):
        source = output / "analysis/result" / name
        if not source.is_file() or not source.stat().st_size:
            raise WorkflowError(f"Required result is missing or empty: {source}")
    staging.mkdir()
    native_candidates = output / "analysis/result/candidates.tsv"
    candidates = repository.export_table("candidates", staging / "candidates.tsv")
    aliases = _candidate_alias_map(native_candidates, candidates)
    evidence = repository.export_table("evidence", staging / "evidence.tsv")
    annotations = repository.export_artifact(
        "annotations",
        staging / "candidate-annotations.json",
        candidate_aliases=aliases,
    )
    sections_reader = getattr(repository, "sections", None)
    distribution_reader = getattr(repository, "distribution", None)
    sections = (
        sections_reader()
        if callable(sections_reader)
        else {"sections_status": "unavailable", "reason": "reader unavailable"}
    )
    distribution = (
        distribution_reader()
        if callable(distribution_reader)
        else {"aligned_read_status": "unavailable", "aligned_read_categories": []}
    )
    derived: dict[str, Path] = {
        "sections": write_text_atomic(
            staging / "result-sections.json",
            json.dumps(sections, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
            error_type=WorkflowError,
            context="sealed result sections",
            overwrite=False,
        ),
        "distribution": write_text_atomic(
            staging / "rna-distribution.json",
            json.dumps(distribution, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
            error_type=WorkflowError,
            context="sealed RNA distribution",
            overwrite=False,
        ),
    }
    runtime = getattr(repository, "runtime", None)
    samples = None
    alignment_table = None
    if runtime is not None:
        with activated_runtime(runtime):
            from glycoserver.result_alignment import alignment_tsv
            from glycoserver.result_alignment import payload as alignment_payload
            from glycoserver.result_sections import samples_tsv

            design_reader = getattr(repository, "_native_design", None)
            if not callable(design_reader):
                raise WorkflowError("The result repository cannot expose its native design")
            design = design_reader()
            samples = samples_tsv({"design": design}, output)
            alignment = alignment_payload(output, design)
            alignment_table = alignment_tsv(alignment) if alignment is not None else None
    if samples is not None:
        derived["samples"] = write_text_atomic(
            staging / "samples.tsv",
            samples,
            error_type=WorkflowError,
            context="sealed public samples table",
            overwrite=False,
        )
    if alignment_table is not None:
        derived["alignment"] = write_text_atomic(
            staging / "alignment.tsv",
            alignment_table,
            error_type=WorkflowError,
            context="sealed public alignment table",
            overwrite=False,
        )
    for path in (candidates, evidence, annotations, *derived.values()):
        if not path.is_file() or not path.stat().st_size:
            raise WorkflowError(f"Required public result is missing or empty: {path.name}")
    try:
        artifacts, candidate_contract = build_artifact_inventory(
            staging,
            output / _PUBLIC_RESULTS,
            derived_kinds=derived,
        )
    except ResultError as error:
        raise WorkflowError(
            f"Could not validate staged public results: {public_native_label(str(error))}"
        ) from None
    return staging, artifacts, candidate_contract


def _read_candidate_rows(path: Path) -> list[dict[str, str]]:
    try:
        with open_utf8_text(
            path,
            error_type=WorkflowError,
            context="candidate table",
            newline="",
        ) as stream:
            return list(csv.DictReader(stream, delimiter="\t"))
    except (OSError, UnicodeError, csv.Error) as error:
        raise WorkflowError(
            f"Could not read candidate table: {public_native_label(str(error))}"
        ) from None


def _candidate_alias_map(native_path: Path, public_path: Path) -> dict[str, str]:
    """Bind native join keys to the exact public IDs emitted in candidates.tsv."""
    native_rows = _read_candidate_rows(native_path)
    public_rows = _read_candidate_rows(public_path)
    native_keys = list(
        dict.fromkeys(row.get("candidate_id") or row.get("rna_id") or "" for row in native_rows)
    )
    if "" in native_keys:
        raise WorkflowError("Candidate table contains a row without a candidate identifier")
    public_ids = list(
        dict.fromkeys(row.get("candidate_id") or row.get("rna_id") or "" for row in public_rows)
    )
    if "" in public_ids:
        raise WorkflowError("Public candidate table contains a row without a candidate identifier")
    if len(native_keys) != len(public_ids):
        raise WorkflowError(
            "Public candidate projection changed the number of candidate identities"
        )
    aliases: dict[str, str] = {}
    for native_key, public_id in zip(native_keys, public_ids, strict=True):
        aliases[native_key] = public_id
    for row in native_rows:
        native_key = row.get("candidate_id") or row.get("rna_id") or ""
        public_id = aliases[native_key]
        rna_id = row.get("rna_id") or ""
        if rna_id:
            aliases.setdefault(rna_id, public_id)
    return aliases


def _utc_timestamp() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


def _read_existing_run_receipt(output: Path) -> dict[str, Any] | None:
    """Return a committed receipt, reject partial contracts, and protect old successes."""
    receipt = output / _RUN_RECEIPT
    if receipt.is_symlink():
        raise WorkflowError(f"Run receipt must not be a symlink: {receipt}")
    if not receipt.exists():
        return None
    if not receipt.is_file():
        raise WorkflowError(f"Run receipt must be a regular file: {receipt}")
    try:
        resolve_result_receipt(output)
        payload = json.loads(
            read_utf8_text(
                receipt,
                error_type=WorkflowError,
                context="existing analysis run receipt",
            )
        )
    except ResultError as error:
        raise WorkflowError(
            "Existing analysis run receipt is not a valid committed result: "
            f"{public_native_label(str(error))}"
        ) from None
    except json.JSONDecodeError as error:
        raise WorkflowError(f"Existing analysis run receipt is not valid JSON: {error}") from None
    if not isinstance(payload, dict):
        raise WorkflowError("Existing analysis run receipt must contain a JSON object")
    status = payload.get("status")
    if status not in {None, "committed"}:
        raise WorkflowError(
            f"Existing analysis run receipt is not committed: status={status!r}; "
            "move the incomplete output aside before retrying"
        )
    if status is None:
        LOGGER.warning(
            "Treating legacy %s without a status field as a committed result",
            receipt,
        )
    return cast(dict[str, Any], payload)


def _remove_generated_path(path: Path) -> None:
    if path.is_symlink():
        raise WorkflowError(f"Refusing to replace a symlinked generated path: {path}")
    if not path.exists():
        return
    try:
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()
    except OSError as error:
        raise WorkflowError(
            f"Could not clean an incomplete generated path {path}: "
            f"{public_native_label(str(error))}"
        ) from None


def _prepare_execution_lifecycle(output: Path) -> None:
    """Protect committed jobs and remove only known artifacts from an uncommitted retry."""
    if _read_existing_run_receipt(output) is not None:
        raise WorkflowError(
            "Output directory already contains a committed GlycoRNAScout result; "
            "choose a new output directory"
        )
    for path in (
        output / _PUBLIC_RESULTS,
        output / "analysis/motif",
        output / "report.html",
    ):
        _remove_generated_path(path)
    analysis_root = output / "analysis"
    if analysis_root.is_dir():
        try:
            temporary_paths = sorted(analysis_root.glob(f"{_PUBLISH_TEMP_PREFIX}*"))
        except OSError as error:
            raise WorkflowError(
                f"Could not inspect incomplete publication directories: "
                f"{public_native_label(str(error))}"
            ) from None
        for path in temporary_paths:
            _remove_generated_path(path)
    effective = read_effective(output)
    effective_status = effective.status
    if effective_status == "bound" and effective.workflow == GENERAL_PIPELINE:
        # General recomputes its native products from the bound inputs; retaining
        # partial analysis files from an interrupted attempt would let stale
        # products survive a retry.
        _remove_generated_path(output / "analysis")
    if effective_status != "bound":
        for path in (
            output / "config.yaml",
            output / "custom-reference",
            output / "native-samples.tsv",
            output / "native-template",
            output / "reference-build.json",
            output / "reference-source-binding.json",
            output / "reference-runtime",
            output / "task-binding.json",
            output / "workflow.log",
            output / ".effective.json.part",
        ):
            _remove_generated_path(path)
        for path in output.glob(".config.json.*.part"):
            _remove_generated_path(path)
        if analysis_root.is_dir():
            for child in sorted(analysis_root.iterdir()):
                if child.name == "native" and child.is_dir() and not child.is_symlink():
                    for nested in sorted(child.iterdir()):
                        if nested.name != "reference-root.zip":
                            _remove_generated_path(nested)
                elif (
                    child.name == _REFERENCE_SOURCE_DIRECTORY.name
                    and child.is_dir()
                    and not child.is_symlink()
                ):
                    for nested in sorted(child.iterdir()):
                        if nested.name != _REFERENCE_ROOT_SNAPSHOT.name:
                            _remove_generated_path(nested)
                else:
                    _remove_generated_path(child)


def _write_run_state(
    output: Path,
    *,
    status: str,
    workflow: str,
    config: AnalysisConfig | None = None,
    error: BaseException | None = None,
) -> None:
    contract_sha256 = None
    inputs = None
    if config is not None:
        task = TaskPlan.from_config(config)
        contract_sha256 = analysis_contract_sha256(
            task.config.model_dump(mode="json"),
            task.effective.model_dump(mode="json"),
        )
        inputs = analysis_input_signatures(config)
    payload: dict[str, Any] = {
        "schema_version": 2,
        "status": status,
        "recoverable": status in {"failed", "staging"},
        "workflow": workflow,
        "updated_at": _utc_timestamp(),
    }
    if contract_sha256 is not None:
        payload["contract_sha256"] = contract_sha256
    if inputs is not None:
        payload["inputs"] = inputs
    if error is not None:
        payload["error_type"] = type(error).__name__
        payload["message"] = public_native_label(str(error))
    write_text_atomic(
        output / _RUN_STATE,
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        error_type=WorkflowError,
        context="analysis lifecycle state",
    )


def _publish_public_results(
    output: Path,
    staged: Path,
    receipt_payload: dict[str, Any],
) -> Path:
    """Publish public files and the final receipt, rolling back if commit fails."""
    public_dir = output / _PUBLIC_RESULTS
    public_visible = False
    try:
        staged.rename(public_dir)
        public_visible = True
        write_text_atomic(
            output / _RUN_RECEIPT,
            json.dumps(receipt_payload, indent=2) + "\n",
            error_type=WorkflowError,
            context="analysis run receipt",
        )
        return public_dir
    except WorkflowError:
        if public_visible:
            _remove_generated_path(public_dir)
        raise
    except (OSError, UnicodeError, RuntimeError, ValueError) as error:
        if public_visible:
            _remove_generated_path(public_dir)
        raise WorkflowError(
            f"Could not commit public results: {public_native_label(str(error))}"
        ) from None


def _task_relative_path(output: Path, path: Path | None) -> str | None:
    """Serialize a receipt path relative to the movable task directory."""
    if path is None:
        return None
    try:
        return path.relative_to(output).as_posix()
    except ValueError:
        raise WorkflowError(f"Receipt path is outside the task directory: {path}") from None


def _uploaded_reference_profile(
    path: Path,
    workflow: str,
    species: str,
    source_species: str,
    assembly: str | None,
    *,
    inspect_native: Callable[[Path], Any],
) -> tuple[str, str | None]:
    """Match a source ZIP to the task before copying or compiling reference data."""
    design = {"pipeline_id": workflow, "species": species}
    input_schema = None
    try:
        with zipfile.ZipFile(path) as archive:
            info = next(
                (item for item in archive.infolist() if item.filename == "web-reference.json"), None
            )
            manifest = None
            if info is not None:
                if info.file_size > 65_536:
                    raise ValueError("Reference bundle manifest exceeds 64 KiB")
                manifest = json.loads(archive.read(info))
                if not isinstance(manifest, dict):
                    raise ValueError("Reference bundle manifest must be a JSON object")
        if manifest is not None:
            from glycoserver.reference_uploads import inspect_bundle

            profile = (
                inspect_native(path)
                if manifest.get("contract_version") == 3
                else inspect_bundle(path)
            )
        else:
            from glycoserver import raw_references, source_zip
            from glycoserver.reference_uploads import inspect_bundle

            if raw_references.peek(path, design):
                profile = inspect_bundle(
                    path,
                    raw_references.manifest_for(workflow, species),
                )
            else:
                profile = source_zip.inspect(path, design)
                input_schema = source_zip.SCHEMA
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
        raise ReferenceError(f"Cannot read the selected reference ZIP: {error}") from error

    for key, expected in (("pipeline_id", design["pipeline_id"]),):
        if profile[key] != expected:
            actual = (
                public_native_label(str(profile[key])) if key == "pipeline_id" else profile[key]
            )
            wanted = public_native_label(str(expected)) if key == "pipeline_id" else expected
            raise ReferenceError(f"Reference ZIP {key} is {actual!r}; expected {wanted!r}")
    accepted_species = {
        resolve_species(species).canonical,
        resolve_species(source_species).canonical,
    }
    if profile["species"] not in accepted_species:
        raise ReferenceError(
            f"Reference ZIP species is {profile['species']!r}; expected one of "
            f"{sorted(accepted_species)!r}"
        )
    actual_source = profile.get("source_species")
    if actual_source and (
        not isinstance(actual_source, str)
        or resolve_species(actual_source).canonical != resolve_species(source_species).canonical
    ):
        raise ReferenceError(
            f"Reference ZIP source species is {actual_source!r}; expected {source_species!r}"
        )
    actual_assembly = str(profile["assembly"])
    if assembly is not None and actual_assembly != assembly:
        raise ReferenceError(
            f"Reference ZIP assembly is {actual_assembly!r}; expected {assembly!r}"
        )
    return actual_assembly, input_schema


class WebserverEngine:
    """Execute a package analysis with the frozen Web registry and native templates."""

    def __init__(
        self,
        runtime: RuntimePaths | None = None,
        *,
        runtime_context: Callable[[RuntimePaths], AbstractContextManager[RuntimePaths]]
        | None = None,
        runner: Callable[..., subprocess.CompletedProcess[Any]] | None = None,
    ) -> None:
        self._runtime = runtime
        self._runtime_context = runtime_context
        self._runner = runner

    def plan(self, config: AnalysisConfig) -> TaskPlan:
        """Resolve and validate one task without writing files or probing the runtime."""
        return TaskPlan.from_config(config)

    def render_config(self, task: TaskPlan) -> AnalysisResult:
        """Materialize only config.json and effective.json for a planned task."""
        configuration = task.materialize()
        return _planned_result(task, configuration)

    def execute(self, task: TaskPlan, *, configuration: Path | None = None) -> AnalysisResult:
        """Enter the side-effect phase for an already rendered executable task."""
        config, workflow, output = task.config, task.workflow, task.output
        selected_configuration = configuration or output / "config.json"
        if not config.execute:
            return _planned_result(task, selected_configuration)
        if not selected_configuration.is_file() or not (output / "effective.json").is_file():
            raise WorkflowError(
                "Execute requires a rendered task plan. Call render_config before execute."
            )
        if config.reference.mode == "custom" and config.reference.root is not None:
            assert_physical_paths_disjoint(config.reference.root, output)
        with OutputDirectoryLock(
            output / _RUN_LOCK,
            error_type=WorkflowError,
            context="analysis output directory",
        ):
            if _read_existing_run_receipt(output) is not None:
                raise WorkflowError(
                    "Output directory already contains a committed GlycoRNAScout result; "
                    "choose a new output directory"
                )
            # A bound rerun must be checked before reference archiving or template staging
            # can replace a damaged task file with a freshly generated copy.
            verify_bound_task(output)
            _prepare_execution_lifecycle(output)
            _write_run_state(
                output,
                status="staging",
                workflow=config.workflow_id,
                config=config,
            )
            try:
                return self._execute_locked(
                    config,
                    workflow,
                    output,
                )
            except GlycoRNAScoutError as error:
                try:
                    _write_run_state(
                        output,
                        status="failed",
                        workflow=config.workflow_id,
                        config=config,
                        error=error,
                    )
                except WorkflowError as state_error:
                    LOGGER.error(
                        "Could not persist failed run state: %s",
                        public_native_label(str(state_error)),
                    )
                message = public_native_label(str(error))
                if message == str(error) and error.__cause__ is None:
                    raise
                raise type(error)(message) from None
            except (OSError, ValueError, KeyError, RuntimeError) as error:
                try:
                    _write_run_state(
                        output,
                        status="failed",
                        workflow=config.workflow_id,
                        config=config,
                        error=error,
                    )
                except WorkflowError as state_error:
                    LOGGER.error(
                        "Could not persist failed run state: %s",
                        public_native_label(str(state_error)),
                    )
                message = public_native_label(str(error))
                raise WorkflowError(f"{workflow.display_name}: {message}") from None

    def _execute_locked(
        self,
        config: AnalysisConfig,
        workflow: Workflow,
        output: Path,
    ) -> AnalysisResult:
        """Execute while the caller holds the output-directory lifecycle lock."""
        try:
            validate_custom_reference_source(config.reference)
        except ValueError as error:
            raise ConfigurationError(str(error)) from None
        runtime = self._runtime or _runtime_for(config)
        if config.reference.mode == "prepared" and getattr(runtime, "source", None) == "bundled":
            raise ConfigurationError(
                "Prepared references point to references already staged by the Web "
                "application and are not shipped in the wheel. Use reference.mode: "
                "auto-build, or select an existing source-only reference with custom "
                "root/bundle."
            )

        reference_bundle = config.reference.bundle
        if config.reference.mode == "custom" and config.reference.root is not None:
            assert_physical_paths_disjoint(config.reference.root, output)
            reference_bundle = _archive_reference_root(
                config.reference.root,
                output / _REFERENCE_ROOT_SNAPSHOT,
            )
        source_species = resolve_species(config.species).canonical
        if config.reference.mode == "auto-build":
            options = config.reference.auto_build
            if options is None:
                raise ConfigurationError("auto-build options are missing")
            manager = AutoBuildManager(runtime)
            plan = manager.plan(
                config.workflow,
                config.species,
                options.output_dir,
                spec_file=options.spec_file,
                allow_network=options.allow_network,
            )
            if not plan.executable:
                template_path = (
                    Path(options.spec_file)
                    if options.spec_file is not None
                    else Path(options.output_dir) / "auto-build.yml"
                )
                template_written = False
                if options.spec_file is None and not template_path.exists():
                    manager.write_spec(plan, template_path)
                    template_written = True
                missing_roles = [
                    item.role.removeprefix("source__")
                    for item in plan.sources
                    if item.source_id in set(plan.manual_required) or not item.resolvable
                ]
                missing = ", ".join(dict.fromkeys(missing_roles)) or ", ".join(plan.manual_required)
                assembly = config.reference.assembly or plan.assembly or "not yet resolved"
                action = (
                    f"An editable source template was written to {template_path}"
                    if template_written
                    else f"Complete the explicit source specification at {template_path}"
                )
                reason = str(plan.source_metadata.get("manual_reason") or "").strip()
                raise MissingReferenceRolesError(
                    f"{workflow.display_name} auto-build for {config.species!r} "
                    f"(assembly: {assembly}) needs official files for roles: {missing}. "
                    + (f"Provider detail: {reason} " if reason else "")
                    + f"{action}; supply standard role files or supported URLs, then rerun "
                    "with reference.auto_build.spec_file (CLI: --spec)."
                )
            if config.reference.assembly is not None and config.reference.assembly != plan.assembly:
                raise ReferenceError(
                    f"Auto-build assembly is {plan.assembly!r}; "
                    f"expected {config.reference.assembly!r}"
                )
            if not options.execute:
                raise ConfigurationError(
                    "Auto-build execution is disabled. Use execute: false for a pure plan "
                    "or enable both execution switches"
                )
            source_species = plan.species.canonical
            reference_bundle = manager.build(
                plan,
                overwrite=options.overwrite,
                allow_network=options.allow_network,
            )

        try:
            with (self._runtime_context or activated_runtime)(runtime):
                return self._run_in_runtime(
                    config, workflow, output, reference_bundle, source_species, runtime=runtime
                )
        except GlycoRNAScoutError:
            raise
        except (OSError, ValueError, KeyError, RuntimeError) as error:
            message = public_native_label(str(error))
            raise WorkflowError(f"{workflow.display_name}: {message}") from None

    def run(self, config: AnalysisConfig) -> AnalysisResult:
        """Plan, render and optionally execute one full FASTQ analysis."""
        if config.execute:
            ensure_supported_platform()
        task = self.plan(config)
        planned = self.render_config(task)
        if not task.config.execute:
            return planned
        return self.execute(task, configuration=planned.configuration)

    def _run_in_runtime(
        self,
        config: AnalysisConfig,
        workflow: Workflow,
        output: Path,
        reference_bundle: Path | None,
        source_species: str,
        *,
        runtime: RuntimePaths,
    ) -> AnalysisResult:
        if workflow.public_id == GENERAL_PIPELINE:
            return self._run_general_in_runtime(
                config,
                workflow,
                output,
                reference_bundle,
                source_species,
                runtime=runtime,
            )
        try:
            from flask import Flask
            from glycoserver.fastq_validation import inspect_fastq
            from glycoserver.literature_worker import prepare_rpal_cpup
            from glycoserver.public_results import redact_text
            from glycoserver.reference_builders import build_reference
            from glycoserver.reference_uploads import stage_bundle
            from glycoserver.result_groups import evidence_groups
            from glycoserver.task_reference_sources import consumer
            from glycoserver.workflow_selection import current_entry, validate
        except ImportError as error:
            raise WorkflowError(f"Could not import native runtime: {error}") from error

        app = Flask("glycornascout-native-runtime")
        app.config.update(
            UNIFIED_ROOT=str(runtime.unified_root),
            UNIFIED_REGISTRY=str(runtime.registry_directory or ""),
        )
        with app.app_context():
            entry = current_entry()
            if entry is None:
                raise WorkflowError("No active unified workflow registry is configured")
            contract = workflow_contract(config.workflow_id)
            native_key = engine_key(workflow.public_id)
            registered = config.species in contract.species
            if config.reference.mode == "prepared" and not registered:
                raise ConfigurationError(
                    f"Prepared reference mode does not support species {config.species!r}; "
                    "use a custom or auto-build reference"
                )
            template_species = config.species if config.reference.mode == "prepared" else "custom"
            design_species = config.species if registered else "custom"
            template = entry.template(
                native_key,
                template_species,
                example=False,
                include_downloads=False,
            )
            reference_root_snapshot = (
                reference_bundle if config.reference.root is not None else None
            )
            reference_input_schema = None
            reference_schema = None
            if config.reference.mode == "prepared":
                reference_source = "literature"
                reference = f"{native_key}:{config.species}"
                assembly = str(template["assembly"])
                if config.reference.assembly is not None and config.reference.assembly != assembly:
                    raise ReferenceError(
                        f"Prepared reference assembly is {assembly!r}; "
                        f"expected {config.reference.assembly!r}"
                    )
                snapshot = template.get("reference_snapshot")
                revision = template.get("reference_revision")
                reference_schema = template.get("reference_schema")
            else:
                if reference_bundle is None:
                    raise ConfigurationError("custom references require a source-only ZIP bundle")
                reference_source = "custom"
                reference = "custom"
                try:
                    reference_bundle = source_reference_bundle(
                        reference_bundle.expanduser().resolve(),
                        workflow.public_id,
                    )
                except (OSError, zipfile.BadZipFile, ValueError) as error:
                    message = public_native_label(str(error))
                    raise ReferenceError(
                        f"Cannot read the selected reference ZIP: {message}"
                    ) from None
                assembly, reference_input_schema = _uploaded_reference_profile(
                    reference_bundle.expanduser().resolve(),
                    native_key,
                    design_species,
                    source_species,
                    config.reference.assembly,
                    inspect_native=entry.inspect_bundle,
                )
                snapshot = None
                revision = None
                reference_schema = None
            effective = read_effective(output)
            execution_config = config.model_copy(
                update={
                    "parameters": effective.parameters,
                    "target_rna_types": effective.target_rna_types,
                }
            )
            design, paths = build_design(
                execution_config,
                template,
                reference_source,
                reference,
                assembly,
                reference_snapshot=snapshot,
                reference_revision=revision,
                reference_schema=reference_schema,
                design_species=design_species,
                adapter_parameters=effective.adapter_parameters,
                replicate_mode=effective.replicate_mode,
            )
            if reference_bundle is not None:
                paths["reference_bundle"] = str(reference_bundle.expanduser().resolve())
            if reference_input_schema is not None:
                design["reference_input_schema"] = reference_input_schema
            requested_name = config.analysis_name.strip()
            if not requested_name.strip():
                design["experiment_name"] = output.name
            validated_design = validate(design)
            type_subset = False
            if effective.target_rna_types is not None:
                from glycoserver import rna_types

                try:
                    rna_types.validate(validated_design)
                    type_subset = rna_types.subset(validated_design)
                except ValueError as error:
                    choices = rna_types.supported(native_key, config.species)
                    raise ConfigurationError(
                        f"{public_native_label(str(error))}. "
                        f"Supported RNA types: {', '.join(choices)}"
                    ) from error
            _bind_fastq_names(validated_design, paths, config.samples)
            public_design = deepcopy(validated_design)
            public_design.update(project_name="", experiment_name=requested_name)
            public_design["analysis_parameters"] = {
                key: value
                for key, value in public_design["analysis_parameters"].items()
                if key in contract.parameters
            }

            fast_paths = {key: value for key, value in paths.items() if key != "reference_bundle"}
            if config.validate_fastq:
                for key, value in fast_paths.items():
                    LOGGER.info("Validating FASTQ %s", key)
                    inspect_fastq(value, full=True)
                _check_fastq_pairs_by_run(validated_design, fast_paths)
            public_configuration = output / "config.json"
            config_path = materialize_native_template(
                output,
                validated_design,
                paths,
                type_subset=type_subset,
                saved_design=public_design,
                runtime=runtime,
            )
            cfg = yaml.safe_load(
                read_utf8_text(
                    config_path,
                    error_type=WorkflowError,
                    context="materialized native configuration",
                )
            )
            if native_key == "rpal":
                prepare_rpal_cpup(output, cfg)
            bound = consumer(output, cfg)
            reference_build = None
            if reference_source == "custom":
                reference, report = (
                    bound.stage_upload(validated_design)
                    if bound is not None
                    else stage_bundle(output, validated_design, cfg["files"]["reference_bundle"])
                )
                reference_build = build_reference(
                    reference,
                    report["manifest"],
                    cfg,
                    config.threads,
                )
                if config.reference.root is not None:
                    record_bound_reference_source(
                        output,
                        config.reference.root,
                        kind="root",
                        snapshot=reference_root_snapshot,
                    )
                elif config.reference.bundle is not None:
                    record_bound_reference_source(
                        output,
                        config.reference.bundle,
                        kind="bundle",
                    )
                write_text_atomic(
                    output / "reference-build.json",
                    json.dumps(public_native_record(reference_build), indent=2, sort_keys=True)
                    + "\n",
                    error_type=WorkflowError,
                    context="reference build receipt",
                )
            elif bound is not None:
                bound.sources(public_design)
            bound_effective = EffectiveConfig.model_validate(
                {
                    **effective.model_dump(mode="python"),
                    "status": "bound",
                    "assembly": assembly,
                    "comparisons": public_native_record(public_design.get("comparison_plan", [])),
                }
            )
            save_bound_effective(output, bound_effective)
            if self._runner is None:
                _execute_native(output, public_design, config_path, cfg, bound, config.threads)
            else:
                _execute_native(
                    output,
                    public_design,
                    config_path,
                    cfg,
                    bound,
                    config.threads,
                    runner=self._runner,
                )
            refresh_cell24_annotations(output, public_design, bound)
            refresh_scoped_small_rna_annotations(output, public_design, bound)
            _publish_result_sections(output, public_design, cfg)
            repository = ResultRepository(
                output,
                runtime=runtime,
                allow_internal_staging=True,
            )
            public_dir = output / _PUBLIC_RESULTS
            analysis_root = output / "analysis"
            with tempfile.TemporaryDirectory(
                prefix=_PUBLISH_TEMP_PREFIX,
                dir=analysis_root,
            ) as temporary:
                staged_public, artifacts, candidate_contract = _stage_public_results(
                    output,
                    repository,
                    Path(temporary) / "public",
                )
                report_path = (
                    generate_result_report(
                        output,
                        workflow_id=config.workflow_id,
                        species=public_species(config.species),
                        sections=repository.sections(),
                        distribution=repository.distribution(),
                        project_evidence=evidence_groups(public_design).project_many,
                        public_text=lambda text, aliases: public_native_label(
                            redact_text(text, aliases)
                        ),
                    )
                    if config.generate_report
                    else None
                )
                analysis_result = AnalysisResult(
                    job_directory=output,
                    workflow=config.workflow_id,
                    species=public_species(config.species),
                    route=workflow.route,
                    candidates=public_dir / "candidates.tsv",
                    evidence=public_dir / "evidence.tsv",
                    annotations=public_dir / "candidate-annotations.json",
                    configuration=public_configuration,
                    report=report_path,
                )
                motif_directory = None
                motif_receipt = None
                if config.motif is not None:
                    motif_directory, motif_receipt = _run_configured_motif(
                        config,
                        analysis_result,
                        runtime,
                    )
                    analysis_result = replace(
                        analysis_result,
                        motif_directory=motif_directory,
                        motif_receipt=motif_receipt,
                    )
                intermediates_removed = (
                    False if config.keep_intermediates else _remove_intermediate_data(output)
                )
                payload = {
                    "schema_version": 3,
                    "status": "committed",
                    "workflow": config.workflow_id,
                    "species": public_species(config.species),
                    "requested_species": (
                        config.species if public_species(config.species) != config.species else None
                    ),
                    "route": workflow.route,
                    "engine": "GlycoRNA_webserver unified registry",
                    "python": sys.version,
                    "runtime": runtime.metadata(),
                    "path_schema": "task-relative-v1",
                    "configuration": _task_relative_path(output, public_configuration),
                    "effective_configuration": _task_relative_path(
                        output, output / "effective.json"
                    ),
                    "public_directory": _task_relative_path(output, public_dir),
                    "candidates": _task_relative_path(output, analysis_result.candidates),
                    "evidence": _task_relative_path(output, analysis_result.evidence),
                    "annotations": _task_relative_path(output, analysis_result.annotations),
                    "report": _task_relative_path(output, report_path),
                    "motif_directory": _task_relative_path(output, motif_directory),
                    "motif_receipt": _task_relative_path(output, motif_receipt),
                    "reference_build": public_native_record(reference_build),
                    "artifacts": artifacts,
                    "candidate_contract": candidate_contract,
                    "keep_intermediates": config.keep_intermediates,
                    "intermediates_removed": intermediates_removed,
                }
                _publish_public_results(output, staged_public, payload)
            try:
                _write_run_state(
                    output,
                    status="committed",
                    workflow=config.workflow_id,
                    config=config,
                )
            except WorkflowError as error:
                LOGGER.warning(
                    "Result committed but lifecycle state could not be updated: %s",
                    public_native_label(str(error)),
                )
            return analysis_result

    def _run_general_in_runtime(
        self,
        config: AnalysisConfig,
        workflow: Workflow,
        output: Path,
        reference_bundle: Path | None,
        source_species: str,
        *,
        runtime: RuntimePaths,
    ) -> AnalysisResult:
        """Execute the General Pipeline through the package-owned public contract."""
        try:
            from glycoserver import general_pipeline, general_reference, reference_integrity
            from glycoserver.fastq_validation import inspect_fastq
            from glycoserver.literature_worker import check_pairs
            from glycoserver.public_results import redact_text
            from glycoserver.result_groups import evidence_groups
        except ImportError as error:
            raise WorkflowError(f"Could not import the General runtime: {error}") from None

        species = source_species
        paired = config.read_layout == "paired_end"
        preprocessing_value = (
            config.preprocessing.payload() if config.preprocessing is not None else None
        )
        if config.preprocessing_preset is None:
            raise ConfigurationError("General Pipeline preprocessing preset is missing")
        preprocessing = resolve_preprocessing(
            preprocessing_value,
            preset=config.preprocessing_preset,
            paired=paired,
        )
        samples: list[dict[str, Any]] = []
        files: dict[str, str] = {}
        for index, sample in enumerate(config.samples, 1):
            r1_key = f"s{index}_r1_1"
            r2_keys = [f"s{index}_r2_1"] if sample.fastq2_files else []
            samples.append(
                {
                    "sample_id": sample.sample_id,
                    "run_id": sample.sample_id,
                    "group_id": sample.group,
                    "condition": (sample.condition or "").casefold(),
                    "replicate_id": sample.replicate or sample.sample_id,
                    "replicate_provided": sample.replicate is not None,
                    "file_key": r1_key,
                    "read1_keys": [r1_key],
                    "read2_keys": r2_keys,
                    "paired_end": bool(r2_keys),
                    "slot_id": index,
                }
            )
            files[r1_key] = str(
                normalize_absolute_path(
                    sample.fastq1_files[0],
                    error_type=WorkflowError,
                    context=f"sample FASTQ {r1_key}",
                )
            )
            if r2_keys:
                files[r2_keys[0]] = str(
                    normalize_absolute_path(
                        sample.fastq2_files[0],
                        error_type=WorkflowError,
                        context=f"sample FASTQ {r2_keys[0]}",
                    )
                )

        runtime_files: dict[str, Path]
        source_files: dict[str, Path]
        selection: Any
        assembly: str
        if config.reference.mode == "prepared":
            selection = general_reference.resolve(species, audit=False)
            runtime_files = {role: Path(value) for role, value in selection.files.items()}
            source_files = {role: Path(value) for role, value in selection.source_files.items()}
            assembly = str(selection.assembly)
            if config.reference.assembly is not None and config.reference.assembly != assembly:
                raise ReferenceError(
                    f"Prepared General reference assembly is {assembly!r}; "
                    f"expected {config.reference.assembly!r}"
                )
        else:
            if reference_bundle is None:
                raise ReferenceError("General custom analysis requires a reference ZIP")
            extracted = extract_general_bundle(
                reference_bundle,
                output / "analysis/native/general-reference",
            )
            validated_reference = selection_from_root(
                extracted,
                species=species,
                assembly=config.reference.assembly,
            )
            runtime_files = validated_reference.files
            source_files = validated_reference.source_files
            assembly = validated_reference.assembly
            pinned = {
                str(path): _sha256_path(path)
                for path in [extracted / "web-reference.json", *source_files.values()]
            }
            selection = general_reference.GeneralReferenceSelection(
                species=species,
                files=dict(runtime_files),
                source_files=dict(source_files),
                assembly=assembly,
                profile=dict(validated_reference.manifest),
                state_path=None,
                registry_directory=None,
                registry_sha256=None,
                completion_sha256=None,
                metadata_paths=tuple(str(path) for path in pinned),
                pinned_files=pinned,
                receipt=dict(validated_reference.manifest),
            )

        reference_identity = general_reference.reference_identity(species, selection)
        design: dict[str, Any] = {
            "pipeline_id": "general",
            "workflow_name": "Unified General Pipeline",
            "execution_version": config.execution_version,
            "project_name": "",
            "experiment_name": config.analysis_name.strip() or output.name,
            "species": species,
            "species_label": reference_identity["species_label"],
            "reference": reference_identity["reference"],
            "reference_source": reference_identity["reference_source"],
            "reference_snapshot": reference_identity["reference_snapshot"],
            "reference_revision": reference_identity["reference_revision"],
            "assembly": assembly,
            "protocol": "rna_enrichment",
            "input_format": "fastq",
            "analysis_level": "rna",
            "quantification_mode": config.quantification_mode,
            "read_layout": config.read_layout,
            "samples": samples,
            "comparisons": [],
            "target_rna_types": list(config.target_rna_types or []),
            "analysis_parameters": dict(config.parameters),
            "preprocessing": preprocessing,
            "sample_source": None,
            "example_mode": None,
            "example_start": "fastq",
        }
        validated_design = general_pipeline.validate(dict(design), selection=selection)

        if config.validate_fastq:
            for _key, path in files.items():
                inspect_fastq(path, full=True)
            if paired:
                try:
                    check_pairs(validated_design, files)
                except ValueError as error:
                    raise ConfigurationError(str(error)) from None

        audit_path = output / "analysis/native/general-reference-audit.json"
        reference_audit = reference_integrity.audit_reference(
            "general",
            species,
            source_files,
            audit_path,
            reference_snapshot=reference_identity["reference_snapshot"],
            reference_revision=reference_identity["reference_revision"],
        )
        reference_receipt = _general_reference_receipt(
            species=species,
            assembly=assembly,
            runtime_files=runtime_files,
            source_files=source_files,
            reference_snapshot=reference_identity["reference_snapshot"],
            reference_revision=reference_identity["reference_revision"],
            selection_kind=config.reference.mode,
            reference=reference_identity["reference"],
            reference_source=reference_identity["reference_source"],
            source_species=source_species,
            provider=reference_identity["provider"] or None,
            release=reference_identity["release"] or None,
            assembly_accession=reference_identity["assembly_accession"] or None,
        )
        reference_receipt["audit_status"] = reference_audit.get("status")
        reference_receipt["annotation_units"] = reference_audit.get("annotation_units")
        reference_receipt["source_bundle"] = (
            str(reference_bundle.resolve()) if reference_bundle is not None else None
        )
        write_text_atomic(
            output / "reference-build.json",
            json.dumps(public_native_record(reference_receipt), indent=2, sort_keys=True) + "\n",
            error_type=WorkflowError,
            context="General reference build receipt",
        )

        config_path = general_pipeline.make_config(
            output,
            validated_design,
            files,
            selection=selection,
        )
        configuration = yaml.safe_load(
            read_utf8_text(
                config_path,
                error_type=WorkflowError,
                context="General native configuration",
            )
        )
        if not isinstance(configuration, dict):
            raise WorkflowError("General native configuration must be a YAML object")
        configuration["web_design"] = validated_design
        configuration["workflow_id"] = GENERAL_PIPELINE
        configuration["reference"] = reference_identity["reference"]
        configuration["reference_source"] = reference_identity["reference_source"]
        configuration["reference_snapshot"] = reference_identity["reference_snapshot"]
        configuration["reference_revision"] = reference_identity["reference_revision"]
        write_text_atomic(
            config_path,
            yaml.safe_dump(configuration, allow_unicode=True, sort_keys=False),
            error_type=WorkflowError,
            context="General native configuration",
        )

        source_input: dict[str, object] | None = None
        if config.reference.mode == "custom":
            if config.reference.root is not None:
                if reference_bundle is None:
                    raise ReferenceError("General custom root requires a task-local snapshot")
                source_input = bound_reference_source_record(
                    output,
                    config.reference.root,
                    kind="root",
                    snapshot=reference_bundle,
                )
            elif config.reference.bundle is not None:
                source_input = bound_reference_source_record(
                    output,
                    config.reference.bundle,
                    kind="bundle",
                )
            else:
                raise ReferenceError(
                    "General custom reference requires exactly one of root or bundle"
                )
        _write_general_binding(
            output,
            config=config,
            validated_design=validated_design,
            assembly=assembly,
            runtime_files=runtime_files,
            config_path=config_path,
            input_files=files,
            source_input=source_input,
        )
        with _general_thread_environment(config.threads):
            general_pipeline._run_task(
                output,
                validated_design,
                files,
                dict(runtime_files),
                compatibility=False,
                selection=selection,
            )
        sanitize_general_outputs(output)

        repository = ResultRepository(
            output,
            runtime=runtime,
            allow_internal_staging=True,
        )
        public_configuration = output / "config.json"
        public_dir = output / _PUBLIC_RESULTS
        analysis_root = output / "analysis"
        with tempfile.TemporaryDirectory(
            prefix=_PUBLISH_TEMP_PREFIX,
            dir=analysis_root,
        ) as temporary:
            staged_public, artifacts, candidate_contract = _stage_public_results(
                output,
                repository,
                Path(temporary) / "public",
            )
            report_path = (
                generate_result_report(
                    output,
                    workflow_id=GENERAL_PIPELINE,
                    species=public_species(config.species),
                    sections=repository.sections(),
                    distribution=repository.distribution(),
                    project_evidence=evidence_groups(validated_design).project_many,
                    public_text=lambda text, aliases: public_native_label(
                        redact_text(text, aliases)
                    ),
                )
                if config.generate_report
                else None
            )
            analysis_result = AnalysisResult(
                job_directory=output,
                workflow=GENERAL_PIPELINE,
                species=public_species(config.species),
                route=workflow.route,
                candidates=public_dir / "candidates.tsv",
                evidence=public_dir / "evidence.tsv",
                annotations=public_dir / "candidate-annotations.json",
                configuration=public_configuration,
                report=report_path,
            )
            intermediates_removed = (
                False if config.keep_intermediates else _remove_intermediate_data(output)
            )
            payload = {
                "schema_version": 3,
                "status": "committed",
                "workflow": GENERAL_PIPELINE,
                "species": public_species(config.species),
                "requested_species": (
                    config.species if public_species(config.species) != config.species else None
                ),
                "route": workflow.route,
                "engine": "GlycoRNAScout General Pipeline",
                "python": sys.version,
                "runtime": public_native_record(runtime.metadata()),
                "path_schema": "task-relative-v1",
                "configuration": _task_relative_path(output, public_configuration),
                "effective_configuration": _task_relative_path(output, output / "effective.json"),
                "public_directory": _task_relative_path(output, public_dir),
                "candidates": _task_relative_path(output, analysis_result.candidates),
                "evidence": _task_relative_path(output, analysis_result.evidence),
                "annotations": _task_relative_path(output, analysis_result.annotations),
                "report": _task_relative_path(output, report_path),
                "motif_directory": _task_relative_path(output, None),
                "motif_receipt": _task_relative_path(output, None),
                "reference_build": public_native_record(reference_receipt),
                "artifacts": artifacts,
                "candidate_contract": candidate_contract,
                "keep_intermediates": config.keep_intermediates,
                "intermediates_removed": intermediates_removed,
            }
            _publish_public_results(output, staged_public, payload)
        try:
            _write_run_state(
                output,
                status="committed",
                workflow=GENERAL_PIPELINE,
                config=config,
            )
        except WorkflowError as error:
            LOGGER.warning(
                "Result committed but lifecycle state could not be updated: %s",
                public_native_label(str(error)),
            )
        return analysis_result
