"""Bridge from GlycoRNAScout configuration to the validated native workflow runtime."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import zipfile
from collections.abc import Mapping, Sequence
from copy import deepcopy
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, cast

import yaml

from glycornascout.autobuild import AutoBuildManager, resolve_species
from glycornascout.catalog import Workflow, workflow_by_id
from glycornascout.config import AnalysisConfig, SampleConfig
from glycornascout.contract import workflow_contract
from glycornascout.errors import ConfigurationError, ReferenceError, WorkflowError
from glycornascout.logging import get_logger
from glycornascout.report import generate_result_report
from glycornascout.results import ResultRepository
from glycornascout.runtime import RuntimePaths, activated_runtime, discover_runtime

LOGGER = get_logger("engine")


@dataclass(frozen=True)
class AnalysisResult:
    """Result locations returned by the Python API and CLI."""

    job_directory: Path
    workflow: str
    species: str
    route: str
    candidates: Path
    evidence: Path
    annotations: Path
    configuration: Path
    report: Path | None = None
    motif_directory: Path | None = None
    motif_receipt: Path | None = None

    def as_dict(self) -> dict[str, str]:
        """Return string paths for logging and JSON output."""
        fields = {key: "" if value is None else str(value) for key, value in asdict(self).items()}
        fields["workflow_name"] = workflow_by_id(self.workflow).name
        return fields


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
    preparation = prepare_site_motif_inputs(
        result.job_directory,
        runtime=runtime,
        output_dir=root / "inputs",
        cohort=motif.cohort,
        flank=motif.flank,
        max_per_label=motif.max_per_label,
        reference_cache=motif.reference_cache,
    )
    motif_directory = root / "run"
    payload = MotifTool(runtime).run(
        workflow=workflow_by_id(preparation.workflow).name,
        species=preparation.species,
        sequences=preparation.sequences,
        sites=preparation.sites,
        output_dir=motif_directory,
        methods=tuple(motif.methods),
        resource_directory=motif.resource_directory,
    )
    receipt = root / "motif-result.json"
    receipt.write_text(
        json.dumps(
            {
                "configuration": str(result.configuration),
                "input_preparation": preparation.as_dict(),
                "result": payload,
            },
            indent=2,
            default=str,
        )
        + "\n",
        encoding="utf-8",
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
    if condition and workflow == "scoops":
        assay, separator, genotype = condition.rpartition("_")
        if separator and assay in {"Input", "SCOOPS"} and genotype in {"WT", "KO"}:
            condition = assay
            group = genotype if group in {"default", genotype} else f"{genotype}-{group}"
    if (
        workflow in {"spcgrna", "tnorna"}
        and role is not None
        and condition in {"cancerous", "paracancerous"}
        and group != condition
    ):
        group = condition if group == "default" else f"{group}-{condition}"
    r1_keys = [f"s{index}_r1_{offset + 1}" for offset in range(len(sample.fastq1_files))]
    r2_keys = [f"s{index}_r2_{offset + 1}" for offset in range(len(sample.fastq2_files))]
    paths = {
        key: str(path.expanduser().resolve())
        for key, path in zip(r1_keys, sample.fastq1_files, strict=True)
    }
    paths.update(
        {
            key: str(path.expanduser().resolve())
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
        "assay": sample.assay,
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
    design_species: str | None = None,
) -> tuple[dict[str, Any], dict[str, str]]:
    """Convert the package YAML into the exact Web/native design contract."""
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
        pipeline_id=config.workflow_id,
        species=design_species or config.species,
        reference_source=reference_source,
        reference=reference,
        assembly=assembly,
        reference_snapshot=reference_snapshot,
        reference_revision=reference_revision,
        sample_source=None,
        example_mode=None,
        example_start="fastq",
        samples=samples,
        comparisons=[],
        analysis_parameters=dict(config.parameters),
    )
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
        with log_path.open("a", encoding="utf-8") as log:
            return subprocess.run(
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
                logger=lambda _directory, message: LOGGER.info(message),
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
        raise WorkflowError(f"Native workflow exited with {process.returncode}; inspect {log_path}")
    return cast(Path, bound.convert(design) if bound is not None else convert(output, design))


def _publish_result_sections(output: Path, design: dict[str, Any], cfg: dict[str, Any]) -> None:
    from glycoserver.result_alignment import save as save_alignment
    from glycoserver.screening_overview import publish as publish_screening

    if design["pipeline_id"] == "cell21":
        from glycoserver.cell21_statistics import publish

        publish(output, design, rscript=Path(cfg["environment_prefix"]) / "bin/Rscript")
    try:
        save_alignment(output, design)
    except (OSError, ValueError, TypeError) as error:
        LOGGER.warning("Alignment summary unavailable: %s", error)
    try:
        publish_screening(output, design)
    except (OSError, ValueError, TypeError, KeyError, sqlite3.Error) as error:
        LOGGER.warning("Screening overview unavailable: %s", error)


def _task_file(snapshot: Path, relative: str) -> Path:
    path = snapshot / relative
    if path.is_symlink() or not path.resolve().is_relative_to(snapshot.resolve()):
        raise WorkflowError(f"Native task binding requires a task-local file: {relative}")
    return path


def _record_task_file(
    snapshot: Path, relative: str, data: bytes, provenance: dict[str, Any]
) -> dict[str, str | None]:
    _task_file(snapshot, relative).write_bytes(data)
    checksum = hashlib.sha256(data).hexdigest()
    previous = provenance["task_payload_sha256"][relative]
    provenance["task_payload_sha256"][relative] = checksum
    provenance["task_changes"][relative] = {
        "before": provenance["original_payload_sha256"].get(relative),
        "after": checksum,
    }
    return {"before": previous, "after": checksum}


def _bind_ont_count(directory: Path, payload: dict[str, Any], value: int | float) -> None:
    """Apply the sensitivity setting after the native replicate adapter is bound."""
    snapshot = directory / "native-template"
    provenance = payload["web_provenance"]
    relative = "main/src/ont-edger.R"
    text = _task_file(snapshot, relative).read_text(encoding="utf-8")
    old = "min.count = 1, min.total.count = 0.75 * ncol(counts)"
    if text.count(old) != 1:
        raise WorkflowError("ONT sensitivity binding differs from the supported runtime")
    replacement = f"min.count = {value}, min.total.count = 0.75 * ncol(counts)"
    seals = _record_task_file(
        snapshot, relative, text.replace(old, replacement).encode(), provenance
    )
    provenance.setdefault("parameter_patches", []).append(
        {"parameter": "min_count", "file": relative, "matches": 1, **seals}
    )
    payload["parameters"]["web_parameters"]["min_count"] = value
    relative = "main/config/config.json"
    native = json.loads(_task_file(snapshot, relative).read_text(encoding="utf-8"))
    native["parameters"]["web_parameters"]["min_count"] = value
    native["web_design"]["analysis_parameters"]["min_count"] = value
    _record_task_file(
        snapshot, relative, (json.dumps(native, indent=2) + "\n").encode(), provenance
    )


def _bind_rpal_model(directory: Path, payload: dict[str, Any]) -> None:
    """Enter the native descriptive path before constructing an unestimable model."""
    relative = "main/src/rpal-enrichment.R"
    snapshot = directory / "native-template"
    path = _task_file(snapshot, relative)
    text = path.read_text(encoding="utf-8")
    before = (
        "    dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE], "
        "colData = cc, design = ~ replicate + condition)\n"
        """    sizeFactors(dds) <- sf[selected]
    estimable <- nrow(cc) > qr(model.matrix(~ replicate + condition, data = cc))$rank
    fitted <- if (estimable) tryCatch({
      model <- DESeq(dds, fitType = 'local', quiet = TRUE)"""
    )
    after = """    replicated <- nlevels(cc$replicate) > 1L
    design <- if (replicated) model.matrix(~ replicate + condition, data = cc) else NULL
    rank <- if (replicated) qr(design)$rank else 0L
    estimable <- replicated && rank == ncol(design) && nrow(cc) > rank
    fitted <- if (estimable) tryCatch({
      dds <- DESeqDataSetFromMatrix(countData = counts[, selected, drop = FALSE],
                                    colData = cc, design = ~ replicate + condition)
      sizeFactors(dds) <- sf[selected]
      model <- DESeq(dds, fitType = 'local', quiet = TRUE)"""
    fallback = "      norm <- counts(dds, normalized = TRUE)"
    if text.count(before) != 1 or text.count(fallback) != 1:
        raise WorkflowError("rPAL model binding differs from the supported runtime")
    text = text.replace(before, after).replace(
        fallback, "      norm <- sweep(counts[, selected, drop = FALSE], 2L, sf[selected], '/')"
    )
    _record_task_file(snapshot, relative, text.encode("utf-8"), payload["web_provenance"])


def _bind_cell24_types(directory: Path, payload: dict[str, Any], target: list[str]) -> None:
    """Select candidates after quantification, testing and correction over all types."""
    snapshot = directory / "native-template"
    provenance = payload["web_provenance"]
    relative = "main/src/cell24-analysis.py"
    text = _task_file(snapshot, relative).read_text(encoding="utf-8")
    selection = "                selected = result.loc[result.enriched]"
    candidates = "                candidates.extend(r for r in records if r['enriched'])"
    if text.count(selection) != 1 or text.count(candidates) != 1:
        raise WorkflowError(
            f"{workflow_by_id('cell24').name} candidate binding differs from the supported runtime"
        )
    text = text.replace(
        selection,
        "                target_types = runner.c['target_rna_types']\n"
        "                selected = result.loc[\n"
        "                    result.enriched & result.RNAtype.isin(target_types)]",
    ).replace(
        candidates,
        "                candidates.extend(r for r in records\n"
        "                                  if r['enriched'] and r['RNAtype'] in target_types)",
    )
    _record_task_file(snapshot, relative, text.encode("utf-8"), provenance)
    payload["target_rna_types"] = target
    relative = "main/config/config.json"
    native = json.loads(_task_file(snapshot, relative).read_text(encoding="utf-8"))
    native["target_rna_types"] = target
    native["web_design"]["target_rna_types"] = target
    _record_task_file(
        snapshot, relative, (json.dumps(native, indent=2) + "\n").encode("utf-8"), provenance
    )


def _bind_ont_secondary(directory: Path, payload: dict[str, Any], value: int) -> None:
    """Restore the requested aligner setting after the subset guard is installed."""
    snapshot = directory / "native-template"
    provenance = payload["web_provenance"]
    relative = "main/src/workflow-runtime.py"
    text = _task_file(snapshot, relative).read_text(encoding="utf-8")
    old = "'map-ont','-N','100','--secondary=yes'"
    if text.count(old) != 1:
        raise WorkflowError("ONT alignment binding differs from the supported runtime")
    replacement = f"'map-ont','-N','{value}','--secondary=yes'"
    seals = _record_task_file(
        snapshot, relative, text.replace(old, replacement).encode("utf-8"), provenance
    )
    provenance.setdefault("parameter_patches", []).append(
        {"parameter": "secondary", "file": relative, "matches": 1, **seals}
    )
    payload["parameters"]["web_parameters"]["secondary"] = value
    relative = "main/config/config.json"
    native = json.loads(_task_file(snapshot, relative).read_text(encoding="utf-8"))
    native["parameters"]["web_parameters"]["secondary"] = value
    native["web_design"]["analysis_parameters"]["secondary"] = value
    _record_task_file(
        snapshot, relative, (json.dumps(native, indent=2) + "\n").encode("utf-8"), provenance
    )


def _make_task_config(
    output: Path, design: dict[str, Any], paths: dict[str, str], *, type_subset: bool
) -> Path:
    from glycoserver.workflow import make_config

    if not type_subset:
        return cast(Path, make_config(output, design, paths))

    pid = design["pipeline_id"]
    if design["reference_source"] != "custom":
        if pid == "cell24":
            # Install the package's post-statistics candidate gate after native binding.
            design = {key: value for key, value in design.items() if key != "target_rna_types"}
        return cast(Path, make_config(output, design, paths))

    from glycoserver import compact_references, replicate_bindings, rna_types, source_zip
    from glycoserver.reference_sequences import SNAPSHOT
    from glycoserver.result_alignment import bind_input_counters
    from glycoserver.task_reference_sources import consumer
    from glycoserver.workflow_selection import for_submission

    archive = paths["reference_bundle"]
    if source_zip.selected(design):
        archive = source_zip.normalize(archive, output, design)
    archive, _conversion = compact_references.normalize_archive(archive, output, design)
    entry = for_submission(design)
    if entry is None:
        raise ReferenceError("RNA type selection requires the unified reference runtime")
    config_path = Path(entry.make_config(output, design, dict(paths, reference_bundle=archive)))
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if cfg.get("reference_snapshot") != SNAPSHOT:
        raise ReferenceError("RNA type selection requires a unified reference ZIP")
    # The Web selector reads the chosen source manifest during binding. For an
    # upload this manifest exists only after the saved source consumer stages it.
    if pid != "cell24":
        bound = consumer(output, cfg)
        if bound is None:
            raise ReferenceError("RNA type selection requires a bound reference source")
        bound.stage_upload(design)
        rna_types.bind_task(output, design)
    replicate_bindings.bind_task(output, design)
    bind_input_counters(output, design)
    return config_path


def _restore_public_design(
    config_path: Path, design: dict[str, Any], *, type_subset: bool = False
) -> Path:
    """Keep user-facing fields in the saved task contract after native binding."""
    payload = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise WorkflowError(f"Native configuration is not a mapping: {config_path}")
    payload["web_design"] = deepcopy(design)
    directory = config_path.parent
    if design.get("pipeline_id") == "rpal":
        _bind_rpal_model(directory, payload)
    if design.get("pipeline_id") == "ont":
        count = design["analysis_parameters"]["min_count"]
        if count != payload["parameters"]["web_parameters"]["min_count"]:
            _bind_ont_count(directory, payload, count)
        if type_subset:
            secondary = design["analysis_parameters"]["secondary"]
            if secondary != payload["parameters"]["web_parameters"]["secondary"]:
                _bind_ont_secondary(directory, payload, secondary)
    if type_subset and design.get("pipeline_id") == "cell24":
        _bind_cell24_types(directory, payload, design["target_rna_types"])
    data = yaml.safe_dump(payload, sort_keys=False).encode("utf-8")
    config_path.write_bytes(data)
    receipt_path = directory / "task-binding.json"
    if receipt_path.is_file():
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        receipt["config_sha256"] = hashlib.sha256(data).hexdigest()
        provenance = payload["web_provenance"]
        receipt["task_changes"] = provenance["task_changes"]
        if type_subset:
            receipt["target_rna_types"] = design["target_rna_types"]
        if "parameter_patches" in provenance:
            receipt["parameter_patches"] = provenance["parameter_patches"]
        receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return config_path


def _uploaded_reference_profile(
    path: Path,
    workflow: str,
    species: str,
    source_species: str,
    assembly: str | None,
) -> tuple[str, str | None]:
    """Match a source ZIP to the task before copying or compiling reference data."""
    from glycoserver import raw_references, source_zip
    from glycoserver.reference_uploads import inspect_bundle

    design = {"pipeline_id": workflow, "species": species}
    input_schema = None
    try:
        with zipfile.ZipFile(path) as archive:
            has_manifest = "web-reference.json" in archive.namelist()
        if has_manifest:
            profile = inspect_bundle(path)
        elif raw_references.peek(path, design):
            profile = inspect_bundle(path, raw_references.manifest_for(workflow, species))
        else:
            profile = source_zip.inspect(path, design)
            input_schema = source_zip.SCHEMA
    except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
        raise ReferenceError(f"Cannot read the selected reference ZIP: {error}") from error

    for key, expected in design.items():
        if profile[key] != expected:
            raise ReferenceError(f"Reference ZIP {key} is {profile[key]!r}; expected {expected!r}")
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

    def __init__(self, runtime: RuntimePaths | None = None) -> None:
        self._runtime = runtime

    def run(self, config: AnalysisConfig) -> AnalysisResult:
        """Validate, configure and execute one full FASTQ analysis."""
        runtime = self._runtime or _runtime_for(config)
        self._runtime = runtime
        workflow = workflow_by_id(config.workflow_id)
        output = config.output_dir.expanduser().resolve()
        output.mkdir(parents=True, exist_ok=True)
        if (output / "config.yaml").exists():
            raise WorkflowError(f"Output directory already contains a task configuration: {output}")

        reference_bundle = config.reference.bundle
        source_species = resolve_species(config.species).canonical
        if config.reference.mode == "auto-build":
            options = config.reference.auto_build
            if options is None:
                raise ConfigurationError("auto-build options are missing")
            if not options.execute:
                manager = AutoBuildManager(runtime)
                plan = manager.plan(
                    config.workflow,
                    config.species,
                    options.output_dir,
                    spec_file=options.spec_file,
                )
                spec = manager.write_spec(plan, output / "auto-build.yml")
                raise ConfigurationError(
                    "Auto-build is planned but not executed. Review "
                    f"{spec} and set reference.auto_build.execute: true"
                )
            manager = AutoBuildManager(runtime)
            plan = manager.plan(
                config.workflow,
                config.species,
                options.output_dir,
                spec_file=options.spec_file,
            )
            if config.reference.assembly is not None and config.reference.assembly != plan.assembly:
                raise ReferenceError(
                    f"Auto-build assembly is {plan.assembly!r}; "
                    f"expected {config.reference.assembly!r}"
                )
            source_species = plan.species.canonical
            reference_bundle = manager.build(
                plan,
                overwrite=options.overwrite,
                allow_network=options.allow_network,
            )

        with activated_runtime(runtime):
            return self._run_in_runtime(config, workflow, output, reference_bundle, source_species)

    def _run_in_runtime(
        self,
        config: AnalysisConfig,
        workflow: Workflow,
        output: Path,
        reference_bundle: Path | None,
        source_species: str,
    ) -> AnalysisResult:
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
        registry = self._runtime.registry_directory if self._runtime else None
        app.config.update(
            UNIFIED_ROOT=str(self._runtime.unified_root if self._runtime else ""),
            UNIFIED_REGISTRY=str(registry or ""),
        )
        with app.app_context():
            entry = current_entry()
            if entry is None:
                raise WorkflowError("No active unified workflow registry is configured")
            registered = config.species in workflow_contract(config.workflow_id).species
            template_species = config.species
            design_species = config.species
            if not registered:
                template_species = str(entry.entry(config.workflow_id)["example"]["species"])
                design_species = "custom"
            template = entry.template(
                config.workflow_id,
                template_species,
                example=False,
                include_downloads=False,
            )
            reference_input_schema = None
            if config.reference.mode == "prepared":
                reference_source = "literature"
                reference = f"{config.workflow_id}:{config.species}"
                assembly = str(template["assembly"])
                if config.reference.assembly is not None and config.reference.assembly != assembly:
                    raise ReferenceError(
                        f"Prepared reference assembly is {assembly!r}; "
                        f"expected {config.reference.assembly!r}"
                    )
                snapshot = template.get("reference_snapshot")
                revision = template.get("reference_revision")
            else:
                if reference_bundle is None:
                    raise ConfigurationError("custom references require a source-only ZIP bundle")
                reference_source = "custom"
                reference = "custom"
                assembly, reference_input_schema = _uploaded_reference_profile(
                    reference_bundle.expanduser().resolve(),
                    config.workflow_id,
                    design_species,
                    source_species,
                    config.reference.assembly,
                )
                snapshot = None
                revision = None
            design, paths = build_design(
                config,
                template,
                reference_source,
                reference,
                assembly,
                reference_snapshot=snapshot,
                reference_revision=revision,
                design_species=design_species,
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
            if config.target_rna_types is not None:
                from glycoserver import rna_types

                try:
                    rna_types.validate(validated_design)
                    type_subset = rna_types.subset(validated_design)
                except ValueError as error:
                    choices = rna_types.supported(config.workflow_id, config.species)
                    raise ConfigurationError(
                        f"{error}. Supported RNA types: {', '.join(choices)}"
                    ) from error
            _bind_fastq_names(validated_design, paths, config.samples)
            public_design = deepcopy(validated_design)
            public_design.update(project_name="", experiment_name=requested_name)
            public_design["analysis_parameters"] = {
                key: value
                for key, value in public_design["analysis_parameters"].items()
                if key in workflow_contract(config.workflow_id).parameters
            }

            fast_paths = {key: value for key, value in paths.items() if key != "reference_bundle"}
            if config.validate_fastq:
                for key, value in fast_paths.items():
                    LOGGER.info("Validating FASTQ %s", key)
                    inspect_fastq(value, full=True)
                _check_fastq_pairs_by_run(validated_design, fast_paths)
            binding_design = validated_design
            if config.workflow_id == "ont":
                # The Web replicate adapter matches the baseline min.count literal.
                binding_design = deepcopy(validated_design)
                binding_design["analysis_parameters"]["min_count"] = 1
                if type_subset:
                    binding_design["analysis_parameters"]["secondary"] = 100
            config_path = _make_task_config(output, binding_design, paths, type_subset=type_subset)
            config_path = _restore_public_design(
                config_path, public_design, type_subset=type_subset
            )
            if not config.execute:
                return AnalysisResult(
                    job_directory=output,
                    workflow=config.workflow_id,
                    species=config.species,
                    route=workflow.route,
                    candidates=Path(),
                    evidence=Path(),
                    annotations=Path(),
                    configuration=config_path,
                )

            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            if config.workflow_id == "rpal":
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
                (output / "reference-build.json").write_text(
                    json.dumps(reference_build, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8",
                )
            elif bound is not None:
                bound.sources(public_design)
            candidates = _execute_native(
                output, public_design, config_path, cfg, bound, config.threads
            )
            _publish_result_sections(output, public_design, cfg)
            result_dir = candidates.parent
            repository = ResultRepository(output, runtime=self._runtime)
            report_path = (
                generate_result_report(
                    output,
                    workflow_id=config.workflow_id,
                    species=config.species,
                    sections=repository.sections(),
                    distribution=repository.distribution(),
                    project_evidence=evidence_groups(public_design).project_many,
                    public_text=redact_text,
                )
                if config.generate_report
                else None
            )
            analysis_result = AnalysisResult(
                job_directory=output,
                workflow=config.workflow_id,
                species=config.species,
                route=workflow.route,
                candidates=candidates,
                evidence=result_dir / "evidence.tsv",
                annotations=result_dir / "candidate-annotations.json",
                configuration=config_path,
                report=report_path,
            )
            motif_directory = None
            motif_receipt = None
            if config.motif is not None:
                motif_directory, motif_receipt = _run_configured_motif(
                    config,
                    analysis_result,
                    self._runtime or _runtime_for(config),
                )
                analysis_result = AnalysisResult(
                    **{
                        **asdict(analysis_result),
                        "motif_directory": motif_directory,
                        "motif_receipt": motif_receipt,
                    }
                )
            intermediates_removed = (
                False if config.keep_intermediates else _remove_intermediate_data(output)
            )
            payload = {
                "schema_version": 1,
                "workflow": config.workflow_id,
                "species": config.species,
                "route": workflow.route,
                "engine": "GlycoRNA_webserver unified registry",
                "python": sys.version,
                "runtime": (self._runtime.metadata() if self._runtime is not None else {}),
                "configuration": str(config_path),
                "candidates": str(candidates),
                "report": str(report_path) if report_path is not None else None,
                "motif_directory": (str(motif_directory) if motif_directory is not None else None),
                "motif_receipt": str(motif_receipt) if motif_receipt is not None else None,
                "reference_build": reference_build,
                "keep_intermediates": config.keep_intermediates,
                "intermediates_removed": intermediates_removed,
            }
            (output / "glycornascout-run.json").write_text(
                json.dumps(payload, indent=2) + "\n",
                encoding="utf-8",
            )
            return analysis_result
