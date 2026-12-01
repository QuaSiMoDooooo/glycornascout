"""Bridge from GlycoRNAScout configuration to the validated native workflow runtime."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from copy import deepcopy
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import yaml

from glycornascout.autobuild import AutoBuildManager
from glycornascout.catalog import Workflow, get_workflow
from glycornascout.config import AnalysisConfig, SampleConfig
from glycornascout.contract import workflow_contract
from glycornascout.errors import ConfigurationError, WorkflowError
from glycornascout.logging import get_logger
from glycornascout.report import generate_result_report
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
        return {key: "" if value is None else str(value) for key, value in asdict(self).items()}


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
        workflow=preparation.workflow,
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
    sample: SampleConfig,
    role: dict[str, Any],
    index: int,
) -> tuple[dict[str, Any], dict[str, str]]:
    if sample.condition != role["condition"]:
        raise ConfigurationError(
            f"Sample {sample.sample_id}: condition {sample.condition!r} differs from "
            f"native role {role['condition']!r}"
        )
    r1_keys = [f"s{index}_r1_{offset + 1}" for offset in range(len(sample.fastq1_files))]
    r2_keys = [f"s{index}_r2_{offset + 1}" for offset in range(len(sample.fastq2_files))]
    if bool(r2_keys) != bool(role.get("read2_keys")):
        raise ConfigurationError(
            f"Sample {sample.sample_id}: paired-end layout differs from native role "
            f"{sample.template_role!r}"
        )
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
    row = dict(
        role,
        sample_id=sample.sample_id,
        run_id=sample.sample_id,
        group_id=sample.cohort,
        condition=sample.condition,
        replicate_id=sample.replicate,
        template_role=sample.template_role,
        file_key=r1_keys[0],
        read1_keys=r1_keys,
        read2_keys=r2_keys,
        paired_end=bool(r2_keys),
        slot_id=index,
    )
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
    roles = {row["template_role"]: row for row in template["samples"]}
    samples: list[dict[str, Any]] = []
    paths: dict[str, str] = {}
    for index, sample in enumerate(config.samples, 1):
        try:
            role = roles[sample.template_role]
        except KeyError as error:
            raise ConfigurationError(
                f"Unknown template_role {sample.template_role!r}; select one of "
                + ", ".join(sorted(roles))
            ) from error
        row, files = _sample_design(sample, role, index)
        samples.append(row)
        overlap = set(paths) & set(files)
        if overlap:
            raise ConfigurationError(f"Duplicate FASTQ keys: {sorted(overlap)}")
        paths.update(files)
    design = deepcopy(template)
    design.update(
        project_name=config.output_dir.name,
        experiment_name=config.output_dir.name,
        pipeline_id=config.workflow,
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
    return design, paths


class WebserverEngine:
    """Execute a package analysis with the frozen Web registry and native templates."""

    def __init__(self, runtime: RuntimePaths | None = None) -> None:
        self._runtime = runtime

    def run(self, config: AnalysisConfig) -> AnalysisResult:
        """Validate, configure and execute one full FASTQ analysis."""
        runtime = self._runtime or _runtime_for(config)
        self._runtime = runtime
        workflow = get_workflow(config.workflow)
        output = config.output_dir.expanduser().resolve()
        output.mkdir(parents=True, exist_ok=True)
        if (output / "config.yaml").exists():
            raise WorkflowError(f"Output directory already contains a task configuration: {output}")

        reference_bundle = config.reference.bundle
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
            reference_bundle = manager.build(
                plan,
                overwrite=options.overwrite,
                allow_network=options.allow_network,
            )

        with activated_runtime(runtime):
            return self._run_in_runtime(config, workflow, output, reference_bundle)

    def _run_in_runtime(
        self,
        config: AnalysisConfig,
        workflow: Workflow,
        output: Path,
        reference_bundle: Path | None,
    ) -> AnalysisResult:
        try:
            from flask import Flask
            from glycoserver.fastq_validation import inspect_fastq
            from glycoserver.literature_results import convert
            from glycoserver.literature_worker import check_pairs
            from glycoserver.reference_builders import build_reference
            from glycoserver.reference_uploads import stage_bundle
            from glycoserver.task_reference_sources import consumer
            from glycoserver.workflow_selection import current_entry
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
            registered = config.species in workflow_contract(config.workflow).species
            template_species = config.species
            design_species = config.species
            if not registered:
                template_species = str(entry.entry(config.workflow)["example"]["species"])
                design_species = "custom"
            template = entry.template(
                config.workflow,
                template_species,
                example=False,
                include_downloads=False,
            )
            if config.reference.mode == "prepared":
                reference_source = "literature"
                reference = f"{config.workflow}:{config.species}"
                assembly = str(template["assembly"])
                snapshot = template.get("reference_snapshot")
                revision = template.get("reference_revision")
            else:
                if reference_bundle is None:
                    raise ConfigurationError("custom references require a source-only ZIP bundle")
                reference_source = "custom"
                reference = "custom"
                assembly = config.reference.assembly or "user-uploaded"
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
            entry.validate(design)

            fast_paths = {key: value for key, value in paths.items() if key != "reference_bundle"}
            if config.validate_fastq:
                for key, value in fast_paths.items():
                    LOGGER.info("Validating FASTQ %s", key)
                    inspect_fastq(value, full=True)
                check_pairs(design, fast_paths)
            if not config.execute:
                config_path = entry.make_config(output, design, paths)
                return AnalysisResult(
                    job_directory=output,
                    workflow=config.workflow,
                    species=config.species,
                    route=workflow.route,
                    candidates=Path(),
                    evidence=Path(),
                    annotations=Path(),
                    configuration=config_path,
                )

            config_path = entry.make_config(output, design, paths)
            cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
            bound = consumer(output, cfg)
            reference_build = None
            if reference_source == "custom":
                reference, report = (
                    bound.stage_upload(design)
                    if bound is not None
                    else stage_bundle(output, design, paths["reference_bundle"])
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
            environment_prefix = Path(cfg["environment_prefix"])
            command = [
                str(environment_prefix / "bin/snakemake"),
                "-s",
                str(output / "native-template/main/Snakefile"),
                "--configfile",
                str(config_path),
                "--cores",
                str(config.threads),
                "--resources",
                "mem_mb=128000",
                "--rerun-incomplete",
                "--quiet",
                "progress",
            ]
            environment = dict(os.environ)
            environment["PATH"] = (
                str(environment_prefix / "bin") + os.pathsep + environment.get("PATH", "")
            )
            log_path = output / "workflow.log"
            with log_path.open("a", encoding="utf-8") as log:
                process = subprocess.run(
                    command,
                    cwd=output,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    env=environment,
                    check=False,
                )
            if process.returncode:
                raise WorkflowError(
                    f"Native workflow exited with {process.returncode}; inspect {log_path}"
                )
            candidates = bound.convert(design) if bound is not None else convert(output, design)
            result_dir = candidates.parent
            report_path = (
                generate_result_report(
                    output,
                    workflow_id=config.workflow,
                    species=config.species,
                )
                if config.generate_report
                else None
            )
            analysis_result = AnalysisResult(
                job_directory=output,
                workflow=config.workflow,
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
                "workflow": config.workflow,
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
