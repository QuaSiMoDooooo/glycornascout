"""Python API for GlycoRNAScout."""

from __future__ import annotations

from pathlib import Path
from typing import Literal, cast

from glycornascout.autobuild import AutoBuildManager
from glycornascout.bootstrap import (
    BootstrapPlan,
    execute_bootstrap,
    plan_bootstrap,
    validate_bootstrap_receipt,
)
from glycornascout.catalog import WORKFLOWS, Workflow, get_workflow
from glycornascout.config import (
    AnalysisConfig,
    ExportConfig,
    ReferenceBuildConfig,
    ToolConfig,
    load_analysis_config,
)
from glycornascout.engine import AnalysisResult, WebserverEngine
from glycornascout.examples import materialize_example
from glycornascout.motif_library import prepare_motif_library as prepare_local_motif_library
from glycornascout.result_contract import migrate_result_receipt
from glycornascout.results import ResultRepository, export_public_result
from glycornascout.runtime import RuntimePaths, discover_runtime, doctor
from glycornascout.task_plan import OperationPlan
from glycornascout.tools import BlastOptions, BlastTool, MotifTool, SecondaryStructureTool


class GlycoRNAScout:
    """Programmatic entry point for identification, references and tools."""

    def __init__(
        self,
        runtime: RuntimePaths | str | Path | None = None,
        *,
        engine: WebserverEngine | None = None,
    ) -> None:
        self._project_root = runtime if isinstance(runtime, (str, Path)) else None
        self._runtime = runtime if isinstance(runtime, RuntimePaths) else None
        self.engine = engine or WebserverEngine(self._runtime)

    @property
    def runtime(self) -> RuntimePaths:
        """Discover native tools only for operations that need them."""
        if self._runtime is None:
            self._runtime = discover_runtime(self._project_root)
        return self._runtime

    def workflows(self, route: str | None = None) -> list[dict[str, object]]:
        """Return workflow metadata, optionally filtered by route."""
        if route is not None and route not in {"site", "rna"}:
            raise ValueError("route must be 'site' or 'rna'")
        return [
            workflow.as_dict() for workflow in WORKFLOWS if route is None or workflow.route == route
        ]

    def workflow(self, name: str) -> Workflow:
        """Return one workflow by its exact public ID or display name."""
        return get_workflow(name)

    def example(self, output_dir: str | Path) -> Path:
        """Materialize the checksum-pinned public WGA result example."""
        return materialize_example(output_dir)

    def identify(self, config: AnalysisConfig | str | Path) -> AnalysisResult:
        """Run or configure one analysis from a typed config or YAML path."""
        selected = load_analysis_config(config) if isinstance(config, (str, Path)) else config
        if self._project_root is not None:
            from glycornascout.config import RuntimeConfig

            runtime = (selected.runtime or RuntimeConfig()).model_copy(
                update={"project_root": Path(self._project_root)}
            )
            selected = selected.model_copy(update={"runtime": runtime})
        return self.engine.run(selected)

    def results(self, directory: str | Path) -> ResultRepository:
        """Open a completed task with the same runtime as this client."""
        return ResultRepository(directory, runtime_factory=lambda: self.runtime)

    def migrate_results(
        self,
        directory: str | Path,
        *,
        dry_run: bool = False,
    ) -> dict[str, object]:
        """Canonicalize a moved legacy receipt without changing result artifacts."""
        return migrate_result_receipt(Path(directory), dry_run=dry_run)

    def reference_plan(
        self,
        workflow: str,
        species: str,
        output_dir: str | Path,
        *,
        spec_file: str | Path | None = None,
        plan_dir: str | Path | None = None,
        allow_network: bool = True,
    ) -> OperationPlan:
        """Materialize a reference request without discovering or entering the runtime."""
        selected = ReferenceBuildConfig(
            workflow=workflow,
            species=species,
            output_dir=Path(output_dir),
            plan_dir=Path(plan_dir) if plan_dir is not None else None,
            action="plan",
            execute=False,
            allow_network=allow_network,
            spec_file=Path(spec_file) if spec_file is not None else None,
        )
        operation = OperationPlan.build(
            "reference",
            selected.plan_dir or selected.output_dir,
            selected.model_dump(mode="json"),
            {
                "execute": False,
                "action": "plan",
                "workflow": selected.workflow,
                "species": selected.species,
                "allow_network": selected.allow_network,
                "output_dir": str(selected.output_dir),
            },
        )
        operation.materialize()
        return operation

    def reference_build(
        self,
        workflow: str,
        species: str,
        output_dir: str | Path,
        *,
        action: Literal["download", "build"] = "download",
        spec_file: str | Path | None = None,
        plan_dir: str | Path | None = None,
        write_template: str | Path | None = None,
        allow_network: bool = True,
    ) -> dict[str, object]:
        """Materialize the request first, then download or build through the runtime."""
        selected = ReferenceBuildConfig(
            workflow=workflow,
            species=species,
            output_dir=Path(output_dir),
            plan_dir=Path(plan_dir) if plan_dir is not None else None,
            action=action,
            execute=True,
            allow_network=allow_network,
            spec_file=Path(spec_file) if spec_file is not None else None,
            write_template=Path(write_template) if write_template is not None else None,
        )
        operation = OperationPlan.build(
            "reference",
            selected.plan_dir or selected.output_dir,
            selected.model_dump(mode="json"),
            {
                "execute": True,
                "action": selected.action,
                "workflow": selected.workflow,
                "species": selected.species,
                "allow_network": selected.allow_network,
                "output_dir": str(selected.output_dir),
            },
        )
        operation.materialize()
        manager = AutoBuildManager(self.runtime)
        plan = manager.plan(
            selected.workflow,
            selected.species,
            selected.output_dir,
            spec_file=selected.spec_file,
            allow_network=selected.allow_network,
        )
        target = manager.write_spec(
            plan,
            selected.write_template or selected.output_dir / "auto-build.yml",
        )
        if selected.action == "download":
            manager.download(plan, allow_network=selected.allow_network)
        native_reference = (
            str(manager.build(plan, allow_network=selected.allow_network))
            if selected.action == "build"
            else None
        )
        return {
            **operation.as_dict(),
            "template": str(target),
            "native_reference": native_reference,
            "source_plan": plan.as_dict(),
        }

    def export(
        self,
        *,
        result: str | Path,
        kind: Literal[
            "candidates",
            "evidence",
            "samples",
            "alignment",
            "annotations",
            "distribution",
            "reproduction",
            "native",
        ],
        output: str | Path,
        plan_dir: str | Path | None = None,
        execute: bool = True,
    ) -> Path | dict[str, object]:
        """Plan or execute a public-result export."""
        selected = ExportConfig(
            result=Path(result),
            kind=kind,
            output=Path(output),
            plan_dir=Path(plan_dir) if plan_dir is not None else None,
            execute=execute,
        )
        operation = OperationPlan.build(
            "export",
            selected.plan_dir or selected.output.parent / f"{selected.output.name}.plan",
            selected.model_dump(mode="json"),
            {
                "execute": execute,
                "result": str(selected.result),
                "output": str(selected.output),
            },
        )
        operation.materialize()
        if not execute:
            return operation.as_dict()
        repository = ResultRepository(
            selected.result,
            runtime_factory=lambda: self.runtime,
        )
        return export_public_result(repository, selected.kind, selected.output)

    def blast(
        self,
        *,
        query: str | Path,
        target: str | Path,
        output_dir: str | Path,
        options: BlastOptions | None = None,
        plan_dir: str | Path | None = None,
        execute: bool = True,
    ) -> dict[str, object]:
        """Plan or run the BLAST downstream tool."""
        settings = options or BlastOptions()
        selected = ToolConfig(
            output_dir=Path(output_dir),
            plan_dir=Path(plan_dir) if plan_dir is not None else None,
            mode="blast",
            execute=execute,
            query=query,
            target_fasta=target,
            blast_task=settings.task,
            evalue=settings.evalue,
        )
        operation = OperationPlan.build(
            "tool",
            selected.plan_dir or selected.output_dir / ".plan",
            selected.model_dump(mode="json"),
            {"execute": execute, "mode": selected.mode, "output_dir": str(selected.output_dir)},
        )
        operation.materialize()
        if not execute:
            return operation.as_dict()
        return BlastTool(self.runtime).run(
            query=query,
            target=target,
            output_dir=selected.output_dir,
            options=options,
        )

    def secondary_structure(
        self,
        *,
        query: str | Path,
        target: str | Path,
        output_dir: str | Path,
        plan_dir: str | Path | None = None,
        execute: bool = True,
    ) -> dict[str, object]:
        """Plan or run the RNA secondary-structure comparison tool."""
        selected = ToolConfig(
            output_dir=Path(output_dir),
            plan_dir=Path(plan_dir) if plan_dir is not None else None,
            mode="secondary-structure",
            execute=execute,
            query=query,
            target_fasta=target,
        )
        operation = OperationPlan.build(
            "tool",
            selected.plan_dir or selected.output_dir / ".plan",
            selected.model_dump(mode="json"),
            {"execute": execute, "mode": selected.mode, "output_dir": str(selected.output_dir)},
        )
        operation.materialize()
        if not execute:
            return operation.as_dict()
        return SecondaryStructureTool(self.runtime).run(
            query=query,
            target=target,
            output_dir=selected.output_dir,
        )

    def motif(
        self,
        *,
        species: str,
        output_dir: str | Path,
        motif_mode: Literal["site", "rna"] = "site",
        workflow: str | None = None,
        sequences: str | Path | None = None,
        sites: str | Path | None = None,
        positive_fasta: str | Path | None = None,
        control_fasta: str | Path | None = None,
        motif_annotations: str | Path | None = None,
        methods: tuple[str, ...] = ("ame", "fimo", "streme"),
        resource_directory: str | Path | None = None,
        plan_dir: str | Path | None = None,
        execute: bool = True,
    ) -> dict[str, object]:
        """Plan or run AME, FIMO and/or STREME on site or complete-RNA inputs."""
        selected = ToolConfig(
            output_dir=Path(output_dir),
            plan_dir=Path(plan_dir) if plan_dir is not None else None,
            mode="motif",
            motif_mode=motif_mode,
            execute=execute,
            workflow=workflow,
            species=species,
            sequences=Path(sequences) if sequences is not None else None,
            sites=Path(sites) if sites is not None else None,
            positive_fasta=Path(positive_fasta) if positive_fasta is not None else None,
            control_fasta=Path(control_fasta) if control_fasta is not None else None,
            motif_annotations=(Path(motif_annotations) if motif_annotations is not None else None),
            methods=list(cast(tuple[Literal["ame", "fimo", "streme"], ...], methods)),
            motif_resource_directory=(
                Path(resource_directory) if resource_directory is not None else None
            ),
        )
        operation = OperationPlan.build(
            "tool",
            selected.plan_dir or selected.output_dir / ".plan",
            selected.model_dump(mode="json"),
            {"execute": execute, "mode": selected.mode, "output_dir": str(selected.output_dir)},
        )
        operation.materialize()
        if not execute:
            return operation.as_dict()
        return MotifTool(self.runtime).run(
            motif_mode=selected.motif_mode or "site",
            workflow=selected.workflow,
            species=selected.species or species,
            sequences=selected.sequences,
            sites=selected.sites,
            positive_fasta=selected.positive_fasta,
            control_fasta=selected.control_fasta,
            motif_annotations=selected.motif_annotations,
            output_dir=selected.output_dir,
            methods=tuple(selected.methods),
            resource_directory=selected.motif_resource_directory,
        )

    def doctor(self) -> list[dict[str, object]]:
        """Check the orchestrator and native tool environment."""
        return doctor(self.runtime)

    def prepare_motif_library(
        self,
        species: str,
        source_dir: str | Path,
        *,
        cache_root: str | Path | None = None,
    ) -> dict[str, object]:
        """Prepare one local CISBP-RNA 2.00 species library from an official download."""
        return prepare_local_motif_library(
            species,
            source_dir,
            cache_root=Path(cache_root) if cache_root is not None else None,
        )

    def bootstrap_plan(
        self,
        prefix: str | Path,
        *,
        solver: Literal["micromamba", "mamba", "conda"] | None = None,
        environment_file: str | Path | None = None,
        offline: bool = False,
    ) -> BootstrapPlan:
        """Resolve a native-tool bootstrap plan without changing the filesystem."""
        return plan_bootstrap(
            prefix,
            solver=solver,
            environment_file=environment_file,
            offline=offline,
        )

    def bootstrap(
        self,
        prefix: str | Path,
        *,
        solver: Literal["micromamba", "mamba", "conda"] | None = None,
        environment_file: str | Path | None = None,
        offline: bool = False,
        execute: bool = False,
    ) -> dict[str, object]:
        """Plan or execute the same receipt-backed bootstrap lifecycle as the CLI."""
        plan = self.bootstrap_plan(
            prefix,
            solver=solver,
            environment_file=environment_file,
            offline=offline,
        )
        payload = plan.as_dict()
        payload["executed"] = execute
        if execute:
            completed = execute_bootstrap(plan)
            payload.update(
                {
                    "returncode": completed.returncode,
                    "stdout": completed.stdout,
                    "stderr": completed.stderr,
                }
            )
        return payload

    def validate_bootstrap(self, prefix: str | Path) -> dict[str, object]:
        """Validate the native-tool receipt for one bootstrap prefix."""
        return validate_bootstrap_receipt(prefix)
