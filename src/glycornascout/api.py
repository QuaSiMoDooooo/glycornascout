"""Python API for GlycoRNAScout."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from glycornascout.autobuild import AutoBuildManager, AutoBuildPlan
from glycornascout.catalog import WORKFLOWS, Workflow, get_workflow
from glycornascout.config import AnalysisConfig, load_analysis_config
from glycornascout.engine import AnalysisResult, WebserverEngine
from glycornascout.results import ResultRepository
from glycornascout.runtime import RuntimePaths, discover_runtime, doctor
from glycornascout.tools import BlastOptions, BlastTool, MotifTool, SecondaryStructureTool


class GlycoRNAScout:
    """Programmatic entry point for identification, references and tools."""

    def __init__(
        self,
        runtime: RuntimePaths | str | Path | None = None,
        *,
        engine: WebserverEngine | None = None,
    ) -> None:
        self.runtime = (
            discover_runtime(runtime)
            if runtime is None or isinstance(runtime, (str, Path))
            else runtime
        )
        self.engine = engine or WebserverEngine(self.runtime)

    def workflows(self, route: str | None = None) -> list[dict[str, object]]:
        """Return workflow metadata, optionally filtered by route."""
        if route is not None and route not in {"site", "rna"}:
            raise ValueError("route must be 'site' or 'rna'")
        return [
            workflow.as_dict() for workflow in WORKFLOWS if route is None or workflow.route == route
        ]

    def workflow(self, name: str) -> Workflow:
        """Return one workflow by its public name."""
        return get_workflow(name)

    def identify(self, config: AnalysisConfig | str | Path) -> AnalysisResult:
        """Run or configure one analysis from a typed config or YAML path."""
        selected = load_analysis_config(config) if isinstance(config, (str, Path)) else config
        return self.engine.run(selected)

    def results(self, directory: str | Path) -> ResultRepository:
        """Open a completed task with the same runtime as this client."""
        return ResultRepository(directory, runtime=self.runtime)

    def reference_plan(
        self,
        workflow: str,
        species: str,
        output_dir: str | Path,
        *,
        spec_file: str | Path | None = None,
    ) -> AutoBuildPlan:
        """Create an auto-build plan without downloading files."""
        return AutoBuildManager(self.runtime).plan(
            workflow,
            species,
            output_dir,
            spec_file=spec_file,
        )

    def blast(
        self,
        *,
        query: str | Path,
        target: str | Path,
        output_dir: str | Path,
        options: BlastOptions | None = None,
    ) -> dict[str, Any]:
        """Run the BLAST downstream tool."""
        return BlastTool(self.runtime).run(
            query=query,
            target=target,
            output_dir=output_dir,
            options=options,
        )

    def secondary_structure(
        self,
        *,
        query: str | Path,
        target: str | Path,
        output_dir: str | Path,
    ) -> dict[str, Any]:
        """Run the RNA secondary-structure comparison tool."""
        return SecondaryStructureTool(self.runtime).run(
            query=query,
            target=target,
            output_dir=output_dir,
        )

    def motif(
        self,
        *,
        workflow: str,
        species: str,
        sequences: str | Path,
        sites: str | Path,
        output_dir: str | Path,
        methods: tuple[str, ...] = ("ame", "fimo", "streme"),
        resource_directory: str | Path | None = None,
    ) -> dict[str, Any]:
        """Run AME, FIMO and/or STREME on a site-level result design."""
        return MotifTool(self.runtime).run(
            workflow=workflow,
            species=species,
            sequences=sequences,
            sites=sites,
            output_dir=output_dir,
            methods=methods,
            resource_directory=resource_directory,
        )

    def doctor(self) -> list[dict[str, object]]:
        """Check the orchestrator and native tool environment."""
        return doctor(self.runtime)
