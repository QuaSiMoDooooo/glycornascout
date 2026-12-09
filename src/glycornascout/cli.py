"""Command-line interface for GlycoRNAScout."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Annotated, Literal, cast

import typer

from glycornascout.autobuild import AutoBuildManager
from glycornascout.catalog import WORKFLOWS, workflow_by_id
from glycornascout.config import MotifConfig, load_analysis_config
from glycornascout.errors import GlycoRNAScoutError
from glycornascout.logging import configure_logging
from glycornascout.results import PublicArtifact, ResultRepository
from glycornascout.runtime import discover_runtime
from glycornascout.tools import BlastOptions

app = typer.Typer(
    name="glycornascout",
    no_args_is_help=True,
    add_completion=False,
    help="Reproducible GlycoRNA identification and downstream analysis.",
)


def _runtime(project_root: Path | None):  # type: ignore[no-untyped-def]
    return discover_runtime(project_root)


def _motif_methods(value: str) -> tuple[Literal["ame", "fimo", "streme"], ...]:
    methods = tuple(method.strip().casefold() for method in value.split(",") if method.strip())
    if not methods or any(method not in {"ame", "fimo", "streme"} for method in methods):
        raise typer.BadParameter(
            "motif methods must be a comma-separated subset of ame, fimo, streme"
        )
    return cast(tuple[Literal["ame", "fimo", "streme"], ...], methods)


@app.command("catalog")
def catalog(
    route: Annotated[
        str | None,
        typer.Option(help="Filter by site or rna route."),
    ] = None,
    json_output: Annotated[bool, typer.Option("--json", help="Emit JSON.")] = False,
) -> None:
    """List the twelve native workflows and their literature context."""
    rows = [
        workflow.as_dict() for workflow in WORKFLOWS if route is None or workflow.route == route
    ]
    if json_output:
        typer.echo(json.dumps(rows, indent=2))
        return
    for row in rows:
        typer.echo(
            f"{row['name']}\t{row['route']}\t{row['target']}\t"
            f"{row['publication']} ({row['venue']}, {row['year']})"
        )


@app.command("identify")
def identify(
    config: Annotated[Path, typer.Option("--config", exists=True, dir_okay=False)],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    mode: Annotated[str | None, typer.Option("--mode", help="Require site or rna route.")] = None,
    motif: Annotated[
        bool,
        typer.Option("--motif", help="Run motif analysis after site identification."),
    ] = False,
    motif_methods: Annotated[
        str,
        typer.Option("--motif-methods", help="Comma-separated AME, FIMO and STREME methods."),
    ] = "ame,fimo,streme",
    motif_cohort: Annotated[str | None, typer.Option("--motif-cohort")] = None,
    motif_flank: Annotated[
        int,
        typer.Option("--motif-flank", min=10, max=100),
    ] = 25,
    motif_max_per_label: Annotated[
        int,
        typer.Option("--motif-max-per-label", min=5, max=10_000),
    ] = 10_000,
    motif_reference_cache: Annotated[
        Path | None,
        typer.Option("--motif-reference-cache"),
    ] = None,
    motif_resource_directory: Annotated[
        Path | None,
        typer.Option("--motif-resource-dir"),
    ] = None,
    verbose: Annotated[bool, typer.Option("--verbose")] = False,
) -> None:
    """Run a configured full-FASTQ analysis through the native workflow runtime."""
    configure_logging(verbose)
    from glycornascout.api import GlycoRNAScout

    selected = load_analysis_config(config)
    if mode is not None:
        if mode not in {"site", "rna"}:
            raise typer.BadParameter("--mode must be site or rna")
        if selected.mode != mode:
            raise typer.BadParameter(
                f"{selected.workflow} uses route {selected.mode!r}, not {mode!r}"
            )
    if motif:
        selected.motif = MotifConfig(
            methods=list(_motif_methods(motif_methods)),
            cohort=motif_cohort,
            flank=motif_flank,
            max_per_label=motif_max_per_label,
            reference_cache=motif_reference_cache,
            resource_directory=motif_resource_directory,
        )
    client = GlycoRNAScout(project_root)
    result = client.identify(selected)
    typer.echo(json.dumps(result.as_dict(), indent=2))


@app.command("doctor")
def doctor_command(
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    json_output: Annotated[bool, typer.Option("--json", help="Emit JSON.")] = False,
) -> None:
    """Check the native runtime and external analysis tools."""
    runtime = _runtime(project_root)
    from glycornascout.runtime import doctor

    checks = doctor(runtime)
    if json_output:
        typer.echo(json.dumps(checks, indent=2))
        return
    for check in checks:
        typer.echo(f"{check['status']}\t{check['name']}\t{check['detail']}")
    if any(check["status"] != "ok" for check in checks):
        raise typer.Exit(1)


@app.command("reference")
def reference_command(
    workflow: Annotated[str, typer.Option("--workflow", help="Public workflow name.")],
    species: Annotated[str, typer.Option("--species")],
    output_dir: Annotated[Path, typer.Option("--out")],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    spec_file: Annotated[Path | None, typer.Option("--spec", exists=True)] = None,
    write_template: Annotated[Path | None, typer.Option("--write-template")] = None,
    download: Annotated[bool, typer.Option("--download")] = False,
    build: Annotated[
        bool,
        typer.Option("--build", help="Compile a task-ready reference ZIP."),
    ] = False,
) -> None:
    """Plan or execute source resolution for a reference auto-build."""
    runtime = _runtime(project_root)
    manager = AutoBuildManager(runtime)
    plan = manager.plan(workflow, species, output_dir, spec_file=spec_file)
    target = manager.write_spec(plan, write_template or output_dir / "auto-build.yml")
    if download:
        manager.download(plan)
    native_reference = str(manager.build(plan)) if build else None
    typer.echo(
        json.dumps(
            dict(plan.as_dict(), template=str(target), native_reference=native_reference),
            indent=2,
        )
    )


@app.command("export")
def export_command(
    result: Annotated[Path, typer.Option("--result", exists=True, file_okay=False)],
    kind: Annotated[
        Literal[
            "candidates",
            "evidence",
            "samples",
            "alignment",
            "annotations",
            "distribution",
            "reproduction",
            "native",
        ],
        typer.Option("--kind"),
    ],
    output: Annotated[Path, typer.Option("--out", dir_okay=False)],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
) -> None:
    """Export a public result table or a saved analysis artifact."""
    repository = ResultRepository(
        result, runtime=None if kind == "reproduction" else _runtime(project_root)
    )
    try:
        if kind in {"candidates", "evidence", "samples", "alignment"}:
            path = repository.export_table(kind, output)
        else:
            path = repository.export_artifact(cast(PublicArtifact, kind), output)
    except FileExistsError as error:
        raise typer.BadParameter(
            f"Output file already exists: {output}", param_hint="--out"
        ) from error
    typer.echo(str(path))


@app.command("tool")
def tool_command(
    output_dir: Annotated[Path, typer.Option("--out")],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    result_dir: Annotated[Path | None, typer.Option("--result", exists=True)] = None,
    site_result: Annotated[Path | None, typer.Option("--site-result", exists=True)] = None,
    rna_id: Annotated[str | None, typer.Option("--rna-id")] = None,
    rna_name: Annotated[str | None, typer.Option("--rna-name")] = None,
    interval: Annotated[
        str | None, typer.Option("--interval", help="Select an RNA genomic occurrence.")
    ] = None,
    sequence_scope: Annotated[
        Literal["candidate", "reference"], typer.Option("--sequence-scope")
    ] = "candidate",
    query: Annotated[Path | None, typer.Option("--query", exists=True)] = None,
    target_fasta: Annotated[Path | None, typer.Option("--target", exists=True)] = None,
    blast: Annotated[bool, typer.Option("--blast")] = False,
    secondary_structure: Annotated[bool, typer.Option("--secondary-structure")] = False,
    motif: Annotated[bool, typer.Option("--motif")] = False,
    sites: Annotated[Path | None, typer.Option("--sites", exists=True)] = None,
    sequences: Annotated[Path | None, typer.Option("--sequences", exists=True)] = None,
    workflow: Annotated[str | None, typer.Option("--workflow")] = None,
    species: Annotated[str | None, typer.Option("--species")] = None,
    cohort: Annotated[str | None, typer.Option("--group", "--cohort")] = None,
    flank: Annotated[int, typer.Option("--flank", min=10, max=100)] = 25,
    max_per_label: Annotated[
        int,
        typer.Option("--max-per-label", min=5, max=10_000),
    ] = 10_000,
    reference_cache: Annotated[
        Path | None,
        typer.Option("--reference-cache", help="Reuse a task genome FAI cache."),
    ] = None,
    motif_methods: Annotated[
        str,
        typer.Option(
            "--motif-methods",
            help="Comma-separated AME, FIMO and STREME methods.",
        ),
    ] = "ame,fimo,streme",
    motif_resource_directory: Annotated[
        Path | None,
        typer.Option("--motif-resource-dir"),
    ] = None,
    blast_task: Annotated[str, typer.Option("--blast-task")] = "blastn-short",
    evalue: Annotated[float, typer.Option("--evalue")] = 10.0,
) -> None:
    """Run BLAST, secondary-structure or motif analysis from a result or FASTA."""
    selected = sum((blast, secondary_structure, motif))
    if selected != 1:
        raise typer.BadParameter("select exactly one of --blast, --secondary-structure or --motif")
    runtime = _runtime(project_root)
    target: Path | None = target_fasta
    if result_dir is not None and not motif:
        repository = ResultRepository(result_dir, runtime=runtime)
        fasta = repository.fasta(
            rna_id=rna_id, rna_name=rna_name, group=cohort, interval=interval, scope=sequence_scope
        )
        target = output_dir / "selected-target.fa"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(fasta, encoding="utf-8")
    if blast:
        if query is None or target is None:
            raise typer.BadParameter("--blast requires --query and --target or a selectable result")
        from glycornascout.tools import BlastTool

        result = BlastTool(runtime).run(
            query=query,
            target=target,
            output_dir=output_dir,
            options=BlastOptions(
                task=cast(
                    Literal["blastn-short", "blastn"],
                    blast_task if blast_task == "blastn" else "blastn-short",
                ),
                evalue=evalue,
            ),
        )
    elif secondary_structure:
        if query is None or target is None:
            raise typer.BadParameter(
                "--secondary-structure requires --query and --target or a selectable result"
            )
        from glycornascout.tools import SecondaryStructureTool

        result = SecondaryStructureTool(runtime).run(
            query=query,
            target=target,
            output_dir=output_dir,
        )
    else:
        motif_result = site_result or result_dir
        preparation = None
        if motif_result is not None:
            from glycornascout.site_evidence import prepare_site_motif_inputs

            preparation = prepare_site_motif_inputs(
                motif_result,
                runtime=runtime,
                output_dir=output_dir / "inputs",
                cohort=cohort,
                flank=flank,
                max_per_label=max_per_label,
                reference_cache=reference_cache,
            )
            workflow = workflow_by_id(preparation.workflow).name
            species = preparation.species
            sequences = preparation.sequences
            sites = preparation.sites
        if workflow is None or species is None or sites is None or sequences is None:
            raise typer.BadParameter(
                "--motif requires --site-result or --workflow, --species, --sequences and --sites"
            )
        from glycornascout.tools import MotifTool

        result = MotifTool(runtime).run(
            workflow=workflow,
            species=species,
            sequences=sequences,
            sites=sites,
            output_dir=output_dir,
            methods=_motif_methods(motif_methods),
            resource_directory=motif_resource_directory,
        )
        if preparation is not None:
            result = dict(result, input_preparation=preparation.as_dict())
    typer.echo(json.dumps(result, indent=2, default=str))


def main() -> None:
    """CLI entry point with stable error handling."""
    try:
        app()
    except GlycoRNAScoutError as error:
        typer.echo(f"Error: {error}", err=True)
        raise SystemExit(1) from None
