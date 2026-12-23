"""Command-line interface for GlycoRNAScout."""

from __future__ import annotations

import json
import tempfile
from contextlib import ExitStack
from pathlib import Path
from typing import Annotated, Literal, cast

import typer

from glycornascout.autobuild import AutoBuildManager
from glycornascout.bootstrap import (
    bootstrap_receipt_path,
    execute_bootstrap,
    plan_bootstrap,
    write_bootstrap_script,
)
from glycornascout.catalog import GENERAL_PIPELINE, WORKFLOWS
from glycornascout.config import (
    DEFAULT_MOTIF_FLANK,
    DEFAULT_MOTIF_MAX_PER_LABEL,
    DEFAULT_MOTIF_METHODS,
    MAX_MOTIF_FLANK,
    MIN_MOTIF_FLANK,
    AnalysisConfig,
    ExportConfig,
    MotifConfig,
    ReferenceBuildConfig,
    ToolConfig,
    load_analysis_config,
)
from glycornascout.errors import GlycoRNAScoutError, ResultError, ToolError
from glycornascout.examples import materialize_example
from glycornascout.execution import read_utf8_text, write_text_atomic
from glycornascout.logging import configure_logging
from glycornascout.motif_library import prepare_motif_library
from glycornascout.result_contract import migrate_result_receipt
from glycornascout.results import ResultRepository, export_public_result
from glycornascout.runtime import discover_runtime, public_native_label, public_native_record
from glycornascout.task_plan import OperationPlan
from glycornascout.tools import BlastOptions

app = typer.Typer(
    name="glycornascout",
    no_args_is_help=True,
    add_completion=False,
    help="Reproducible GlycoRNA identification and downstream analysis.",
)
results_app = typer.Typer(
    no_args_is_help=True,
    help="Inspect and migrate committed result directories.",
)
app.add_typer(results_app, name="results")
motif_library_app = typer.Typer(
    no_args_is_help=True,
    help="Prepare optional CISBP-RNA motif libraries from official local downloads.",
)
app.add_typer(motif_library_app, name="motif-library")


def _runtime(project_root: Path | None):  # type: ignore[no-untyped-def]
    return discover_runtime(project_root)


def _motif_methods(value: str) -> tuple[Literal["ame", "fimo", "streme"], ...]:
    methods = tuple(method.strip().casefold() for method in value.split(",") if method.strip())
    if (
        not methods
        or len(methods) != len(set(methods))
        or any(method not in {"ame", "fimo", "streme"} for method in methods)
    ):
        raise typer.BadParameter(
            "motif methods must be a comma-separated subset of ame, fimo, streme"
        )
    return cast(tuple[Literal["ame", "fimo", "streme"], ...], methods)


def _read_motif_preparation(directory: Path) -> dict[str, str]:
    """Read a temporary motif preparation before the target output is created."""
    try:
        paths = sorted(path for path in directory.rglob("*") if path.is_file())
    except (OSError, RuntimeError, ValueError) as error:
        raise ToolError(
            f"Could not inspect temporary motif preparation: {public_native_label(str(error))}"
        ) from None
    files: dict[str, str] = {}
    for path in paths:
        relative = path.relative_to(directory)
        destination = (
            relative.as_posix()
            if relative.as_posix() in {"sequences.fasta", "sites.tsv"}
            else f"inputs/{relative.as_posix()}"
        )
        files[destination] = read_utf8_text(
            path,
            error_type=ToolError,
            context=f"temporary motif preparation {relative.as_posix()}",
        )
    return files


@app.command("catalog")
def catalog(
    route: Annotated[
        Literal["site", "rna"] | None,
        typer.Option(help="Filter by site or rna route."),
    ] = None,
    json_output: Annotated[bool, typer.Option("--json", help="Emit JSON.")] = False,
) -> None:
    """List the public workflows and their scientific context."""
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
    ctx: typer.Context,
    config: Annotated[Path, typer.Option("--config", exists=True, dir_okay=False)],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    mode: Annotated[
        Literal["site", "rna"] | None, typer.Option("--mode", help="Require site or rna route.")
    ] = None,
    quantification_mode: Annotated[
        Literal["enrichment_comparison", "abundance_detection"] | None,
        typer.Option(
            "--quantification-mode",
            help=(
                "General Pipeline RNA-level mode: enrichment_comparison (default) or "
                "abundance_detection. Enrichment requires input and enriched libraries; "
                "abundance accepts input libraries only."
            ),
        ),
    ] = None,
    read_layout: Annotated[
        Literal["single_end", "paired_end"] | None,
        typer.Option(
            "--read-layout",
            help=(
                "General Pipeline layout: single_end or paired_end. Default: inferred "
                "from the supplied FASTQ files; an explicit value must match them."
            ),
        ),
    ] = None,
    execution_version: Annotated[
        str | None,
        typer.Option(
            "--execution-version",
            help=(
                "General Pipeline executor. Default: cutadapt-em-v2. cutadapt-em-v1 and "
                "legacy-primary-v1 are saved-result compatibility versions and are rejected "
                "for new tasks."
            ),
        ),
    ] = None,
    preprocessing_preset: Annotated[
        Literal["none", "rpal-compatible", "custom"] | None,
        typer.Option(
            "--preprocessing-preset",
            help=(
                "General Pipeline preprocessing preset. Default: none (no UMI capture, no "
                "trimming). rpal-compatible explicitly selects the two-pass rPAL preset; "
                "custom uses the preprocessing block in the YAML configuration."
            ),
        ),
    ] = None,
    motif: Annotated[
        bool,
        typer.Option("--motif", help="Run motif analysis after site identification."),
    ] = False,
    motif_methods: Annotated[
        str,
        typer.Option(
            "--motif-methods",
            help="Comma-separated AME, FIMO and STREME methods (default: ame,fimo,streme).",
        ),
    ] = ",".join(DEFAULT_MOTIF_METHODS),
    motif_cohort: Annotated[str | None, typer.Option("--motif-cohort")] = None,
    motif_flank: Annotated[
        int,
        typer.Option(
            "--motif-flank",
            min=MIN_MOTIF_FLANK,
            max=MAX_MOTIF_FLANK,
            help=(
                f"Extraction bases per side (default: {DEFAULT_MOTIF_FLANK}). "
                "Motif scoring uses a fixed 51-nt window."
            ),
        ),
    ] = DEFAULT_MOTIF_FLANK,
    motif_max_per_label: Annotated[
        int,
        typer.Option(
            "--motif-max-per-label",
            min=5,
            max=DEFAULT_MOTIF_MAX_PER_LABEL,
            help=(
                "Maximum extracted sites per label before filtering "
                f"(default: {DEFAULT_MOTIF_MAX_PER_LABEL})."
            ),
        ),
    ] = DEFAULT_MOTIF_MAX_PER_LABEL,
    motif_reference_cache: Annotated[
        Path | None,
        typer.Option("--motif-reference-cache"),
    ] = None,
    motif_resource_directory: Annotated[
        Path | None,
        typer.Option(
            "--motif-resource-dir",
            help=(
                "Explicit Motif library directory. It overrides a prepared CISBP-RNA "
                "cache. AME/FIMO require a library; STREME-only does not."
            ),
        ),
    ] = None,
    dry_run: Annotated[
        bool,
        typer.Option(
            "--dry-run",
            help="Validate and write only config.json and effective.json; do not execute.",
        ),
    ] = False,
    verbose: Annotated[bool, typer.Option("--verbose")] = False,
) -> None:
    """Run a configured full-FASTQ analysis through the native workflow runtime."""
    from glycornascout.api import GlycoRNAScout

    selected = load_analysis_config(config)
    general_overrides = {
        "quantification_mode": quantification_mode,
        "read_layout": read_layout,
        "execution_version": execution_version,
        "preprocessing_preset": preprocessing_preset,
    }
    active_general_overrides = {
        key: value for key, value in general_overrides.items() if value is not None
    }
    if active_general_overrides:
        if selected.workflow_id != GENERAL_PIPELINE:
            raise typer.BadParameter(
                "--quantification-mode, --read-layout, --execution-version and "
                "--preprocessing-preset only apply to the General Pipeline workflow"
            )
        selected = AnalysisConfig.model_validate(
            {**selected.model_dump(mode="python"), **active_general_overrides}
        )
    if mode is not None and selected.mode != mode:
        raise typer.BadParameter(f"{selected.workflow} uses route {selected.mode!r}, not {mode!r}")
    if not motif and any(
        name.startswith("motif_") and _was_supplied(ctx, name) for name in ctx.params
    ):
        raise typer.BadParameter("--motif-* options require --motif")
    if motif:
        if selected.mode != "site":
            raise typer.BadParameter("--motif requires a site-level workflow", param_hint="--motif")
        selected.motif = MotifConfig(
            methods=list(_motif_methods(motif_methods)),
            cohort=motif_cohort,
            flank=motif_flank,
            max_per_label=motif_max_per_label,
            reference_cache=motif_reference_cache,
            resource_directory=motif_resource_directory,
        )
    if dry_run:
        selected = selected.model_copy(update={"execute": False})
    if selected.execute:
        configure_logging(verbose)
    client = GlycoRNAScout(project_root)
    result = client.identify(selected)
    typer.echo(json.dumps(result.as_dict(), indent=2))


@app.command("example")
def example_command(
    output_dir: Annotated[
        Path,
        typer.Option(
            "--out",
            help="New or empty directory for the packaged WGA public result example.",
        ),
    ],
) -> None:
    """Materialize a real, checksum-pinned result for immediate CLI/API use."""
    target = materialize_example(output_dir)
    typer.echo(str(target))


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
    else:
        for check in checks:
            typer.echo(f"{check['status']}\t{check['name']}\t{check['detail']}")
    if any(check["status"] != "ok" and check.get("required", True) is True for check in checks):
        raise typer.Exit(1)


@motif_library_app.command("prepare")
def motif_library_prepare(
    species: Annotated[
        str,
        typer.Option(
            "--species",
            help=(
                "Species alias or canonical CISBP-RNA key: human, mouse, rat, zebrafish, "
                "fruit-fly, yeast or arabidopsis."
            ),
        ),
    ],
    source_dir: Annotated[
        Path,
        typer.Option(
            "--source-dir",
            exists=True,
            file_okay=True,
            dir_okay=True,
            readable=True,
            help=(
                "Official CISBP-RNA 2.00 merged ZIP or extracted directory containing "
                "RBP_Information.txt and pwms/."
            ),
        ),
    ],
    cache_root: Annotated[
        Path | None,
        typer.Option(
            "--cache-root",
            help=(
                "Override the cache base. Default: $GLYCORNASCOUT_HOME, "
                "$XDG_CACHE_HOME/glycornascout, or ~/.cache/glycornascout."
            ),
        ),
    ] = None,
) -> None:
    """Validate an official CISBP-RNA download and atomically publish one species library."""
    try:
        result = prepare_motif_library(
            species,
            source_dir,
            cache_root=cache_root,
        )
    except GlycoRNAScoutError as error:
        typer.echo(f"Error: {error}", err=True)
        raise typer.Exit(1) from None
    typer.echo(json.dumps(result, indent=2, sort_keys=True))


@app.command("bootstrap")
def bootstrap_command(
    prefix: Annotated[
        Path | None,
        typer.Option(
            "--prefix",
            help=(
                "Conda-compatible prefix for native tools (default: ~/.local/share/glycornascout)."
            ),
        ),
    ] = None,
    solver: Annotated[
        Literal["micromamba", "mamba", "conda"] | None,
        typer.Option(
            "--solver",
            help="Conda-compatible solver to use. Defaults to micromamba, mamba, then conda.",
        ),
    ] = None,
    environment_file: Annotated[
        Path | None,
        typer.Option(
            "--environment-file",
            exists=True,
            dir_okay=False,
            help=(
                "Override the packaged explicit Linux-64 bootstrap lock; "
                "isolated RT-stop and Salmon recipes remain separately pinned."
            ),
        ),
    ] = None,
    write_script: Annotated[
        Path | None,
        typer.Option("--write-script", help="Write a reviewable bootstrap shell script."),
    ] = None,
    execute: Annotated[bool, typer.Option("--execute", help="Run the bootstrap command.")] = False,
    offline: Annotated[
        bool,
        typer.Option(
            "--offline",
            help="Use only locally cached packages; reuse a complete existing prefix.",
        ),
    ] = False,
    json_output: Annotated[bool, typer.Option("--json", help="Emit JSON.")] = False,
) -> None:
    """Prepare the optional native-tool environment used by all analysis routes."""
    if prefix is None:
        from glycornascout.runtime import default_tool_prefix

        selected_prefix = default_tool_prefix()
    else:
        selected_prefix = prefix
    plan = plan_bootstrap(
        selected_prefix,
        solver=solver,
        environment_file=environment_file,
        offline=offline,
    )
    payload = plan.as_dict()
    payload["receipt"] = str(bootstrap_receipt_path(plan.prefix))
    if write_script is not None:
        payload["script"] = str(write_bootstrap_script(plan, write_script))
    if execute:
        completed = execute_bootstrap(plan)
        payload.update(
            {
                "executed": True,
                "returncode": completed.returncode,
                "stdout": completed.stdout,
                "stderr": completed.stderr,
            }
        )
    else:
        payload["executed"] = False
    typer.echo(json.dumps(payload, indent=2))


@app.command("reference")
def reference_command(
    workflow: Annotated[
        str, typer.Option("--workflow", help="Public workflow ID or display name.")
    ],
    species: Annotated[str, typer.Option("--species")],
    output_dir: Annotated[Path, typer.Option("--out")],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    spec_file: Annotated[Path | None, typer.Option("--spec", exists=True)] = None,
    write_template: Annotated[Path | None, typer.Option("--write-template")] = None,
    download: Annotated[
        bool,
        typer.Option(
            "--download",
            help=(
                "Fetch, verify and cache workflow sources, including fixed method "
                "sources; do not compile."
            ),
        ),
    ] = False,
    build: Annotated[
        bool,
        typer.Option(
            "--build",
            help=(
                "Fetch or reuse required workflow and fixed method sources, then "
                "compile a task-ready reference ZIP."
            ),
        ),
    ] = False,
    dry_run: Annotated[
        bool,
        typer.Option(
            "--dry-run",
            help="Write only config.json and effective.json; do not resolve or download sources.",
        ),
    ] = False,
    offline: Annotated[
        bool,
        typer.Option(
            "--offline",
            help=(
                "Resolve, reuse and compile only from an explicit or previously written "
                "auto-build.yml and verified local caches; missing fixed method sources "
                "fail before compilation and never fall back to the network."
            ),
        ),
    ] = False,
    plan_dir: Annotated[
        Path | None,
        typer.Option("--plan-dir", help="Directory for config.json and effective.json."),
    ] = None,
) -> None:
    """Plan, download or build a reference without leaking preparation into dry-run."""
    if download and build:
        raise typer.BadParameter("choose either --download or --build")
    if dry_run and (download or build or write_template is not None):
        raise typer.BadParameter(
            "--dry-run cannot be combined with --download, --build or --write-template"
        )
    action: Literal["plan", "download", "build"] = (
        "build" if build else "download" if download else "plan"
    )
    execute = not dry_run and (download or build or write_template is not None)
    selected = ReferenceBuildConfig(
        workflow=workflow,
        species=species,
        output_dir=output_dir,
        plan_dir=plan_dir,
        action=action,
        execute=execute,
        allow_network=not offline,
        spec_file=spec_file,
        write_template=write_template,
    )
    operation = OperationPlan.build(
        "reference",
        selected.plan_dir or selected.output_dir,
        selected.model_dump(mode="json"),
        {
            "execute": selected.execute,
            "action": selected.action,
            "workflow": selected.workflow,
            "species": selected.species,
            "allow_network": selected.allow_network,
            "output_dir": str(selected.output_dir),
        },
    )
    operation.materialize()
    if not selected.execute:
        typer.echo(json.dumps(operation.as_dict(), indent=2))
        return
    runtime = _runtime(project_root)
    manager = AutoBuildManager(runtime)
    plan = manager.plan(
        selected.workflow,
        selected.species,
        selected.output_dir,
        spec_file=selected.spec_file,
        allow_network=selected.allow_network,
    )
    target = (
        manager.write_spec(plan, selected.write_template or selected.output_dir / "auto-build.yml")
        if selected.write_template is not None or selected.action != "plan"
        else None
    )
    if selected.action == "download":
        manager.download(plan, allow_network=selected.allow_network)
    native_reference = (
        str(manager.build(plan, allow_network=selected.allow_network))
        if selected.action == "build"
        else None
    )
    payload = operation.as_dict()
    payload.update(
        {
            "template": str(target) if target is not None else None,
            "native_reference": native_reference,
            "source_plan": plan.as_dict(),
        }
    )
    typer.echo(json.dumps(payload, indent=2, default=str))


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
    dry_run: Annotated[
        bool,
        typer.Option(
            "--dry-run",
            help="Write only config.json and effective.json; do not read or export the result.",
        ),
    ] = False,
    plan_dir: Annotated[
        Path | None,
        typer.Option("--plan-dir", help="Directory for config.json and effective.json."),
    ] = None,
) -> None:
    """Export a public result table or a saved analysis artifact."""
    selected = ExportConfig(
        result=result,
        kind=kind,
        output=output,
        plan_dir=plan_dir,
        execute=not dry_run,
    )
    operation = OperationPlan.build(
        "export",
        selected.plan_dir or output.parent / f"{output.name}.plan",
        selected.model_dump(mode="json"),
        {
            "execute": selected.execute,
            "result": str(selected.result),
            "output": str(selected.output),
        },
    )
    operation.materialize()
    if not selected.execute:
        typer.echo(json.dumps(operation.as_dict(), indent=2))
        return
    repository = ResultRepository(
        selected.result,
        runtime_factory=lambda: _runtime(project_root),
    )
    try:
        path = export_public_result(repository, selected.kind, selected.output)
    except FileExistsError as error:
        raise typer.BadParameter(
            f"Output file already exists: {selected.output}", param_hint="--out"
        ) from error
    except ResultError as error:
        typer.echo(f"Error: {error}", err=True)
        raise typer.Exit(1) from None
    typer.echo(str(path))


@results_app.command("migrate")
def results_migrate_command(
    result: Annotated[Path, typer.Option("--result", exists=True, file_okay=False)],
    dry_run: Annotated[
        bool,
        typer.Option("--dry-run", help="Validate and print the migrated receipt without writing."),
    ] = False,
) -> None:
    """Canonicalize a moved legacy receipt to task-relative paths."""
    try:
        payload = migrate_result_receipt(result, dry_run=dry_run)
    except ResultError as error:
        typer.echo(f"Error: {error}", err=True)
        raise typer.Exit(1) from None
    typer.echo(json.dumps({"dry_run": dry_run, "receipt": payload}, indent=2))


@app.command("tool")
def tool_command(
    ctx: typer.Context,
    output_dir: Annotated[Path, typer.Option("--out")],
    project_root: Annotated[Path | None, typer.Option(help="GlycoRNA_webserver root.")] = None,
    result_dir: Annotated[Path | None, typer.Option("--result", exists=True)] = None,
    site_result: Annotated[Path | None, typer.Option("--site-result", exists=True)] = None,
    rna_id: Annotated[
        str | None, typer.Option("--rna-id", help="Public RNA or candidate ID in --result.")
    ] = None,
    rna_name: Annotated[
        str | None, typer.Option("--rna-name", help="Saved RNA annotation name in --result.")
    ] = None,
    interval: Annotated[
        str | None,
        typer.Option(
            "--interval",
            help="Select a 0-based, half-open genomic occurrence from --result, including strand.",
        ),
    ] = None,
    sequence_scope: Annotated[
        Literal["candidate", "reference"],
        typer.Option(
            "--sequence-scope",
            help="With --result, candidate selects the candidate sequence (exact fragment for "
            "WGA glycoRNA profiling). Reference selects the complete representative RNA from "
            "the task-bound reference. Default: candidate.",
        ),
    ] = "candidate",
    query: Annotated[Path | None, typer.Option("--query", exists=True)] = None,
    target_fasta: Annotated[Path | None, typer.Option("--target", exists=True)] = None,
    blast: Annotated[bool, typer.Option("--blast")] = False,
    secondary_structure: Annotated[bool, typer.Option("--secondary-structure")] = False,
    motif: Annotated[bool, typer.Option("--motif")] = False,
    motif_mode: Annotated[
        Literal["site", "rna"],
        typer.Option(
            "--motif-mode",
            help=(
                "Motif input mode. site uses a sequences FASTA and site design TSV; "
                "rna compares complete positive and control RNA FASTA files. Default: site."
            ),
        ),
    ] = "site",
    sites: Annotated[Path | None, typer.Option("--sites", exists=True)] = None,
    sequences: Annotated[Path | None, typer.Option("--sequences", exists=True)] = None,
    positive_fasta: Annotated[
        Path | None,
        typer.Option(
            "--positive-fasta",
            exists=True,
            help="Positive-group complete RNA FASTA for --motif-mode rna.",
        ),
    ] = None,
    control_fasta: Annotated[
        Path | None,
        typer.Option(
            "--control-fasta",
            exists=True,
            help="Control-group complete RNA FASTA for --motif-mode rna.",
        ),
    ] = None,
    motif_annotations: Annotated[
        Path | None,
        typer.Option(
            "--motif-annotations",
            exists=True,
            help=(
                "Optional RNA annotation TSV for --motif-mode rna. Required columns are "
                "label and sequence_id; optional columns are rna_id, rna_name and rna_type."
            ),
        ),
    ] = None,
    workflow: Annotated[str | None, typer.Option("--workflow")] = None,
    species: Annotated[str | None, typer.Option("--species")] = None,
    cohort: Annotated[
        str | None,
        typer.Option(
            "--group",
            "--cohort",
            help="Select a result group. Required for motif extraction from multi-group results.",
        ),
    ] = None,
    flank: Annotated[
        int,
        typer.Option(
            "--flank",
            min=MIN_MOTIF_FLANK,
            max=MAX_MOTIF_FLANK,
            help=(
                f"Result-linked extraction bases per side (default: {DEFAULT_MOTIF_FLANK}). "
                "Scoring uses a fixed 51-nt window."
            ),
        ),
    ] = DEFAULT_MOTIF_FLANK,
    max_per_label: Annotated[
        int,
        typer.Option(
            "--max-per-label",
            min=5,
            max=DEFAULT_MOTIF_MAX_PER_LABEL,
            help=(
                "Result-linked extraction cap per label before filtering "
                f"(default: {DEFAULT_MOTIF_MAX_PER_LABEL})."
            ),
        ),
    ] = DEFAULT_MOTIF_MAX_PER_LABEL,
    reference_cache: Annotated[
        Path | None,
        typer.Option("--reference-cache", help="Reuse a genome FAI cache for motif extraction."),
    ] = None,
    motif_methods: Annotated[
        str,
        typer.Option(
            "--motif-methods",
            help="Comma-separated AME, FIMO and STREME methods (default: ame,fimo,streme).",
        ),
    ] = ",".join(DEFAULT_MOTIF_METHODS),
    motif_resource_directory: Annotated[
        Path | None,
        typer.Option(
            "--motif-resource-dir",
            help=(
                "Explicit Motif library directory. It overrides a prepared CISBP-RNA "
                "cache. AME/FIMO require a library; STREME-only does not."
            ),
        ),
    ] = None,
    blast_task: Annotated[
        Literal["blastn-short", "blastn"],
        typer.Option(
            "--blast-task",
            help=(
                "Use blastn-short for short queries or blastn for standard searches "
                "(default: blastn-short)."
            ),
        ),
    ] = BlastOptions.task,
    evalue: Annotated[
        float,
        typer.Option(
            "--evalue",
            min=1e-20,
            max=100,
            help=(
                f"Maximum expectation value for BLAST hits "
                f"(default: {BlastOptions.evalue:g}; range: 1e-20 to 100)."
            ),
        ),
    ] = BlastOptions.evalue,
    dry_run: Annotated[
        bool,
        typer.Option(
            "--dry-run",
            help=(
                "Write only config.json and effective.json without preparing inputs or "
                "running a tool. Remove this flag with the same paths to execute the "
                "reviewed request."
            ),
        ),
    ] = False,
    plan_dir: Annotated[
        Path | None,
        typer.Option(
            "--plan-dir",
            help=("Directory for config.json and effective.json (default: <--out>/.plan)."),
        ),
    ] = None,
) -> None:
    """Run BLAST, secondary-structure or motif analysis from a result or FASTA."""
    selected = sum((blast, secondary_structure, motif))
    if selected != 1:
        raise typer.BadParameter("select exactly one of --blast, --secondary-structure or --motif")
    _check_tool_options(ctx)
    mode: Literal["blast", "secondary-structure", "motif"] = (
        "blast" if blast else "secondary-structure" if secondary_structure else "motif"
    )
    selected_config = ToolConfig(
        output_dir=output_dir,
        plan_dir=plan_dir,
        mode=mode,
        motif_mode=motif_mode if motif else None,
        execute=not dry_run,
        result_dir=result_dir,
        site_result=site_result,
        rna_id=rna_id,
        rna_name=rna_name,
        interval=interval,
        sequence_scope=sequence_scope,
        query=query,
        target_fasta=target_fasta,
        sites=sites,
        sequences=sequences,
        positive_fasta=positive_fasta,
        control_fasta=control_fasta,
        motif_annotations=motif_annotations,
        workflow=workflow,
        species=species,
        cohort=cohort,
        flank=flank,
        max_per_label=max_per_label,
        reference_cache=reference_cache,
        methods=list(_motif_methods(motif_methods)) if motif else list(DEFAULT_MOTIF_METHODS),
        motif_resource_directory=motif_resource_directory,
        blast_task=blast_task,
        evalue=evalue,
    )
    operation = OperationPlan.build(
        "tool",
        selected_config.plan_dir or selected_config.output_dir / ".plan",
        selected_config.model_dump(mode="json"),
        {
            "execute": selected_config.execute,
            "mode": selected_config.mode,
            "output_dir": str(selected_config.output_dir),
        },
    )
    operation.materialize()
    if not selected_config.execute:
        typer.echo(json.dumps(operation.as_dict(), indent=2))
        return
    runtime = _runtime(project_root)
    target: str | Path | None = selected_config.target_fasta
    with ExitStack() as stack:
        if selected_config.result_dir is not None and selected_config.mode != "motif":
            repository = ResultRepository(selected_config.result_dir, runtime=runtime)
            fasta = repository.fasta(
                rna_id=selected_config.rna_id,
                rna_name=selected_config.rna_name,
                group=selected_config.cohort,
                interval=selected_config.interval,
                scope=selected_config.sequence_scope,
            )
            temporary_target = stack.enter_context(
                tempfile.TemporaryDirectory(prefix="glycornascout-tool-target-")
            )
            target = Path(temporary_target) / "selected-target.fa"
            write_text_atomic(
                target,
                fasta,
                error_type=ToolError,
                context="selected tool target",
            )
        if selected_config.mode == "blast":
            if query is None or target is None:
                raise typer.BadParameter(
                    "--blast requires --query and --target or a selectable result"
                )
            from glycornascout.tools import BlastTool

            result = BlastTool(runtime).run(
                query=selected_config.query or query,
                target=target,
                output_dir=selected_config.output_dir,
                options=BlastOptions(
                    task=selected_config.blast_task,
                    evalue=selected_config.evalue,
                ),
            )
        elif selected_config.mode == "secondary-structure":
            if query is None or target is None:
                raise typer.BadParameter(
                    "--secondary-structure requires --query and --target or a selectable result"
                )
            from glycornascout.tools import SecondaryStructureTool

            result = SecondaryStructureTool(runtime).run(
                query=selected_config.query or query,
                target=target,
                output_dir=selected_config.output_dir,
            )
        else:
            motif_result = selected_config.site_result or selected_config.result_dir
            preparation = None
            with tempfile.TemporaryDirectory(
                prefix="glycornascout-motif-preparation-"
            ) as temporary:
                staging = Path(temporary)
                materialized_inputs = None
                if motif_result is not None:
                    from glycornascout.site_evidence import prepare_site_motif_inputs

                    preparation = prepare_site_motif_inputs(
                        motif_result,
                        runtime=runtime,
                        output_dir=staging / "preparation",
                        cohort=selected_config.cohort,
                        flank=selected_config.flank,
                        max_per_label=selected_config.max_per_label,
                        reference_cache=selected_config.reference_cache,
                    )
                    workflow = preparation.workflow
                    species = preparation.species
                    sequences = preparation.sequences
                    sites = preparation.sites
                    materialized_inputs = _read_motif_preparation(staging / "preparation")
                if selected_config.motif_mode == "site" and (
                    workflow is None or species is None or sites is None or sequences is None
                ):
                    raise typer.BadParameter(
                        "--motif-mode site requires --site-result or "
                        "--workflow, --species, --sequences and --sites"
                    )
                if selected_config.motif_mode == "rna" and (
                    species is None or positive_fasta is None or control_fasta is None
                ):
                    raise typer.BadParameter(
                        "--motif-mode rna requires --species, --positive-fasta and --control-fasta"
                    )
                assert species is not None
                from glycornascout.tools import MotifTool

                result = MotifTool(
                    runtime,
                    materialized_inputs=materialized_inputs,
                ).run(
                    motif_mode=selected_config.motif_mode or "site",
                    workflow=workflow,
                    species=species,
                    sequences=sequences,
                    sites=sites,
                    positive_fasta=positive_fasta,
                    control_fasta=control_fasta,
                    motif_annotations=motif_annotations,
                    output_dir=selected_config.output_dir,
                    methods=tuple(selected_config.methods),
                    resource_directory=selected_config.motif_resource_directory,
                )
            if preparation is not None:
                prepared_record = preparation.as_dict()
                for key in ("sequences", "sites"):
                    prepared_record[key] = str(
                        selected_config.output_dir / Path(str(prepared_record[key])).name
                    )
                if "summary" in prepared_record:
                    prepared_record["summary"] = str(
                        selected_config.output_dir
                        / "inputs"
                        / Path(str(prepared_record["summary"])).name
                    )
                result = dict(result, input_preparation=prepared_record)
    typer.echo(json.dumps(public_native_record(result), indent=2, default=str))


def _was_supplied(ctx: typer.Context, name: str) -> bool:
    source = ctx.get_parameter_source(name)
    return source is not None and source.name == "COMMANDLINE"


def _check_tool_options(ctx: typer.Context) -> None:
    """Validate input forms before resolving the runtime or creating files."""
    values = ctx.params
    explicit = {name for name in values if _was_supplied(ctx, name)}
    result_selectors = {"rna_id", "rna_name", "interval", "sequence_scope"}
    extraction = {"cohort", "flank", "max_per_label", "reference_cache"}
    site_inputs = {"workflow", "sites", "sequences"}
    rna_inputs = {"positive_fasta", "control_fasta", "motif_annotations"}
    blast_options = {"blast_task", "evalue"}
    motif_options = {"motif_methods", "motif_resource_directory", "site_result"}
    if values["motif"]:
        if values["result_dir"] is not None and values["site_result"] is not None:
            raise typer.BadParameter("choose either --site-result or --result")
        uses_result = values["result_dir"] is not None or values["site_result"] is not None
        common_forbidden = result_selectors | {"query", "target_fasta"} | blast_options
        if values["motif_mode"] == "site":
            allowed = extraction if uses_result else site_inputs | {"species"}
            forbidden = common_forbidden | ((extraction | site_inputs | rna_inputs) - allowed)
            if not uses_result and not all(values[name] for name in site_inputs | {"species"}):
                raise typer.BadParameter(
                    "--motif-mode site needs --site-result or "
                    "--workflow, --species, --sites and --sequences"
                )
        else:
            if uses_result:
                raise typer.BadParameter(
                    "--motif-mode rna does not accept --result or --site-result"
                )
            forbidden = common_forbidden | extraction | site_inputs | {"site_result"}
            if not all(values[name] for name in {"species", "positive_fasta", "control_fasta"}):
                raise typer.BadParameter(
                    "--motif-mode rna needs --species, --positive-fasta and --control-fasta"
                )
    else:
        if "motif_mode" in explicit:
            raise typer.BadParameter("--motif-mode requires --motif")
        uses_result = values["result_dir"] is not None
        forbidden = site_inputs | rna_inputs | motif_options | (extraction - {"cohort"})
        if not values["blast"]:
            forbidden |= blast_options
        if uses_result:
            forbidden.add("target_fasta")
            if not (values["rna_id"] or values["rna_name"]):
                raise typer.BadParameter("--result requires --rna-id or --rna-name")
        else:
            forbidden |= result_selectors | {"cohort"}
        if not values["query"] or not (uses_result or values["target_fasta"]):
            raise typer.BadParameter("provide --query and either --target or --result")
        if values["blast"]:
            BlastOptions(task=values["blast_task"], evalue=values["evalue"])
    if invalid := explicit & forbidden:
        names = [
            param.opts[0] for param in ctx.command.params if param.name in invalid and param.opts
        ]
        raise typer.BadParameter(
            "options do not apply to the selected input form: " + ", ".join(names)
        )


def main() -> None:
    """CLI entry point with stable error handling."""
    try:
        app()
    except GlycoRNAScoutError as error:
        typer.echo(f"Error: {error}", err=True)
        raise SystemExit(1) from None
