"""Adapters for the three validated downstream analysis tools."""

from __future__ import annotations

import importlib
import importlib.util
import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from typing import Any, Literal, cast

from glycornascout.catalog import get_workflow, workflow_by_id
from glycornascout.errors import ToolError
from glycornascout.runtime import RuntimePaths, activated_runtime, native_python

MOTIF_SPECIES = {
    "human": "Homo_sapiens",
    "mouse": "Mus_musculus",
    "rat": "Rattus_norvegicus",
    "zebrafish": "Danio_rerio",
    "fruit-fly": "Drosophila_melanogaster",
    "yeast": "Saccharomyces_cerevisiae",
    "arabidopsis": "Arabidopsis_thaliana",
}
AME_TEXT_COLUMNS = (
    "rank",
    "motif_DB",
    "motif_ID",
    "motif_alt_ID",
    "consensus",
    "p-value",
    "adj_p-value",
    "E-value",
    "tests",
    "FASTA_max",
    "pos",
    "neg",
    "PWM_min",
    "TP",
    "%TP",
    "FP",
    "%FP",
)


def _write_request(directory: Path, payload: dict[str, object]) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "request.json"
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path


def _read_text_or_path(value: str | Path) -> str:
    path = Path(value).expanduser()
    if path.is_file():
        return path.read_text(encoding="utf-8")
    return str(value)


def _ensure_ame_header(path: Path) -> None:
    """Normalize MEME AME text output to its documented 17-column table."""
    text = path.read_text(encoding="utf-8")
    if not text.strip():
        raise ToolError(f"AME result table is empty: {path}")
    first = next(line for line in text.splitlines() if line.strip())
    if first.split("\t")[:3] == ["rank", "motif_DB", "motif_ID"]:
        return
    path.write_text("\t".join(AME_TEXT_COLUMNS) + "\n" + text, encoding="utf-8")


def _native_motif_module() -> ModuleType:
    """Load an isolated native motif module so compatibility hooks stay task-local."""
    package = importlib.import_module("glycoserver")
    package_file = getattr(package, "__file__", None)
    if not package_file:
        return importlib.import_module("glycoserver.motif_analysis")
    path = Path(cast(str, package_file)).with_name("motif_analysis.py")
    spec = importlib.util.spec_from_file_location(
        "glycornascout_native_motif_analysis",
        path,
    )
    if spec is None or spec.loader is None:
        raise ToolError(f"Could not load native motif analysis module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@dataclass(frozen=True)
class BlastOptions:
    """BLASTN settings exposed by the validated Web tool."""

    task: Literal["blastn-short", "blastn"] = "blastn-short"
    evalue: float = 10.0


class BlastTool:
    """Run the validated nucleotide BLASTN subject search."""

    def __init__(self, runtime: RuntimePaths) -> None:
        self.runtime = runtime

    def run(
        self,
        *,
        query: str | Path,
        target: str | Path,
        output_dir: str | Path,
        options: BlastOptions | None = None,
    ) -> dict[str, object]:
        """Run BLAST and return the parsed result."""
        settings = options or BlastOptions()
        directory = Path(output_dir).expanduser().resolve()
        _write_request(
            directory,
            {
                "query": _read_text_or_path(query),
                "target": _read_text_or_path(target),
                "task": settings.task,
                "evalue": settings.evalue,
            },
        )
        binary = self.runtime.binary("blastn")
        if binary is None:
            raise ToolError("blastn is not available in the active environment")
        try:
            with activated_runtime(self.runtime):
                from glycoserver.blast_analysis import run_analysis

                return cast(dict[str, object], run_analysis(directory, binary))
        except Exception as error:
            raise ToolError(f"BLAST analysis failed: {error}") from error


class SecondaryStructureTool:
    """Run RNAfold, RNAforester and RNAdistance through the validated Web implementation."""

    def __init__(self, runtime: RuntimePaths) -> None:
        self.runtime = runtime

    def run(
        self,
        *,
        query: str | Path,
        target: str | Path,
        output_dir: str | Path,
        update: Callable[..., None] | None = None,
    ) -> dict[str, object]:
        """Predict structures, align them and calculate structural distances."""
        directory = Path(output_dir).expanduser().resolve()
        _write_request(
            directory,
            {
                "query": _read_text_or_path(query),
                "target": _read_text_or_path(target),
            },
        )
        callback = update or (lambda **_: None)
        try:
            with activated_runtime(self.runtime), native_python(self.runtime):
                from glycoserver.secondary_analysis import run_analysis

                return cast(dict[str, object], run_analysis(directory, callback))
        except Exception as error:
            raise ToolError(f"Secondary-structure analysis failed: {error}") from error


class MotifTool:
    """Run AME, FIMO and STREME on a site-level sequence/site design."""

    def __init__(self, runtime: RuntimePaths) -> None:
        self.runtime = runtime

    def run(
        self,
        *,
        workflow: str,
        species: str,
        sequences: str | Path,
        sites: str | Path,
        output_dir: str | Path,
        methods: tuple[str, ...] = ("ame", "fimo", "streme"),
        resource_directory: str | Path | None = None,
        update: Callable[..., None] | None = None,
    ) -> dict[str, object]:
        """Run motif analysis while preserving the native positive/control design."""
        if get_workflow(workflow).route != "site":
            raise ToolError(f"Motif analysis requires {workflow_by_id('cell21').name}")
        selected = tuple(method.casefold() for method in methods)
        if not selected or any(method not in {"ame", "fimo", "streme"} for method in selected):
            raise ToolError("Motif methods must be a non-empty subset of ame, fimo, streme")
        if species not in MOTIF_SPECIES:
            raise ToolError(
                "Motif resources cover the seven registered species: "
                + ", ".join(sorted(MOTIF_SPECIES))
            )
        directory = Path(output_dir).expanduser().resolve()
        directory.mkdir(parents=True, exist_ok=True)
        sequence_path = Path(sequences).expanduser().resolve()
        site_path = Path(sites).expanduser().resolve()
        if not sequence_path.is_file() or not site_path.is_file():
            raise ToolError("Motif analysis requires existing sequences FASTA and sites TSV files")
        (directory / "sequences.fasta").write_text(
            sequence_path.read_text(encoding="utf-8"), encoding="utf-8"
        )
        (directory / "sites.tsv").write_text(
            site_path.read_text(encoding="utf-8"), encoding="utf-8"
        )
        _write_request(
            directory,
            {"species": MOTIF_SPECIES[species], "methods": list(selected)},
        )
        resource = (
            Path(resource_directory or self.runtime.runtime_directory / "motif-resources")
            .expanduser()
            .resolve()
        )
        if not resource.is_dir():
            raise ToolError(
                "Motif resources are unavailable. Run scripts/prepare-motif-tool.py "
                "in the native Web server runtime."
            )
        callback = update or (lambda **_: None)
        try:
            with activated_runtime(self.runtime):
                module = _native_motif_module()
                native_module = cast(Any, module)
                native_parse_ame = native_module.__dict__.get("parse_ame")
                if native_parse_ame is not None:

                    def parse_ame(
                        path: Path,
                        motifs: dict[str, object],
                    ) -> list[dict[str, object]]:
                        _ensure_ame_header(path)
                        return cast(
                            list[dict[str, object]],
                            native_parse_ame(path, motifs),
                        )

                    native_module.parse_ame = parse_ame
                return cast(
                    dict[str, object],
                    native_module.run_analysis(directory, resource, callback),
                )
        except Exception as error:
            raise ToolError(f"Motif analysis failed: {error}") from error
