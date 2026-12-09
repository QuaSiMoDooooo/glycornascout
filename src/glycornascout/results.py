"""Stable access to candidate records and RNA sequences in a result directory."""

from __future__ import annotations

import csv
import json
import shutil
from collections import Counter
from collections.abc import Callable, Iterator
from contextlib import suppress
from pathlib import Path
from typing import Any, Literal, cast

import yaml

from glycornascout.catalog import workflow_by_id
from glycornascout.errors import ConfigurationError, ResultError
from glycornascout.runtime import RuntimePaths, activated_runtime

PublicTable = Literal["candidates", "evidence", "samples", "alignment"]
PublicArtifact = Literal["annotations", "distribution", "reproduction", "native"]


class ResultRepository:
    """Read candidates, annotations and exact RNA sequences without changing results."""

    def __init__(
        self,
        result_directory: str | Path,
        *,
        runtime: RuntimePaths | None = None,
    ) -> None:
        self.root = Path(result_directory).expanduser().resolve()
        self.runtime = runtime
        self.result_dir = self.root / "analysis/result"
        self.candidates_path = self.result_dir / "candidates.tsv"
        self.annotations_path = self.result_dir / "candidate-annotations.json"
        if not self.candidates_path.is_file():
            raise ResultError(f"Candidates table does not exist: {self.candidates_path}")

    @classmethod
    def from_job(cls, runtime_jobs: str | Path, job_id: str) -> ResultRepository:
        """Resolve a Web runtime job directory."""
        return cls(Path(runtime_jobs) / job_id)

    def candidates(self) -> list[dict[str, str]]:
        """Read the candidate table as a list of dictionaries."""
        return list(self._candidate_rows())

    def _candidate_rows(self) -> Iterator[dict[str, str]]:
        try:
            with self.candidates_path.open(encoding="utf-8", newline="") as stream:
                yield from csv.DictReader(stream, delimiter="\t")
        except (OSError, UnicodeError, csv.Error) as error:
            raise ResultError(f"Could not read candidates table: {error}") from error

    def annotations(self) -> dict[str, Any]:
        """Read candidate annotations when the workflow produced them."""
        if not self.annotations_path.is_file():
            return {}
        try:
            payload = json.loads(self.annotations_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise ResultError(f"Could not read candidate annotations: {error}") from error
        candidates = payload.get("candidates") if isinstance(payload, dict) else None
        return candidates if isinstance(candidates, dict) else {}

    def _configuration(self) -> dict[str, Any]:
        path = self.root / "config.yaml"
        if not path.is_file():
            raise ResultError(f"Saved task configuration does not exist: {path}")
        try:
            payload = yaml.safe_load(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, yaml.YAMLError) as error:
            raise ResultError(f"Could not read saved task design: {error}") from error
        if not isinstance(payload, dict):
            raise ResultError("Saved task configuration is not a YAML mapping")
        return payload

    def design(self) -> dict[str, Any]:
        """Return the saved Web design from a task directory."""
        design = self._configuration().get("web_design")
        if not isinstance(design, dict):
            raise ResultError("Saved task configuration has no web_design object")
        return design

    def sections(self) -> dict[str, Any]:
        """Return the Web result sections for a saved task using its native runtime."""
        if self.runtime is None:
            raise ResultError("The native runtime is required to resolve result sections")
        with activated_runtime(self.runtime):
            from glycoserver.result_sections import payload

            design = self.design()
            sections = cast(dict[str, Any], payload({"design": design}, self.root))
            if design.get("pipeline_id") == "cell24" and sections.get("evidence") is not None:
                _, groups = self._cell24_reference_counts(design)
                sections["evidence"]["rna_candidates_by_group"] = groups
            return sections

    def _cell24_reference_counts(
        self, design: dict[str, Any]
    ) -> tuple[list[dict[str, Any]], dict[str, int]]:
        from glycoserver.cell24_results import reference_groups
        from glycoserver.result_annotations import annotate_summaries, annotations_for_display
        from glycoserver.result_groups import evidence_groups
        from glycoserver.rna_views import rna_summaries

        grouping = evidence_groups(design)
        group_names = grouping.groups
        path = self.result_dir / "evidence.tsv"
        with path.open(encoding="utf-8", newline="") as stream:
            evidence = (
                entry
                for row in csv.DictReader(stream, delimiter="\t")
                for entry in grouping.project_many(row)
            )
            rows = rna_summaries(
                self.candidates(),
                evidence,
                group_names,
                site_route=False,
                rna_route=True,
                public_groups=True,
            )
        annotate_summaries(
            self.root, design, rows, annotations=annotations_for_display(self.root, design)
        )
        parents = reference_groups(rows).values()
        categories = Counter(items[0]["rna_type"] for items in parents)
        groups = {
            group: sum(
                any(item["site_counts"].get(group, 0) > 0 for item in items) for items in parents
            )
            for group in group_names
        }
        return [
            {"name": name, "value": count}
            for name, count in sorted(categories.items(), key=lambda pair: (-pair[1], pair[0]))
        ], groups

    def distribution(self) -> dict[str, Any]:
        """Read candidate-associated native counts with their units and status."""
        if self.runtime is None:
            raise ResultError("The native runtime is required to resolve quantification")
        with activated_runtime(self.runtime):
            from glycoserver.public_results import public_json_document
            from glycoserver.result_distributions import METRICS, load_distribution

            design = self.design()
            categories = None
            if design.get("pipeline_id") == "cell24" and "samples" in design:
                categories, _ = self._cell24_reference_counts(design)
            try:
                data = load_distribution(self.root, design)
            except (OSError, ValueError, KeyError, TypeError):
                unit, title = METRICS.get(
                    design.get("pipeline_id"), ("assigned_counts", "Assigned counts")
                )
                data = {
                    "aligned_read_status": "unavailable",
                    "aligned_read_categories": [],
                    "aligned_read_unit": unit,
                    "aligned_read_title": title,
                }
            if categories is not None:
                data = dict(data, final_rna_categories=categories)
            return cast(
                dict[str, Any],
                public_json_document(
                    {
                        key: value
                        for key, value in data.items()
                        if key not in {"input_signature", "sample_support"}
                    }
                ),
            )

    def reproduction(self) -> dict[str, Any]:
        """Return recorded effective settings and task-local reproduction files."""
        design = self.design()
        parameters = self._configuration().get("parameters") or {}
        groups = sorted(self.root.glob("analysis/groups/*/config.yaml"))
        paths = [
            self.root / name
            for name in (
                "config.yaml",
                "task-binding.json",
                "glycornascout-run.json",
                "reference-build.json",
                "reference-source-binding.json",
            )
        ]
        workflow_id = design.get("pipeline_id")
        data = {
            "workflow": workflow_id,
            "species": design.get("species"),
            "assembly": design.get("assembly"),
            "analysis_parameters": design.get("analysis_parameters")
            or parameters.get("web_parameters")
            or {},
            "comparison_plan": design.get("comparison_plan", []),
            "records": [
                path.relative_to(self.root).as_posix()
                for path in [*paths, *groups]
                if path.is_file()
            ],
        }
        if isinstance(workflow_id, str):
            with suppress(ConfigurationError):
                data["workflow_name"] = workflow_by_id(workflow_id).name
        if "target_rna_types" in design:
            data["target_rna_types"] = design["target_rna_types"]
        return data

    def export_artifact(self, name: PublicArtifact, destination: str | Path) -> Path:
        """Write public annotation/quantification, reproduction, or native results."""
        output = Path(destination).expanduser().resolve()
        if name == "reproduction":
            data = self.reproduction()
        else:
            if self.runtime is None:
                raise ResultError("The native runtime is required to export this artifact")
            if name == "distribution":
                data = self.distribution()
            else:
                with activated_runtime(self.runtime):
                    if name == "native":
                        from glycoserver.public_results import public_native_archive

                        archive = self.result_dir / "native-results.tar.gz"
                        if not archive.is_file():
                            raise ResultError("The saved native result archive is unavailable")
                        projected = public_native_archive(archive, self.candidates_path)
                        with (
                            projected if projected is not None else archive.open("rb") as source,
                            output.open("xb") as target,
                        ):
                            shutil.copyfileobj(source, target)
                        return output
                    if name != "annotations":
                        raise ResultError(f"Unknown result artifact: {name}")
                    from glycoserver.public_results import public_annotation_document
                    from glycoserver.result_annotations import load_annotations

                    data = public_annotation_document(load_annotations(self.root, self.design()))
        with output.open("x", encoding="utf-8", newline="\n") as target:
            json.dump(data, target, ensure_ascii=False, indent=2, allow_nan=False)
            target.write("\n")
        return output

    def export_table(
        self,
        name: PublicTable,
        destination: str | Path,
    ) -> Path:
        """Export a public TSV without replacing any saved native output."""
        if self.runtime is None:
            raise ResultError("The native runtime is required to export public tables")
        output = Path(destination).expanduser().resolve()
        design = self.design()
        with activated_runtime(self.runtime):
            if name in {"candidates", "evidence"}:
                from glycoserver.public_results import public_result_table

                with (
                    public_result_table(self.root, design, name + ".tsv") as source,
                    output.open("xb") as target,
                ):
                    shutil.copyfileobj(source, target)
            else:
                if name == "samples":
                    from glycoserver.result_sections import samples_tsv

                    text = samples_tsv({"design": design}, self.root)
                elif name == "alignment":
                    from glycoserver.result_alignment import alignment_tsv, payload

                    alignment = payload(self.root, design)
                    text = alignment_tsv(alignment) if alignment is not None else None
                else:
                    raise ResultError(f"Unknown public table: {name}")
                if text is None:
                    raise ResultError(f"The saved task does not provide a {name} table")
                with output.open("x", encoding="utf-8", newline="") as target:
                    target.write(text)
        return output

    def _result_group_keys(self, group: str) -> set[str]:
        """Match the group used by Results rather than a native contrast label."""
        evidence = self.result_dir / "evidence.tsv"
        if not evidence.is_file():
            return set()
        if self.runtime is not None and (self.root / "config.yaml").is_file():
            with activated_runtime(self.runtime):
                from glycoserver.result_groups import evidence_groups

                project = evidence_groups(self.design()).project_many
                return self._keys_from_evidence(evidence, group, project)
        return self._keys_from_evidence(evidence, group, lambda row: [row])

    @staticmethod
    def _keys_from_evidence(
        path: Path, group: str, project: Callable[[dict[str, str]], list[dict[str, str]]]
    ) -> set[str]:
        result: set[str] = set()
        with path.open(encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                result.update(
                    entry["candidate_id"]
                    for entry in project(row)
                    if entry.get("group_id") == group and entry.get("candidate_id")
                )
        return result

    def find(
        self,
        *,
        rna_id: str | None = None,
        rna_name: str | None = None,
        group: str | None = None,
        interval: str | None = None,
        scope: Literal["candidate", "reference"] = "candidate",
    ) -> dict[str, str]:
        """Find one candidate by public RNA ID/name or native candidate ID."""
        if not rna_id and not rna_name:
            raise ResultError("Provide rna_id or rna_name")
        wanted_id = rna_id.casefold() if rna_id else ""
        wanted_name = rna_name.casefold() if rna_name else ""
        selected: dict[str, str] | None = None
        identity = None
        ambiguous = False
        count = 0
        annotations = self.annotations()
        aliases: dict[str, str] = {}
        group_keys = self._result_group_keys(group) if group is not None else set()
        for row in self._candidate_rows():
            key = row.get("candidate_id") or row.get("rna_id") or ""
            alias = ""
            if wanted_id.startswith("candidate-") and key:
                alias = aliases.setdefault(key, f"Candidate-{len(aliases) + 1:06d}")
            row_group = row.get("group_id") or row.get("cohort") or ""
            if group is not None and row_group != group and key not in group_keys:
                continue
            occurrence = row.get("annotation_locus") or ""
            if interval is not None and interval != occurrence:
                continue
            annotation = self._annotation(row, annotations)
            references = annotation.get("reference_ids") or []
            ids = {
                key,
                alias,
                row.get("rna_id", ""),
                row.get("reference_id", ""),
                *references,
            }
            names = {
                row.get("rna_name", ""),
                row.get("description", ""),
                row.get("gene_name", ""),
                annotation.get("rna_name", ""),
            }
            if wanted_id and wanted_id not in {value.casefold() for value in ids if value}:
                continue
            if wanted_name and wanted_name not in {value.casefold() for value in names if value}:
                continue
            sequence = row.get("sequence") or ""
            rna_identity = row.get("rna_id") or key or row.get("description") or ""
            current = (
                (references[0], "", "", occurrence)
                if scope == "reference" and references
                else (rna_identity, row_group, sequence, occurrence)
            )
            count += 1
            if selected is None:
                selected, identity = row, current
            elif current != identity:
                ambiguous = True
        if selected is None:
            selector = rna_id or rna_name
            raise ResultError(f"No candidate matched {selector!r}")
        if ambiguous:
            raise ResultError(
                f"Selector matched {count} candidates; specify a group or a candidate ID, "
                "or select the RNA occurrence by interval"
            )
        return selected

    def annotation(self, row: dict[str, str]) -> dict[str, Any]:
        """Return the matching annotation record for a candidate row."""
        return self._annotation(row, self.annotations())

    @staticmethod
    def _annotation(row: dict[str, str], annotations: dict[str, Any]) -> dict[str, Any]:
        for key in (row.get("rna_id"), row.get("candidate_id")):
            if key and key in annotations:
                value = annotations[key]
                return value if isinstance(value, dict) else {}
        return {}

    def sequence(
        self, row: dict[str, str], *, scope: Literal["candidate", "reference"] = "candidate"
    ) -> tuple[str, str]:
        """Return an exact candidate sequence and a public FASTA identifier."""
        sequence = row.get("sequence", "").strip().upper().replace("U", "T")
        identifier = row.get("rna_id") or row.get("candidate_id") or "candidate"
        if scope == "candidate" and sequence:
            return sequence, identifier
        if self.runtime is not None and (self.root / "config.yaml").is_file():
            try:
                with activated_runtime(self.runtime):
                    from glycoserver.literature_results import sequence_for

                    design = self.design()
                    if scope == "reference" and design["pipeline_id"] == "cell24":
                        from glycoserver.cell24_results import parent_sequence

                        references = self.annotation(row).get("reference_ids") or []
                        parent = (
                            parent_sequence(self.root, design, references[0])
                            if references
                            else None
                        )
                        if not parent:
                            raise ResultError(
                                "No complete RNA sequence is available for this candidate"
                            )
                        resolved, identifier = parent["sequence"], references[0]
                    else:
                        resolved, _source = sequence_for(self.root, design, row)
            except Exception as error:
                raise ResultError(f"Could not resolve the saved RNA sequence: {error}") from error
            if resolved:
                return resolved.upper().replace("U", "T"), identifier
        annotation = self.annotation(row)
        reference_id = next(iter(annotation.get("reference_ids", [])), "")
        raise ResultError(
            "This result row does not store an extractable sequence in candidates.tsv. "
            "Provide the native runtime and a task-bound reference to extract it"
            + (f" for {reference_id}." if reference_id else ".")
        )

    def fasta(
        self,
        *,
        rna_id: str | None = None,
        rna_name: str | None = None,
        group: str | None = None,
        interval: str | None = None,
        scope: Literal["candidate", "reference"] = "candidate",
    ) -> str:
        """Return one selected result sequence in FASTA format."""
        row = self.find(
            rna_id=rna_id, rna_name=rna_name, group=group, interval=interval, scope=scope
        )
        sequence, identifier = self.sequence(row, scope=scope)
        return f">{identifier}\n{sequence}\n"
