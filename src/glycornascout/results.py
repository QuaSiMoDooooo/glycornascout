"""Stable access to candidate records and RNA sequences in a result directory."""

from __future__ import annotations

import copy
import csv
import io
import json
import re
import tarfile
import tempfile
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping
from pathlib import Path
from typing import Any, BinaryIO, Literal, TextIO, cast

import yaml

from glycornascout.catalog import WGA
from glycornascout.errors import ResultError
from glycornascout.execution import (
    normalize_absolute_path,
    open_utf8_text,
    publish_stream_atomic,
    read_utf8_text,
    require_regular_file,
    write_text_atomic,
)
from glycornascout.result_annotation_compat import scoped_small_rna_count_compatibility
from glycornascout.result_contract import resolve_result_receipt
from glycornascout.result_schema import CANDIDATE_ID_PATTERN
from glycornascout.runtime import (
    RuntimePaths,
    activated_runtime,
    call_native_design_workflow,
    native_workflow_for_design,
    native_workflow_matches,
    public_field_name,
    public_native_identifier,
    public_native_label,
    public_native_record,
    workflow_parent_sequence,
    workflow_reference_groups,
)

PublicTable = Literal["candidates", "evidence", "samples", "alignment"]
PublicArtifact = Literal["annotations", "distribution", "reproduction", "native"]
ExportKind = Literal[
    "candidates",
    "evidence",
    "samples",
    "alignment",
    "annotations",
    "distribution",
    "reproduction",
    "native",
]


def export_public_result(
    repository: ResultRepository,
    name: ExportKind,
    destination: str | Path,
) -> Path:
    """Dispatch a public export without exposing repository method overloads."""
    if name == "candidates":
        return repository.export_table("candidates", destination)
    if name == "evidence":
        return repository.export_table("evidence", destination)
    if name == "samples":
        return repository.export_table("samples", destination)
    if name == "alignment":
        return repository.export_table("alignment", destination)
    if name == "annotations":
        return repository.export_artifact("annotations", destination)
    if name == "distribution":
        return repository.export_artifact("distribution", destination)
    if name == "reproduction":
        return repository.export_artifact("reproduction", destination)
    if name == "native":
        return repository.export_artifact("native", destination)
    raise ResultError(f"Unknown public export kind: {name}")


_FASTA_HEADER = re.compile(r"^(>\S+)(\s*)(.*)$")
_PRIVATE_ANNOTATION_FIELDS = {"source_sha256", "input_signature", "version"}
_PRIVATE_ANNOTATION_FIELD = re.compile(
    r"sha-?256|checksum|digest|hash|fingerprint|input_signature|pipeline_version|"
    r"workflow_revision|snapshot|reference_revision|contract_version|schema_version|"
    r"source_sha256|provenance",
    re.IGNORECASE,
)
_INTERNAL_CANDIDATE = re.compile(
    r"(?<![A-Za-z0-9])(?:SEQ|RNA|sequence|sha256)[_:-][A-Fa-f0-9]{16,64}(?![A-Za-z0-9])",
    re.IGNORECASE,
)
_PUBLIC_CANDIDATE = CANDIDATE_ID_PATTERN


def _public_annotation_aliases(
    records: dict[str, Any],
    candidate_aliases: Mapping[str, str] | None,
) -> dict[str, str]:
    """Map native annotation keys to the public candidate namespace once."""
    if records and all(_PUBLIC_CANDIDATE.fullmatch(str(key)) for key in records):
        return {str(key): str(key) for key in records}
    preferred = {str(key): str(value) for key, value in (candidate_aliases or {}).items()}
    aliases: dict[str, str] = {}
    used: set[str] = set()
    next_index = 1
    for key, raw_annotation in records.items():
        annotation = raw_annotation if isinstance(raw_annotation, dict) else {}
        reference_ids = annotation.get("reference_ids")
        reference_values = (
            [str(value) for value in reference_ids if value]
            if isinstance(reference_ids, list)
            else []
        )
        public_id = next(
            (
                preferred[value]
                for value in (
                    *(
                        str(key),
                        str(annotation.get("candidate_id") or ""),
                        str(annotation.get("rna_id") or ""),
                    ),
                    *reference_values,
                )
                if value and value in preferred
            ),
            "",
        )
        if not public_id and candidate_aliases is not None:
            raise ResultError(
                "Candidate annotations contain an identifier absent from the candidate contract"
            )
        if public_id and public_id in used and candidate_aliases is not None:
            raise ResultError("Candidate annotations map multiple records to one public candidate")
        while not public_id or public_id in used:
            public_id = f"Candidate-{next_index:06d}"
            next_index += 1
        aliases[str(key)] = public_id
        used.add(public_id)
    return aliases


def _public_annotation_value(
    value: Any,
    aliases: dict[str, str],
) -> Any:
    """Remove private metadata and replace generated candidate IDs recursively."""
    if isinstance(value, dict):
        return {
            str(key): _public_annotation_value(item, aliases)
            for key, item in value.items()
            if not _PRIVATE_ANNOTATION_FIELD.search(str(key))
        }
    if isinstance(value, list):
        return [_public_annotation_value(item, aliases) for item in value]
    if isinstance(value, str):
        return _INTERNAL_CANDIDATE.sub(
            lambda match: aliases.get(match.group(), "Candidate"),
            value,
        )
    return value


def _public_annotation_payload(
    payload: dict[str, Any],
    candidate_aliases: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Project saved native annotations without requiring native runtime discovery."""
    raw_candidates = payload.get("candidates")
    if not isinstance(raw_candidates, dict):
        return {
            str(key): _public_annotation_value(item, {})
            for key, item in payload.items()
            if key not in _PRIVATE_ANNOTATION_FIELDS
            and not _PRIVATE_ANNOTATION_FIELD.search(str(key))
        }
    aliases = _public_annotation_aliases(raw_candidates, candidate_aliases)
    candidates: dict[str, Any] = {}
    for internal_id, raw_annotation in raw_candidates.items():
        public_id = aliases[str(internal_id)]
        annotation = _public_annotation_value(raw_annotation, aliases)
        if not isinstance(annotation, dict):
            annotation = {}
        annotation["rna_id"] = public_id
        annotation["candidate_id"] = public_id
        candidates[public_id] = annotation
    projected = {
        str(key): _public_annotation_value(value, aliases)
        for key, value in payload.items()
        if key != "candidates"
        and key not in _PRIVATE_ANNOTATION_FIELDS
        and not _PRIVATE_ANNOTATION_FIELD.search(str(key))
    }
    projected["candidates"] = candidates
    return projected


def _project_candidate_identifiers(
    value: Any,
    aliases: Mapping[str, str],
) -> Any:
    """Project candidate connection fields without changing scientific accessions."""
    if isinstance(value, dict):
        return {
            key: (
                aliases.get(item, item)
                if key in {"candidate_id", "candidate_ids"} and isinstance(item, str)
                else [
                    aliases.get(member, member) if isinstance(member, str) else member
                    for member in item
                ]
                if key == "candidate_ids" and isinstance(item, list)
                else _project_candidate_identifiers(item, aliases)
            )
            for key, item in value.items()
        }
    if isinstance(value, list):
        return [_project_candidate_identifiers(item, aliases) for item in value]
    return value


def _public_fasta_header(line: str) -> str:
    match = _FASTA_HEADER.match(line)
    if match is None:
        return line
    return public_native_identifier(match[1]) + match[2] + public_native_label(match[3])


def _write_public_tsv(
    source: Iterable[str],
    target: TextIO,
    *,
    delimiter: str = "\t",
    candidate_aliases: Mapping[str, str] | None = None,
    candidate_ids_only: bool = False,
) -> None:
    reader = csv.DictReader(source, delimiter=delimiter)
    writer = csv.DictWriter(
        target,
        fieldnames=[
            projected
            for key in reader.fieldnames or []
            if (projected := public_field_name(key)) is not None
        ],
        delimiter=delimiter,
        lineterminator="\n",
    )
    writer.writeheader()
    allowed_candidates = set(candidate_aliases or {}) | set((candidate_aliases or {}).values())
    for row in reader:
        projected = public_native_record(row)
        if isinstance(projected, dict) and candidate_aliases is not None:
            candidate_id = projected.get("candidate_id")
            if isinstance(candidate_id, str) and candidate_id in candidate_aliases:
                projected["candidate_id"] = candidate_aliases[candidate_id]
            if "candidate_id" not in row and projected.get("rna_id") in candidate_aliases:
                projected["rna_id"] = candidate_aliases[projected["rna_id"]]
        if (
            candidate_ids_only
            and isinstance(projected, dict)
            and projected.get("candidate_id") not in allowed_candidates
        ):
            continue
        writer.writerow(projected)


def _write_public_archive(source: BinaryIO, target: BinaryIO) -> None:
    # Project member names and FASTA headers without unpacking the scientific archive.
    with (
        tarfile.open(fileobj=source, mode="r:gz") as native,
        tarfile.open(fileobj=target, mode="w:gz") as exported,
    ):
        for member in native:
            public = copy.copy(member)
            public.name = public_native_identifier(member.name)
            if public.linkname:
                public.linkname = public_native_identifier(member.linkname)
            public.pax_headers = {
                key: value
                for key, value in member.pax_headers.items()
                if key not in {"path", "linkpath", "size"}
            }
            stream = native.extractfile(member) if member.isfile() else None
            suffix = Path(member.name).suffix.lower()
            if stream is None:
                exported.addfile(public)
                continue
            with stream:
                if suffix not in {
                    ".tsv",
                    ".csv",
                    ".json",
                    ".yaml",
                    ".yml",
                    ".fa",
                    ".fasta",
                    ".fna",
                    ".txt",
                    ".log",
                }:
                    exported.addfile(public, stream)
                    continue
                with tempfile.TemporaryFile(mode="w+b") as projected:
                    with io.TextIOWrapper(stream, encoding="utf-8", newline="") as text:
                        out = io.TextIOWrapper(projected, encoding="utf-8", newline="")
                        if suffix in {".tsv", ".csv"}:
                            _write_public_tsv(
                                text, out, delimiter="\t" if suffix == ".tsv" else ","
                            )
                        elif suffix == ".json":
                            json.dump(
                                public_native_record(json.load(text)), out, ensure_ascii=False
                            )
                            out.write("\n")
                        elif suffix in {".yaml", ".yml"}:
                            yaml.safe_dump(
                                public_native_record(yaml.safe_load(text)),
                                out,
                                allow_unicode=True,
                                sort_keys=False,
                            )
                        elif suffix in {".txt", ".log"}:
                            for line in text:
                                out.write(public_native_label(line))
                        else:
                            for line in text:
                                out.write(
                                    _public_fasta_header(line) if line.startswith(">") else line
                                )
                        out.flush()
                        out.detach()
                    public.size = projected.tell()
                    projected.seek(0)
                    exported.addfile(public, projected)


class ResultRepository:
    """Read candidates, annotations and exact RNA sequences without changing results."""

    def __init__(
        self,
        result_directory: str | Path,
        *,
        runtime: RuntimePaths | None = None,
        runtime_factory: Callable[[], RuntimePaths | None] | None = None,
        allow_internal_staging: bool = False,
    ) -> None:
        self.root = normalize_absolute_path(
            result_directory,
            error_type=ResultError,
            context="result directory",
        )
        self._allow_internal_staging = allow_internal_staging
        self._runtime = runtime
        self._runtime_factory = runtime_factory
        receipt = resolve_result_receipt(
            self.root,
            allow_internal_staging=allow_internal_staging,
        )
        self._receipt = receipt
        self.result_dir = receipt.directory
        self.candidates_path = self.result_dir / "candidates.tsv"
        self.annotations_path = self.result_dir / "candidate-annotations.json"
        require_regular_file(
            self.candidates_path,
            error_type=ResultError,
            context="candidates table",
        )
        (
            self._candidate_aliases,
            self._public_to_native,
            self._annotation_aliases,
        ) = self._build_candidate_aliases()

    @property
    def _validated_public_result(self) -> bool:
        """Return whether this repository was opened through a complete committed receipt."""
        return self._receipt.artifacts_validated and not self._receipt.legacy

    def _refresh_receipt(self) -> None:
        """Revalidate the committed artifact set before every public read."""
        current = resolve_result_receipt(
            self.root,
            allow_internal_staging=self._allow_internal_staging,
        )
        if (
            current.directory != self.result_dir
            or current.artifacts_validated != self._receipt.artifacts_validated
        ):
            raise ResultError("Committed result receipt changed after the repository was opened")
        self._receipt = current

    @property
    def runtime(self) -> RuntimePaths | None:
        """Resolve the native runtime only when a selected result operation needs it."""
        if self._runtime is None and self._runtime_factory is not None:
            self._runtime = self._runtime_factory()
            self._runtime_factory = None
        return self._runtime

    @runtime.setter
    def runtime(self, value: RuntimePaths | None) -> None:
        """Allow callers and legacy integrations to inject a resolved runtime."""
        self._runtime = value
        self._runtime_factory = None

    @classmethod
    def from_job(cls, runtime_jobs: str | Path, job_id: str) -> ResultRepository:
        """Resolve a Web runtime job directory."""
        return cls(Path(runtime_jobs) / job_id)

    def candidates(self) -> list[dict[str, str]]:
        """Read the candidate table as a list of dictionaries."""
        self._refresh_receipt()
        return [self._public_candidate_row(row) for row in self._candidate_rows()]

    def _candidate_rows(self) -> Iterator[dict[str, str]]:
        if hasattr(self, "_receipt"):
            self._refresh_receipt()
        try:
            with open_utf8_text(
                self.candidates_path,
                error_type=ResultError,
                context="candidates table",
                newline="",
            ) as stream:
                yield from csv.DictReader(stream, delimiter="\t")
        except (OSError, UnicodeError, csv.Error) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not read candidates table: {message}") from None

    @staticmethod
    def _candidate_key(row: dict[str, str], *, index: int) -> str:
        key = row.get("candidate_id") or row.get("rna_id") or ""
        if not key:
            raise ResultError(f"Candidate row {index} has no candidate identity")
        return key

    def _build_candidate_aliases(
        self,
    ) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
        rows = list(self._candidate_rows())
        native_ids = [self._candidate_key(row, index=index + 1) for index, row in enumerate(rows)]
        if len(set(native_ids)) != len(native_ids):
            raise ResultError("Candidate table repeats a candidate identity")
        if native_ids and all(_PUBLIC_CANDIDATE.fullmatch(value) for value in native_ids):
            expected = [f"Candidate-{index:06d}" for index in range(1, len(native_ids) + 1)]
            if native_ids != expected:
                raise ResultError("Public candidate namespace is not contiguous")
            aliases = {value: value for value in native_ids}
        else:
            aliases = {value: f"Candidate-{index:06d}" for index, value in enumerate(native_ids, 1)}
        annotation_aliases = dict(aliases)
        rna_ids = [
            row.get("rna_id", "")
            for row in rows
            if row.get("rna_id") and row.get("rna_id") not in aliases
        ]
        rna_id_counts = Counter(rna_ids)
        for row in rows:
            rna_id = row.get("rna_id", "")
            if rna_id and rna_id_counts[rna_id] == 1:
                annotation_aliases[rna_id] = aliases[self._candidate_key(row, index=1)]
        return aliases, {public: native for native, public in aliases.items()}, annotation_aliases

    def _public_candidate_id(self, row: dict[str, str]) -> str:
        candidate_id = row.get("candidate_id") or row.get("rna_id") or ""
        if _PUBLIC_CANDIDATE.fullmatch(candidate_id):
            return candidate_id
        return self._candidate_aliases[self._candidate_key(row, index=1)]

    def _public_candidate_row(self, row: dict[str, str]) -> dict[str, str]:
        projected = cast(dict[str, str], public_native_record(row))
        projected["candidate_id"] = self._public_candidate_id(row)
        if "candidate_id" not in row and row.get("rna_id") in self._candidate_aliases:
            projected["rna_id"] = projected["candidate_id"]
        return projected

    def _requires_native_table_projection(self) -> bool:
        """Return whether saved candidate data still contains native identifiers."""
        if self._validated_public_result:
            return False
        try:
            with open_utf8_text(
                self.candidates_path,
                error_type=ResultError,
                context="candidates table",
                newline="",
            ) as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                if any(
                    _PRIVATE_ANNOTATION_FIELD.search(field) or public_field_name(field) != field
                    for field in reader.fieldnames or []
                ):
                    return True
                for row in reader:
                    if any(
                        _PRIVATE_ANNOTATION_FIELD.search(str(key))
                        or _INTERNAL_CANDIDATE.search(str(value))
                        for key, value in row.items()
                    ):
                        return True
                return False
        except (OSError, UnicodeError, csv.Error) as error:
            message = public_native_label(str(error))
            raise ResultError(
                f"Could not inspect candidates table for public projection: {message}"
            ) from None

    def annotations(self) -> dict[str, Any]:
        """Read candidate annotations when the workflow produced them."""
        self._refresh_receipt()
        payload = _public_annotation_payload(
            self._annotation_payload(),
            self._annotation_aliases,
        )
        records = payload.get("candidates")
        return cast(
            dict[str, Any],
            public_native_record(records if isinstance(records, dict) else {}),
        )

    def _annotation_payload(self) -> dict[str, Any]:
        if hasattr(self, "_receipt"):
            self._refresh_receipt()
        if not self.annotations_path.is_file():
            return {}
        try:
            payload = json.loads(
                read_utf8_text(
                    self.annotations_path,
                    error_type=ResultError,
                    context="candidate annotations",
                )
            )
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not read candidate annotations: {message}") from None
        if not isinstance(payload, dict):
            raise ResultError("Candidate annotations are not a JSON object")
        return payload

    def _annotations(self) -> dict[str, Any]:
        payload = self._annotation_payload()
        candidates = payload.get("candidates") if isinstance(payload, dict) else None
        return candidates if isinstance(candidates, dict) else {}

    def _configuration(self) -> dict[str, Any]:
        path = self.root / "config.yaml"
        if not path.is_file():
            raise ResultError(f"Saved task configuration does not exist: {path}")
        try:
            payload = yaml.safe_load(
                read_utf8_text(
                    path,
                    error_type=ResultError,
                    context="saved task configuration",
                )
            )
        except (OSError, UnicodeError, yaml.YAMLError) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not read saved task design: {message}") from None
        if not isinstance(payload, dict):
            raise ResultError("Saved task configuration is not a YAML mapping")
        return payload

    def design(self) -> dict[str, Any]:
        """Return the saved design with public workflow identifiers."""
        return cast(dict[str, Any], public_native_record(self._native_design()))

    def _native_design(self) -> dict[str, Any]:
        design = self._configuration().get("web_design")
        if not isinstance(design, dict):
            raise ResultError("Saved task configuration has no web_design object")
        return design

    def sections(self) -> dict[str, Any]:
        """Return the Web result sections for a saved task using its native runtime."""
        if self._validated_public_result:
            self._refresh_receipt()
            path = self.result_dir / "result-sections.json"
            if not path.is_file():
                raise ResultError("Committed result does not include sealed result sections")
            return self._read_public_json(path, context="sealed result sections")
        if self.runtime is None:
            raise ResultError("The native runtime is required to resolve result sections")
        with activated_runtime(self.runtime):
            from glycoserver.result_sections import payload

            design = self._native_design()
            sections = cast(dict[str, Any], payload({"design": design}, self.root))
            if native_workflow_matches(design, WGA) and sections.get("evidence") is not None:
                _, groups = self._wga_reference_counts(design)
                sections["evidence"]["rna_candidates_by_group"] = groups
            projected = public_native_record(sections)
            return cast(
                dict[str, Any],
                _project_candidate_identifiers(projected, self._candidate_aliases),
            )

    def _wga_reference_counts(
        self, design: dict[str, Any]
    ) -> tuple[list[dict[str, Any]], dict[str, int]]:
        from glycoserver.result_annotations import annotate_summaries, annotations_for_display
        from glycoserver.result_groups import evidence_groups
        from glycoserver.rna_views import rna_summaries

        grouping = evidence_groups(design)
        group_names = grouping.groups
        path = self.result_dir / "evidence.tsv"
        try:
            with open_utf8_text(
                path,
                error_type=ResultError,
                context="evidence table",
                newline="",
            ) as stream:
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
        except (OSError, UnicodeError, csv.Error) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not read evidence table: {message}") from None
        annotate_summaries(
            self.root, design, rows, annotations=annotations_for_display(self.root, design)
        )
        parents = workflow_reference_groups(WGA, rows).values()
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
        if self._validated_public_result:
            self._refresh_receipt()
            path = self.result_dir / "rna-distribution.json"
            if not path.is_file():
                raise ResultError("Committed result does not include a sealed RNA distribution")
            return self._read_public_json(path, context="sealed RNA distribution")
        if self.runtime is None:
            raise ResultError("The native runtime is required to resolve quantification")
        with activated_runtime(self.runtime):
            from glycoserver.public_results import public_json_document
            from glycoserver.result_distributions import METRICS, load_distribution

            design = self._native_design()
            categories = None
            if native_workflow_matches(design, WGA) and "samples" in design:
                categories, _ = self._wga_reference_counts(design)
            try:
                with scoped_small_rna_count_compatibility(self.root, design):
                    data = load_distribution(self.root, design)
            except (OSError, ValueError, KeyError, TypeError):
                unit, title = call_native_design_workflow(
                    design, METRICS.get, ("assigned_counts", "Assigned counts")
                ) or ("assigned_counts", "Assigned counts")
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
                public_native_record(
                    public_json_document(
                        {
                            key: value
                            for key, value in data.items()
                            if key not in {"input_signature", "sample_support"}
                        }
                    )
                ),
            )

    @staticmethod
    def _read_public_json(path: Path, *, context: str) -> dict[str, Any]:
        """Read one sealed JSON artifact with a stable public error boundary."""
        try:
            payload = json.loads(
                read_utf8_text(
                    path,
                    error_type=ResultError,
                    context=context,
                )
            )
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not read {context}: {message}") from None
        if not isinstance(payload, dict):
            raise ResultError(f"{context.capitalize()} must contain a JSON object")
        return cast(dict[str, Any], public_native_record(payload))

    def reproduction(self) -> dict[str, Any]:
        """Return effective settings and paths to public reproduction records."""
        design = self._native_design()
        parameters = self._configuration().get("parameters") or {}
        paths = [
            self.root / name
            for name in (
                "config.json",
                "effective.json",
                "glycornascout-run.json",
                "reference-build.json",
            )
        ]
        workflow = native_workflow_for_design(design)
        data = {
            "workflow": workflow.public_id if workflow else None,
            "species": design.get("species"),
            "assembly": design.get("assembly"),
            "analysis_parameters": design.get("analysis_parameters")
            or parameters.get("adapter_parameters")
            or {},
            "comparison_plan": design.get("comparison_plan", []),
            "records": [path.relative_to(self.root).as_posix() for path in paths if path.is_file()],
        }
        if workflow:
            data["workflow_name"] = workflow.display_name
        if "target_rna_types" in design:
            data["target_rna_types"] = design["target_rna_types"]
        return cast(dict[str, Any], public_native_record(data))

    def export_artifact(
        self,
        name: PublicArtifact,
        destination: str | Path,
        *,
        candidate_aliases: Mapping[str, str] | None = None,
    ) -> Path:
        """Write public annotation/quantification, reproduction, or native results."""
        output = normalize_absolute_path(
            destination,
            error_type=ResultError,
            context=f"result artifact {name} destination",
        )
        try:
            if name == "reproduction":
                data = self.reproduction()
            elif name == "annotations":
                self._refresh_receipt()
                payload = self._annotation_payload() if self.annotations_path.is_file() else None
                if payload is None:
                    if self.runtime is None:
                        raise ResultError("The native runtime is required to export this artifact")
                    with activated_runtime(self.runtime):
                        from glycoserver.result_annotations import load_annotations

                        payload = load_annotations(self.root, self._native_design())
                aliases = dict(self._annotation_aliases)
                if candidate_aliases is not None:
                    aliases.update(candidate_aliases)
                data = public_native_record(_public_annotation_payload(payload, aliases))
            else:
                if name == "distribution":
                    data = self.distribution()
                else:
                    if self.runtime is None:
                        raise ResultError("The native runtime is required to export this artifact")
                    with activated_runtime(self.runtime):
                        if name == "native":
                            from glycoserver.public_results import public_native_archive

                            archive = self.result_dir / "native-results.tar.gz"
                            if not archive.is_file() and self._validated_public_result:
                                archive = self.root / "analysis/result/native-results.tar.gz"
                            if not archive.is_file():
                                raise ResultError("The saved native result archive is unavailable")
                            projected = public_native_archive(archive, self.candidates_path)
                            with tempfile.TemporaryFile(mode="w+b") as staging:
                                with (
                                    projected
                                    if projected is not None
                                    else archive.open("rb") as source
                                ):
                                    _write_public_archive(source, staging)
                                staging.seek(0)
                                return publish_stream_atomic(
                                    staging,
                                    output,
                                    error_type=ResultError,
                                    context="native result export",
                                )
                        raise ResultError(f"Unknown result artifact: {name}")
            rendered = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
            return write_text_atomic(
                output,
                rendered,
                error_type=ResultError,
                context=f"result artifact {name}",
                overwrite=False,
            )
        except ResultError:
            raise
        except (
            OSError,
            UnicodeError,
            tarfile.TarError,
            csv.Error,
            json.JSONDecodeError,
            yaml.YAMLError,
            KeyError,
            TypeError,
            ValueError,
        ) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not export {name} artifact: {message}") from None

    def export_table(
        self,
        name: PublicTable,
        destination: str | Path,
    ) -> Path:
        """Export a public TSV without replacing any saved native output."""
        output = normalize_absolute_path(
            destination,
            error_type=ResultError,
            context=f"public {name} table destination",
        )
        try:
            with tempfile.TemporaryFile(mode="w+b") as staging:
                if self._validated_public_result and name in {
                    "candidates",
                    "evidence",
                    "samples",
                    "alignment",
                }:
                    self._refresh_receipt()
                    source_path = self.result_dir / f"{name}.tsv"
                    require_regular_file(
                        source_path,
                        error_type=ResultError,
                        context=f"sealed public {name} table",
                    )
                    with source_path.open("rb") as source:
                        while chunk := source.read(1024 * 1024):
                            staging.write(chunk)
                    staging.seek(0)
                    return publish_stream_atomic(
                        staging,
                        output,
                        error_type=ResultError,
                        context=f"public {name} table",
                    )
                if name in {"candidates", "evidence"}:
                    source_path = self.result_dir / f"{name}.tsv"
                    runtime = self._runtime
                    requires_projection = self._requires_native_table_projection()
                    if runtime is None and (requires_projection or not source_path.is_file()):
                        runtime = self.runtime
                    if runtime is not None and (self.root / "config.yaml").is_file():
                        design = self._native_design()
                        with activated_runtime(runtime):
                            from glycoserver.public_results import public_result_table

                            projected = public_result_table(self.root, design, f"{name}.tsv")
                        candidate_ids_only = (
                            name == "evidence" and design.get("pipeline_id") == "general"
                        )
                        with (
                            projected,
                            io.TextIOWrapper(
                                projected, encoding="utf-8", newline=""
                            ) as native_text,
                        ):
                            out = io.TextIOWrapper(staging, encoding="utf-8", newline="")
                            _write_public_tsv(
                                native_text,
                                out,
                                candidate_aliases=self._candidate_aliases,
                                candidate_ids_only=candidate_ids_only,
                            )
                            out.flush()
                            out.detach()
                    else:
                        if requires_projection:
                            raise ResultError(
                                "The native runtime is required to project saved candidate "
                                "identifiers into the public namespace"
                            )
                        with open_utf8_text(
                            source_path,
                            error_type=ResultError,
                            context=f"{name} table",
                            newline="",
                        ) as native_text:
                            out = io.TextIOWrapper(staging, encoding="utf-8", newline="")
                            _write_public_tsv(
                                native_text,
                                out,
                                candidate_aliases=self._candidate_aliases,
                            )
                            out.flush()
                            out.detach()
                else:
                    if self.runtime is None:
                        raise ResultError(
                            f"The native runtime is required to export the {name} table"
                        )
                    design = self._native_design()
                    with activated_runtime(self.runtime):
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
                    out = io.TextIOWrapper(staging, encoding="utf-8", newline="")
                    _write_public_tsv(
                        text.splitlines(keepends=True),
                        out,
                        candidate_aliases=self._candidate_aliases,
                    )
                    out.flush()
                    out.detach()
                staging.seek(0)
                return publish_stream_atomic(
                    staging,
                    output,
                    error_type=ResultError,
                    context=f"public {name} table",
                )
        except ResultError:
            raise
        except (OSError, UnicodeError, csv.Error, KeyError, TypeError, ValueError) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not export public {name} table: {message}") from None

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
        try:
            with open_utf8_text(
                path,
                error_type=ResultError,
                context="evidence table",
                newline="",
            ) as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    result.update(
                        entry["candidate_id"]
                        for entry in project(row)
                        if entry.get("group_id") == group and entry.get("candidate_id")
                    )
        except (OSError, UnicodeError, csv.Error) as error:
            message = public_native_label(str(error))
            raise ResultError(f"Could not read evidence table: {message}") from None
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
        """Find one candidate by RNA ID, name or candidate ID."""
        row = self._find_native(
            rna_id=rna_id, rna_name=rna_name, group=group, interval=interval, scope=scope
        )
        return self._public_candidate_row(row)

    def _find_native(
        self,
        *,
        rna_id: str | None,
        rna_name: str | None,
        group: str | None,
        interval: str | None,
        scope: Literal["candidate", "reference"],
    ) -> dict[str, str]:
        if not rna_id and not rna_name:
            raise ResultError("Provide rna_id or rna_name")
        wanted_id = rna_id.casefold() if rna_id else ""
        wanted_name = rna_name.casefold() if rna_name else ""
        selected: dict[str, str] | None = None
        identity = None
        ambiguous = False
        count = 0
        annotations = self._annotations()
        group_keys = self._result_group_keys(group) if group is not None else set()
        for row in self._candidate_rows():
            key = row.get("candidate_id") or row.get("rna_id") or ""
            alias = self._candidate_aliases[key]
            row_group = row.get("group_id") or row.get("cohort") or ""
            if group is not None and row_group != group and key not in group_keys:
                continue
            occurrence = row.get("annotation_locus") or ""
            if interval is not None and interval != occurrence:
                continue
            annotation = self._annotation(row, annotations)
            references = annotation.get("reference_ids") or []
            ids = {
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
            if wanted_id and wanted_id not in {
                name.casefold()
                for value in ids
                if value
                for name in (value, public_native_identifier(value))
            }:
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
            raise ResultError(f"No candidate matched {public_native_identifier(selector or '')!r}")
        if ambiguous:
            raise ResultError(
                f"Selector matched {count} candidates; specify a group or a candidate ID, "
                "or select the RNA occurrence by interval"
            )
        return selected

    def annotation(self, row: dict[str, str]) -> dict[str, Any]:
        """Return the matching annotation record for a candidate row."""
        return self._annotation(row, self.annotations())

    def _annotation(self, row: dict[str, str], annotations: dict[str, Any]) -> dict[str, Any]:
        candidate_id = row.get("candidate_id") or row.get("rna_id") or ""
        public_id = self._candidate_aliases.get(candidate_id, candidate_id)
        for key in (row.get("candidate_id"), public_id, row.get("rna_id")):
            if key and key in annotations:
                value = annotations[key]
                return value if isinstance(value, dict) else {}
        return {}

    def sequence(
        self, row: dict[str, str], *, scope: Literal["candidate", "reference"] = "candidate"
    ) -> tuple[str, str]:
        """Return an exact candidate sequence and a public FASTA identifier."""
        sequence = row.get("sequence", "").strip().upper().replace("U", "T")
        identifier = self._public_candidate_id(row)
        if scope == "candidate" and sequence:
            return sequence, public_native_identifier(identifier)
        if self.runtime is not None and (self.root / "config.yaml").is_file():
            try:
                with activated_runtime(self.runtime):
                    from glycoserver.literature_results import sequence_for

                    design = self._native_design()
                    if scope == "reference" and native_workflow_matches(design, WGA):
                        references = (
                            self._annotation(row, self._annotations()).get("reference_ids") or []
                        )
                        parent = (
                            workflow_parent_sequence(WGA, self.root, design, references[0])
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
                message = public_native_label(str(error))
                raise ResultError(f"Could not resolve the saved RNA sequence: {message}") from None
            if resolved:
                return resolved.upper().replace("U", "T"), public_native_identifier(identifier)
        annotation = self._annotation(row, self._annotations())
        reference_id = next(iter(annotation.get("reference_ids", [])), "")
        raise ResultError(
            "This result row does not store an extractable sequence in candidates.tsv. "
            "Provide the native runtime and a task-bound reference to extract it"
            + (f" for {public_native_identifier(reference_id)}." if reference_id else ".")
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
        row = self._find_native(
            rna_id=rna_id, rna_name=rna_name, group=group, interval=interval, scope=scope
        )
        sequence, identifier = self.sequence(row, scope=scope)
        return f">{identifier}\n{sequence}\n"
