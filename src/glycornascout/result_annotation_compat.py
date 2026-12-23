"""Package-owned compatibility refresh for Cell24 source annotations."""

from __future__ import annotations

import csv
import json
from collections.abc import Iterator, Mapping
from pathlib import Path
from types import FunctionType
from typing import Any

from glycornascout.errors import WorkflowError
from glycornascout.runtime import public_native_label


def _scoped(function: Any, **values: Any) -> Any:
    scope = dict(function.__globals__, **values)
    result = FunctionType(
        function.__code__,
        scope,
        function.__name__,
        function.__defaults__,
        function.__closure__,
    )
    result.__kwdefaults__ = function.__kwdefaults__
    return result


def _known_groups(design: Mapping[str, Any]) -> tuple[str, ...]:
    groups: list[str] = []
    for sample in design.get("samples", []):
        group = str(sample.get("group_id") or "Unassigned").strip() or "Unassigned"
        if group not in groups:
            groups.append(group)
    return tuple(groups)


def _evidence_group(row: Mapping[str, Any], known: tuple[str, ...]) -> str:
    native = row.get("native_result") or ""
    if native:
        try:
            payload = json.loads(native) if isinstance(native, str) else native
        except (TypeError, ValueError):
            payload = None
        if isinstance(payload, Mapping):
            group = str(payload.get("cohort") or payload.get("group_id") or "").strip()
            if group:
                return group
    raw = str(row.get("group_id") or "").strip()
    if not raw:
        return ""
    if raw in known:
        return raw
    for group in sorted(known, key=len, reverse=True):
        if raw.startswith(group + ":"):
            return group
    return raw.split(":", 1)[0].strip()


def _cell24_group_map(
    output: Path, design: Mapping[str, Any]
) -> tuple[dict[str, tuple[str, ...]], dict[str, set[str]]]:
    candidate_path = output / "analysis/result/candidates.tsv"
    evidence_path = output / "analysis/result/evidence.tsv"
    if not candidate_path.is_file() or not evidence_path.is_file():
        return {}, {}
    candidate_sequences: dict[str, str] = {}
    aliases: dict[str, str] = {}
    comparisons: dict[str, str] = {}
    with candidate_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            candidate_id = str(row.get("rna_id") or row.get("candidate_id") or "")
            sequence = str(row.get("sequence") or "")
            if not candidate_id:
                continue
            candidate_sequences[candidate_id] = sequence
            aliases[candidate_id] = candidate_id
            if row.get("candidate_id"):
                aliases[str(row["candidate_id"])] = candidate_id
            comparisons[candidate_id] = str(row.get("enriched_comparisons") or "")
    known = _known_groups(design)
    groups_by_candidate: dict[str, set[str]] = {}
    with evidence_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            candidate_id = str(row.get("candidate_id") or "")
            if not candidate_id:
                continue
            group = _evidence_group(row, known)
            if group:
                groups_by_candidate.setdefault(aliases.get(candidate_id, candidate_id), set()).add(
                    group
                )
    for candidate_id, raw in comparisons.items():
        if candidate_id in groups_by_candidate or not raw:
            continue
        for value in raw.split(","):
            group = _evidence_group({"group_id": value.strip()}, known)
            if group:
                groups_by_candidate.setdefault(candidate_id, set()).add(group)
    if len(known) == 1:
        for candidate_id in candidate_sequences:
            groups_by_candidate.setdefault(candidate_id, set()).add(known[0])
    if known:
        unknown = sorted(
            {
                group
                for groups in groups_by_candidate.values()
                for group in groups
                if group not in known
            }
        )
        if unknown:
            raise WorkflowError(
                "WGA glycoRNA profiling evidence contains unknown group(s): " + ", ".join(unknown)
            )
    missing = sorted(set(candidate_sequences) - set(groups_by_candidate))
    if missing:
        raise WorkflowError(
            "WGA glycoRNA profiling candidate annotations lack cohort evidence for "
            f"{len(missing)} sequence(s)"
        )
    candidate_groups = {
        candidate_id: tuple(sorted(groups))
        for candidate_id, groups in groups_by_candidate.items()
        if groups
    }
    sequences_by_group: dict[str, set[str]] = {}
    for candidate_id, sequence in candidate_sequences.items():
        if not sequence:
            continue
        for group in candidate_groups.get(candidate_id, ()):
            sequences_by_group.setdefault(group, set()).add(sequence)
    return candidate_groups, sequences_by_group


def refresh_cell24_annotations(
    output: Path,
    design: Mapping[str, Any],
    bound: Any,
) -> None:
    """Refresh Cell24 annotations using public evidence groups without changing native files."""
    if design.get("pipeline_id") != "cell24" or bound is None:
        return
    annotations_method = getattr(bound, "annotations", None)
    if not callable(annotations_method):
        return
    try:
        from glycoserver import result_annotations as annotations

        candidate_groups, sequences_by_group = _cell24_group_map(output, design)
        if not sequences_by_group:
            return
        sources = annotations_method(design)
        candidate_path = (output / "analysis/result/candidates.tsv").resolve()
        cohort_path = (output / "analysis/native/cohort/small-rna-annotations.tsv").resolve()
        original_read_rows = annotations.read_rows
        original_table = annotations._table

        def read_rows(path: Any) -> Any:
            rows = original_read_rows(path)
            if Path(path).resolve() != candidate_path:
                return rows
            adjusted: list[dict[str, Any]] = []
            for item in rows:
                row = dict(item)
                key = str(row.get("rna_id") or row.get("candidate_id") or "")
                groups = candidate_groups.get(key)
                if not groups:
                    groups = candidate_groups.get(str(row.get("candidate_id") or ""))
                if row.get("group_id") or not groups:
                    adjusted.append(row)
                    continue
                for group in groups:
                    scoped = dict(row)
                    scoped["group_id"] = group
                    adjusted.append(scoped)
            return adjusted

        def table(path: Any) -> Iterator[dict[str, Any]]:
            if Path(path).resolve() != cohort_path:
                yield from original_table(path)
                return
            for item in original_table(path):
                if item.get("group_id"):
                    yield item
                    continue
                sequence = item.get("sequence")
                matches = [
                    group
                    for group, sequences in sorted(sequences_by_group.items())
                    if sequence in sequences
                ]
                if not matches:
                    yield item
                    continue
                for group in matches:
                    row = dict(item)
                    row["group_id"] = group
                    yield row

        build = _scoped(annotations.build_annotations, read_rows=read_rows, _table=table)
        save = _scoped(annotations.save_annotations, build_annotations=build)
        save(output, design, sources=sources, native=output / "analysis/native")
    except (OSError, ValueError, KeyError, TypeError, csv.Error, ImportError) as error:
        message = public_native_label(str(error))
        raise WorkflowError(
            f"WGA glycoRNA profiling annotation refresh failed: {message}"
        ) from None
