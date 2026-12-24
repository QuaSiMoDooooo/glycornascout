"""Package-owned compatibility refreshes for source annotations."""

from __future__ import annotations

import csv
import json
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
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


@contextmanager
def scoped_small_rna_count_compatibility(output: Path, design: Mapping[str, Any]) -> Iterator[None]:
    """Map scoped public small-RNA candidates to each group's native count keys."""
    if design.get("pipeline_id") not in {"spcgrna", "tnorna"}:
        yield
        return
    from glycoserver import result_distributions
    from glycoserver.result_groups import public_samples

    samples = public_samples(design)
    groups = {
        str(sample.get("sample_id")): str(sample.get("group_id") or "Unassigned")
        for sample in samples
    }
    if len(set(groups.values())) <= 1:
        yield
        return
    candidates = output / "analysis/result/candidates.tsv"
    if not candidates.is_file():
        yield
        return
    prefixed: dict[str, set[str]] = {}
    with candidates.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            group = str(row.get("group_id") or "")
            identity = str(row.get("rna_id") or row.get("candidate_id") or "")
            if group and identity.startswith(group + ":"):
                prefixed.setdefault(group, set()).add(identity)
    if not prefixed:
        yield
        return

    original_rows = result_distributions._rows

    def scoped_rows(path: Path) -> Iterator[dict[str, Any]]:
        path = Path(path)
        group = None
        if path.name == "counts.tsv" and path.parent.parent.name == "samples":
            group = groups.get(path.parent.name)
        for row in original_rows(path):
            feature = str(row.get("feature_id") or "")
            if group and feature and not feature.startswith(group + ":"):
                qualified = group + ":" + feature
                if qualified in prefixed.get(group, set()):
                    row = dict(row, feature_id=qualified)
            yield row

    result_distributions._rows = scoped_rows
    try:
        yield
    finally:
        result_distributions._rows = original_rows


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


def _annotation_quality(records: Mapping[str, Mapping[str, Any]]) -> dict[str, int]:
    """Recompute the same quality counters used by the frozen annotation builder."""
    return {
        "total": len(records),
        "multiple_primary_ids": sum(
            len(row.get("reference_ids") or []) > 1 for row in records.values()
        ),
        "with_genomic_location": sum(
            bool(row.get("genomic_intervals")) for row in records.values()
        ),
        "with_rna_reference_only": sum(
            not row.get("genomic_intervals") and bool(row.get("reference_intervals"))
            for row in records.values()
        ),
        "without_location": sum(
            not row.get("genomic_intervals") and not row.get("reference_intervals")
            for row in records.values()
        ),
        "with_alternate_names": sum(
            bool(row.get("alternate_rna_names")) for row in records.values()
        ),
    }


def _scoped_small_rna_aliases(
    output: Path, design: Mapping[str, Any]
) -> tuple[dict[str, str], dict[str, tuple[str, ...]]]:
    """Recover native small-RNA identities from public group-scoped candidate keys."""
    candidate_path = output / "analysis/result/candidates.tsv"
    if not candidate_path.is_file():
        return {}, {}
    known = _known_groups(design)
    known_set = set(known)
    alias_to_base: dict[str, str] = {}
    base_to_aliases: dict[str, list[str]] = {}
    with candidate_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            public_id = str(row.get("rna_id") or "")
            raw_group = str(row.get("group_id") or "").strip()
            group = raw_group if raw_group in known_set else ""
            if not group:
                group = next(
                    (
                        name
                        for name in sorted(known, key=len, reverse=True)
                        if public_id.startswith(name + ":")
                    ),
                    "",
                )
            if not group or not public_id.startswith(group + ":"):
                continue
            if known_set and group not in known_set:
                raise ValueError(f"Scoped small-RNA candidate uses an unknown group: {group}")
            base = public_id[len(group) + 1 :]
            if not base:
                raise ValueError("Scoped small-RNA candidate has an empty native identity")
            previous = alias_to_base.get(public_id)
            if previous is not None and previous != base:
                raise ValueError(f"Conflicting native identities for scoped key: {public_id}")
            alias_to_base[public_id] = base
            aliases = base_to_aliases.setdefault(base, [])
            if public_id not in aliases:
                aliases.append(public_id)
    return alias_to_base, {key: tuple(value) for key, value in base_to_aliases.items()}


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


def refresh_scoped_small_rna_annotations(
    output: Path,
    design: Mapping[str, Any],
    bound: Any,
) -> None:
    """Join public group-scoped small-RNA candidates to their native source annotations."""
    pipeline_id = str(design.get("pipeline_id") or "")
    if pipeline_id not in {"spcgrna", "tnorna"}:
        return
    label = public_native_label(pipeline_id)
    annotations_method = getattr(bound, "annotations", None)
    try:
        from glycoserver import result_annotations as annotations

        alias_to_base, base_to_aliases = _scoped_small_rna_aliases(output, design)
        if not base_to_aliases:
            return
        sources = annotations_method(design) if callable(annotations_method) else None
        candidate_path = (output / "analysis/result/candidates.tsv").resolve()
        original_read_rows = annotations.read_rows

        def read_rows(path: Any) -> Any:
            rows = original_read_rows(path)
            if Path(path).resolve() != candidate_path:
                return rows
            adjusted: list[dict[str, Any]] = []
            for item in rows:
                row = dict(item)
                base = alias_to_base.get(str(row.get("rna_id") or ""))
                if base is not None:
                    row["rna_id"] = base
                adjusted.append(row)
            return adjusted

        build = _scoped(annotations.build_annotations, read_rows=read_rows)

        def build_scoped(
            directory: Any,
            incoming_design: Any,
            sources: Any = None,
            *,
            native: Any = None,
        ) -> Any:
            value = build(directory, incoming_design, sources=sources, native=native)
            raw_records = value.get("candidates")
            if not isinstance(raw_records, dict):
                raise ValueError("Annotation builder returned no candidate records")
            records: dict[str, Any] = {}
            for identity, record in raw_records.items():
                aliases = base_to_aliases.get(identity)
                if not aliases:
                    records[identity] = record
                    continue
                for alias in aliases:
                    scoped = dict(record)
                    scoped["rna_id"] = alias
                    records[alias] = scoped
            for base, aliases in base_to_aliases.items():
                if base not in raw_records:
                    raise ValueError(
                        f"Annotation refresh did not resolve small-RNA identity: {base}"
                    )
                missing = [alias for alias in aliases if alias not in records]
                if missing:
                    raise ValueError(
                        "Annotation refresh did not preserve scoped small-RNA candidate(s): "
                        + ", ".join(missing)
                    )
            annotations.validate_annotation_records(records)
            return dict(
                value,
                candidates=records,
                annotation_quality=_annotation_quality(records),
            )

        save = _scoped(annotations.save_annotations, build_annotations=build_scoped)
        save(output, design, sources=sources, native=output / "analysis/native")
    except (OSError, ValueError, KeyError, TypeError, csv.Error, ImportError) as error:
        message = public_native_label(str(error))
        raise WorkflowError(f"{label} annotation refresh failed: {message}") from None
