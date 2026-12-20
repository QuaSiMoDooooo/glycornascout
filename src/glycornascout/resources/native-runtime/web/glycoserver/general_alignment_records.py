"""Convert Bowtie2 SAM stream into molecular alignment units.

The General Pipeline needs every retained primary, secondary, and
supplementary alignment while assigning fragments to RNA features.  This
module deliberately does not use pysam so the task can stream Bowtie2 output
directly from a pipe.
"""
from __future__ import annotations

import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from typing import Iterable, Iterator, Mapping, MutableMapping, Sequence

from .general_preprocessing import IDENTITY_MARKER


UMI_MARKER = "__glycoumi__"
_INTERNAL_ID = re.compile(
    rf" {re.escape(IDENTITY_MARKER)}([rf][0-9]{{12}})$"
)
_UMI_SEQUENCE = re.compile(r"[ACGTN]+")
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_MAPPED = 0x4
_PAIRED = 0x1
_PROPER_PAIR = 0x2
_MATE_UNMAPPED = 0x8
_REVERSE = 0x10
_READ1 = 0x40
_READ2 = 0x80


@dataclass(frozen=True)
class AlignmentCandidate:
    """One distinct RNA feature retained for an alignment unit."""

    feature: str
    alignment_score: int | None = None
    edit_distance: int | None = None
    mapq: int | None = None


@dataclass(frozen=True)
class AlignmentUnit:
    """A single read or paired fragment and its candidate RNA features."""

    unit_id: str
    umi: str | None
    sequences: tuple[str, ...]
    candidates: tuple[AlignmentCandidate, ...]
    original_name: str = ""
    internal_id: str | None = None
    original_names: tuple[str, ...] = ()


@dataclass
class SamParseStats:
    """Counters exposed in task QC without retaining alignment rows."""

    alignment_records: int = 0
    mapped_records: int = 0
    filtered_mapq_records: int = 0
    filtered_strand_records: int = 0
    proper_pair_records: int = 0
    mixed_or_discordant_records: int = 0
    alignment_units: int = 0
    units_with_internal_id: int = 0
    units_without_internal_id: int = 0
    valid_umi_units: int = 0
    missing_umi_units: int = 0
    partial_missing_umi_units: int = 0
    invalid_umi_format_units: int = 0
    conflicting_umi_units: int = 0
    units: int = 0
    units_with_candidates: int = 0

    def as_dict(self) -> dict[str, int]:
        return asdict(self)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _canonical_pair_qname(qname: str, paired_end: bool) -> str:
    if not paired_end:
        return qname
    identifier, separator, comment = qname.partition(" ")
    if identifier.endswith(("/1", "/2")):
        identifier = identifier[:-2]
    return identifier + (separator + comment if separator else "")


def _split_internal_identity(qname: str) -> tuple[str, str | None]:
    match = _INTERNAL_ID.search(qname)
    if match is None:
        return qname, None
    return qname[:match.start()], match.group(1)


def _original_sequence(sequence: str, flag: int) -> str:
    sequence = sequence.strip().upper().replace("U", "T")
    if not sequence or sequence == "*":
        return ""
    return reverse_complement(sequence) if flag & _REVERSE else sequence


def _integer_tag(fields: Sequence[str], name: str, tag_type: str = "i") -> int | None:
    prefix = f"{name}:{tag_type}:"
    for field in fields[11:]:
        if field.startswith(prefix):
            try:
                return int(field[len(prefix):])
            except ValueError:
                return None
    return None


def _qname_umi_status(
    qname: str,
    *,
    umi_mode: str,
    separator: str,
    umi_length: int | None,
) -> tuple[str | None, str]:
    if umi_mode == "none":
        return None, "ok"
    umi: str | None
    if umi_mode == "marker":
        _, marker, value = qname.rpartition(UMI_MARKER)
        if not marker:
            return None, "missing"
        umi = value.split(maxsplit=1)[0] if value.strip() else None
    elif umi_mode == "read_name":
        identifier = qname.split(maxsplit=1)[0]
        if not separator or separator not in identifier:
            return None, "missing"
        umi = identifier.rsplit(separator, 1)[-1]
    else:
        raise ValueError(f"Unknown UMI parsing mode: {umi_mode}")
    if umi:
        for suffix in ("/1", "/2"):
            if umi.endswith(suffix):
                umi = umi[:-2]
                break
    if not umi:
        return None, "invalid_format"
    umi = umi.upper()
    if (umi_length is not None and len(umi) != umi_length) or not _UMI_SEQUENCE.fullmatch(umi):
        return None, "invalid_format"
    return umi, "ok"


def _qname_umi(
    qname: str,
    *,
    umi_mode: str,
    separator: str,
    umi_length: int | None,
) -> str | None:
    return _qname_umi_status(
        qname,
        umi_mode=umi_mode,
        separator=separator,
        umi_length=umi_length,
    )[0]


def _best_per_feature(
    candidates: Iterable[AlignmentCandidate],
) -> tuple[AlignmentCandidate, ...]:
    """Collapse multiple placements on one RNA into its best observed evidence."""

    merged: dict[str, dict[str, int | None]] = {}
    for candidate in candidates:
        value = merged.setdefault(
            candidate.feature,
            {"alignment_score": None, "edit_distance": None, "mapq": None},
        )
        if candidate.alignment_score is not None:
            current = value["alignment_score"]
            value["alignment_score"] = (
                candidate.alignment_score
                if current is None
                else max(current, candidate.alignment_score)
            )
        if candidate.edit_distance is not None:
            current = value["edit_distance"]
            value["edit_distance"] = (
                candidate.edit_distance
                if current is None
                else min(current, candidate.edit_distance)
            )
        if candidate.mapq is not None:
            current_mapq = value["mapq"]
            value["mapq"] = (
                candidate.mapq
                if current_mapq is None
                else max(current_mapq, candidate.mapq)
            )
    output = []
    for feature, value in merged.items():
        output.append(
            AlignmentCandidate(
                feature=feature,
                alignment_score=value["alignment_score"],
                edit_distance=value["edit_distance"],
                mapq=value["mapq"],
            )
        )
    return tuple(output)


def _sum_metric(left: int | None, right: int | None) -> int | None:
    values = [value for value in (left, right) if value is not None]
    return sum(values) if values else None


def _reciprocal_pair(left: MutableMapping[str, object], right: MutableMapping[str, object]) -> bool:
    if left["feature"] != right["feature"]:
        return False
    if left["hi"] is not None and right["hi"] is not None:
        return left["hi"] == right["hi"]
    if left["rnext"] not in {"=", left["feature"]}:
        return False
    if right["rnext"] not in {"=", right["feature"]}:
        return False
    return left["pnext"] == right["position"] and right["pnext"] == left["position"]


def _paired_candidates(
    records: Sequence[Mapping[str, object]],
    allowed_features: set[str] | None,
) -> tuple[tuple[AlignmentCandidate, ...], str, str, str | None]:
    read1 = [record for record in records if record["mate"] == 1]
    read2 = [record for record in records if record["mate"] == 2]
    if not read1 or not read2:
        return (), "", "", None

    first_umi = read1[0]["umi"]
    mismatched_umi = any(
        record["umi"] is not None and record["umi"] != first_umi
        for record in records
    )
    if mismatched_umi:
        raise ValueError("R1 and R2 carry different UMI tags for one fragment")

    candidates: list[AlignmentCandidate] = []
    for left in read1:
        feature = str(left["feature"])
        right_matches = [
            right
            for right in read2
            if right["feature"] == feature and _reciprocal_pair(left, right)
        ]
        if not right_matches and len(read1) == len(read2) == 1 and read1[0]["feature"] == read2[0]["feature"]:
            right_matches = read2
        for right in right_matches:
            if allowed_features is not None and feature not in allowed_features:
                continue
            candidates.append(
                AlignmentCandidate(
                    feature=feature,
                    alignment_score=_sum_metric(
                        left["alignment_score"], right["alignment_score"]
                    ),
                    edit_distance=_sum_metric(
                        left["edit_distance"], right["edit_distance"]
                    ),
                    mapq=min(
                        int(left["mapq"]),
                        int(right["mapq"]),
                    ),
                )
            )

    sequence1 = next(
        (str(record["sequence"]) for record in read1 if record["sequence"]), ""
    )
    sequence2 = next(
        (str(record["sequence"]) for record in read2 if record["sequence"]), ""
    )
    return _best_per_feature(candidates), sequence1, sequence2, first_umi


def _single_end_candidates(
    records: Sequence[Mapping[str, object]],
    allowed_features: set[str] | None,
) -> tuple[tuple[AlignmentCandidate, ...], str, str | None]:
    candidates = []
    umi = records[0]["umi"] if records else None
    for record in records:
        if record["umi"] is not None and record["umi"] != umi:
            raise ValueError("One single-end read carries conflicting UMI tags")
        feature = str(record["feature"])
        if allowed_features is not None and feature not in allowed_features:
            continue
        candidates.append(
            AlignmentCandidate(
                feature=feature,
                alignment_score=record["alignment_score"],
                edit_distance=record["edit_distance"],
                mapq=int(record["mapq"]),
            )
        )
    sequence = next(
        (str(record["sequence"]) for record in records if record["sequence"]), ""
    )
    return _best_per_feature(candidates), sequence, umi


def _parse_fields(fields: Sequence[str]) -> dict[str, object] | None:
    if len(fields) < 11:
        return None
    flag = int(fields[1])
    return {
        "qname": fields[0],
        "flag": flag,
        "feature": fields[2],
        "position": int(fields[3]) if fields[3].isdigit() else -1,
        "mapq": int(fields[4]) if fields[4].isdigit() else 0,
        "cigar": fields[5],
        "rnext": fields[6],
        "pnext": int(fields[7]) if fields[7].isdigit() else -1,
        "sequence": _original_sequence(fields[9], flag),
        "alignment_score": _integer_tag(fields, "AS"),
        "edit_distance": _integer_tag(fields, "NM"),
        "hi": _integer_tag(fields, "HI"),
        "mate": 1 if flag & _READ1 else 2 if flag & _READ2 else 0,
    }


def iter_alignment_units(
    lines: Iterable[str],
    *,
    paired_end: bool,
    min_mapq: int = 0,
    allowed_features: set[str] | None = None,
    umi_mode: str = "none",
    umi_separator: str = "_",
    umi_length: int | None = None,
    strand: str = "both",
    stats: SamParseStats | None = None,
) -> Iterator[AlignmentUnit]:
    """Yield one :class:`AlignmentUnit` per contiguous Bowtie2 query name.

    Bowtie2 writes all alignments for a query consecutively.  Secondary and
    supplementary records remain eligible; unmapped, mate-unmapped, and
    non-proper paired records are excluded.  Paired candidates require both
    mates on the same RNA feature and use pair-total AS/NM.
    """

    counters = stats if stats is not None else SamParseStats()
    if strand not in {"both", "forward", "reverse"}:
        raise ValueError(f"Unsupported alignment strand: {strand}")
    pending_key: str | None = None
    pending_original_name = ""
    pending_internal_id: str | None = None
    pending: list[dict[str, object]] = []

    def flush() -> AlignmentUnit | None:
        nonlocal pending
        if not pending:
            return None
        counters.alignment_units += 1
        if pending_internal_id is not None:
            counters.units_with_internal_id += 1
        else:
            counters.units_without_internal_id += 1
        usable = [
            record
            for record in pending
            if record["feature"] not in {"", "*"}
            and not (int(record["flag"]) & _MAPPED)
        ]
        if paired_end:
            proper = []
            for record in usable:
                flag = int(record["flag"])
                if flag & _PAIRED and flag & _PROPER_PAIR and not flag & _MATE_UNMAPPED:
                    proper.append(record)
                elif flag & _PAIRED:
                    counters.mixed_or_discordant_records += 1
            if strand != "both":
                expected_reverse = strand == "reverse"
                selected = []
                for record in proper:
                    reverse = bool(int(record["flag"]) & _REVERSE)
                    expected_mate_reverse = (
                        expected_reverse if record["mate"] == 1 else not expected_reverse
                    )
                    if reverse == expected_mate_reverse:
                        selected.append(record)
                    else:
                        counters.filtered_strand_records += 1
                proper = selected
            counters.proper_pair_records += len(proper)
            candidates, sequence1, sequence2, umi = _paired_candidates(
                proper, allowed_features
            )
            sequences = (sequence1, sequence2)
            umi_records = proper
        else:
            if strand != "both":
                expected_reverse = strand == "reverse"
                selected = []
                for record in usable:
                    if bool(int(record["flag"]) & _REVERSE) == expected_reverse:
                        selected.append(record)
                    else:
                        counters.filtered_strand_records += 1
                usable = selected
            candidates, sequence, umi = _single_end_candidates(
                usable, allowed_features
            )
            sequences = (sequence,)
            umi_records = usable

        expected_umi = umi_mode != "none"
        if expected_umi:
            if not umi_records:
                return None
            statuses = [str(record["umi_status"]) for record in umi_records]
            if "invalid_format" in statuses:
                counters.invalid_umi_format_units += 1
                return None
            missing = sum(status == "missing" for status in statuses)
            if missing and missing < len(statuses):
                counters.partial_missing_umi_units += 1
                return None
            if missing:
                counters.missing_umi_units += 1
                return None
            observed_umis = {str(record["umi"]) for record in umi_records if record["umi"]}
            if len(observed_umis) != 1:
                counters.conflicting_umi_units += 1
                return None
            umi = next(iter(observed_umis))
            counters.valid_umi_units += 1
        if candidates:
            counters.units += 1
            counters.units_with_candidates += 1
            return AlignmentUnit(
                unit_id=pending_internal_id or pending_key or pending_original_name,
                umi=umi,
                sequences=sequences,
                candidates=candidates,
                original_name=pending_original_name,
                internal_id=pending_internal_id,
                original_names=tuple(
                    dict.fromkeys(str(record["original_qname"]) for record in pending)
                ),
            )
        return None

    for line in lines:
        if not line or line.startswith("@"):
            continue
        fields = line.rstrip("\r\n").split("\t")
        record = _parse_fields(fields)
        if record is None:
            continue
        counters.alignment_records += 1
        flag = int(record["flag"])
        if flag & _MAPPED:
            continue
        if int(record["mapq"]) < min_mapq:
            counters.filtered_mapq_records += 1
            continue
        counters.mapped_records += 1
        raw_qname = str(record["qname"])
        original_qname, internal_id = _split_internal_identity(raw_qname)
        group_key = (
            internal_id
            if internal_id is not None
            else _canonical_pair_qname(original_qname, paired_end)
        )
        record["original_qname"] = original_qname
        record["internal_id"] = internal_id
        record["umi"], record["umi_status"] = _qname_umi_status(
            original_qname,
            umi_mode=umi_mode,
            separator=umi_separator,
            umi_length=umi_length,
        )
        if pending_key is not None and group_key != pending_key:
            unit = flush()
            if unit is not None:
                yield unit
            pending = []
        if pending_key != group_key:
            pending_key = group_key
            pending_original_name = original_qname
            pending_internal_id = internal_id
        pending.append(record)

    if pending_key is not None:
        unit = flush()
        if unit is not None:
            yield unit
