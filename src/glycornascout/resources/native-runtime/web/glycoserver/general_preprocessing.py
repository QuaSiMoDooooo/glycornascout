"""Generic Cutadapt preprocessing for the Unified General Pipeline.

Purpose: Validate and execute an ordered Cutadapt workflow for single-end
and paired-end FASTQ libraries while keeping rPAL-seq parameters as editable
defaults.
Created: 2026-12-18
Creator: Codex
Last modified: 2026-12-18
"""
from __future__ import annotations

import copy
import gzip
import json
import math
import os
import re
import subprocess
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Mapping


VERSION = 1
UMI_TAG = "__glycoumi__"
IDENTITY_MARKER = "__glycointernalid__"
UMI_SOURCES = ("none", "r1_5prime", "r2_5prime", "r1_r2_5prime", "read_name")
PAIR_FILTERS = ("any", "both", "first")
ADAPTER_ENDS = ("three_prime", "five_prime", "anywhere")
MAX_PASSES = 8
MAX_ADAPTERS_PER_PASS = 32
_READ_KEYS = ("read1", "read2")
_DNA_PATTERN = re.compile(r"(?:[ACGTURYSWKMBDHVN]|[ACGTURYSWKMBDHVN]\{\d+\})+", re.I)

_PASS_DEFAULTS = {
    "name": "Cutadapt",
    "trim_5prime": {"read1": None, "read2": None},
    "trim_3prime": {"read1": None, "read2": None},
    "adapters": [],
    "error_rate": None,
    "minimum_overlap": None,
    "quality_5prime": {"read1": None, "read2": None},
    "quality_3prime": {"read1": None, "read2": None},
    "nextseq_trim": None,
    "poly_a": False,
    "trim_n": False,
    "minimum_length": {"read1": None, "read2": None},
    "maximum_length": {"read1": None, "read2": None},
    "max_n": None,
    "max_expected_errors": None,
    "discard_trimmed": False,
    "discard_untrimmed": False,
    "pair_filter": "any",
}

DEFAULT_PREPROCESSING: dict[str, Any] = {
    "version": VERSION,
    "cutadapt": {
        "umi": {
            "source": "r1_5prime",
            "read1_length": 12,
            "read2_length": 0,
            "separator": "_",
        },
        "passes": [
            {
                "name": "Cutadapt 1",
                "trim_5prime": {"read1": None, "read2": None},
                "trim_3prime": {"read1": None, "read2": None},
                "adapters": [
                    {
                        "read": "read1",
                        "end": "three_prime",
                        "sequence": "A{10}",
                        "anchored": False,
                    },
                    {
                        "read": "read1",
                        "end": "three_prime",
                        "sequence": "G{10}",
                        "anchored": False,
                    },
                ],
                "error_rate": 0.2,
                "minimum_overlap": 8,
                "quality_5prime": {"read1": None, "read2": None},
                "quality_3prime": {"read1": 20, "read2": None},
                "nextseq_trim": None,
                "poly_a": False,
                "trim_n": False,
                "minimum_length": {"read1": 15, "read2": None},
                "maximum_length": {"read1": None, "read2": None},
                "max_n": None,
                "max_expected_errors": None,
                "discard_trimmed": False,
                "discard_untrimmed": False,
                "pair_filter": "any",
            },
            {
                "name": "Cutadapt 2",
                "trim_5prime": {"read1": 3, "read2": None},
                "trim_3prime": {"read1": None, "read2": None},
                "adapters": [
                    {
                        "read": "read1",
                        "end": "three_prime",
                        "sequence": "AGATCGGAAGAG",
                        "anchored": False,
                    },
                ],
                "error_rate": 0.1,
                "minimum_overlap": 12,
                "quality_5prime": {"read1": None, "read2": None},
                "quality_3prime": {"read1": 20, "read2": None},
                "nextseq_trim": None,
                "poly_a": False,
                "trim_n": False,
                "minimum_length": {"read1": 15, "read2": None},
                "maximum_length": {"read1": None, "read2": None},
                "max_n": None,
                "max_expected_errors": None,
                "discard_trimmed": False,
                "discard_untrimmed": False,
                "pair_filter": "any",
            },
        ],
    },
}


@dataclass(frozen=True)
class PreprocessResult:
    """Paths and counters produced by one sample's preprocessing stage."""

    read1: Path
    read2: Path | None
    input_fragments: int
    retained_fragments: int
    passes: tuple[dict[str, Any], ...]
    umi: dict[str, Any]
    cutadapt_version: str | None

    @property
    def filtered_fragments(self) -> int:
        return max(0, self.input_fragments - self.retained_fragments)

    def to_dict(self) -> dict[str, Any]:
        return {
            "read1": str(self.read1),
            "read2": str(self.read2) if self.read2 else None,
            "input_fragments": self.input_fragments,
            "retained_fragments": self.retained_fragments,
            "filtered_fragments": self.filtered_fragments,
            "passes": [dict(item) for item in self.passes],
            "umi": dict(self.umi),
            "cutadapt_version": self.cutadapt_version,
        }


@dataclass(frozen=True)
class AlignmentInput:
    """FASTQ files with one stable internal identity for each input read/fragment."""

    read1: Path
    read2: Path | None
    fragments: int
    marker: str = IDENTITY_MARKER


def preprocessing_defaults(paired: bool = False) -> dict[str, Any]:
    """Return the editable rPAL-compatible General default."""

    del paired
    return copy.deepcopy(DEFAULT_PREPROCESSING)


def schema(paired: bool = False) -> dict[str, Any]:
    """Describe the typed preprocessing contract for the Advanced settings UI."""

    read_fields = ["read1", "read2"] if paired else ["read1"]
    pass_fields = [
        {"key": "name", "kind": "string", "maximum_length": 80},
        {
            "key": "trim_5prime",
            "kind": "read_lengths",
            "reads": read_fields,
            "minimum": 1,
            "maximum": 100_000,
        },
        {
            "key": "trim_3prime",
            "kind": "read_lengths",
            "reads": read_fields,
            "minimum": 1,
            "maximum": 100_000,
        },
        {
            "key": "adapters",
            "kind": "adapter_list",
            "maximum_items": MAX_ADAPTERS_PER_PASS,
            "adapter_fields": {
                "read": {"kind": "choice", "options": read_fields},
                "end": {"kind": "choice", "options": list(ADAPTER_ENDS)},
                "sequence": {"kind": "sequence"},
                "anchored": {
                    "kind": "boolean",
                    "applies_when": {"end": {"in": ["three_prime", "five_prime"]}},
                },
            },
        },
        {"key": "error_rate", "kind": "number", "minimum": 0, "exclusive_max": 1},
        {"key": "minimum_overlap", "kind": "integer", "minimum": 1, "maximum": 500},
        {
            "key": "quality_5prime",
            "kind": "read_lengths",
            "reads": read_fields,
            "minimum": 0,
            "maximum": 93,
        },
        {
            "key": "quality_3prime",
            "kind": "read_lengths",
            "reads": read_fields,
            "minimum": 0,
            "maximum": 93,
        },
        {"key": "nextseq_trim", "kind": "integer", "minimum": 1, "maximum": 93},
        {"key": "poly_a", "kind": "boolean"},
        {"key": "trim_n", "kind": "boolean"},
        {
            "key": "minimum_length",
            "kind": "read_lengths",
            "reads": read_fields,
            "minimum": 0,
            "maximum": 100_000,
        },
        {
            "key": "maximum_length",
            "kind": "read_lengths",
            "reads": read_fields,
            "minimum": 1,
            "maximum": 100_000,
        },
        {"key": "max_n", "kind": "number", "minimum": 0},
        {"key": "max_expected_errors", "kind": "number", "exclusive_minimum": 0},
        {"key": "discard_trimmed", "kind": "boolean"},
        {"key": "discard_untrimmed", "kind": "boolean"},
        {"key": "pair_filter", "kind": "choice", "options": list(PAIR_FILTERS)},
    ]
    for field in pass_fields:
        field["default"] = copy.deepcopy(_PASS_DEFAULTS[field["key"]])
    return {
        "version": VERSION,
        "defaults": preprocessing_defaults(paired),
        "constraints": [
            {
                "kind": "mutually_exclusive",
                "within": "pass",
                "paths": ["discard_trimmed", "discard_untrimmed"],
                "message": "discard_trimmed and discard_untrimmed cannot both be enabled",
            },
            {
                "kind": "mutually_exclusive",
                "within": "pass",
                "paths": ["nextseq_trim", "quality_5prime", "quality_3prime"],
                "message": "nextseq_trim cannot be combined with Phred quality trimming",
            },
            {
                "kind": "required_when_present",
                "within": "pass",
                "paths": ["error_rate", "minimum_overlap", "discard_trimmed", "discard_untrimmed"],
                "requires": "adapters",
                "message": "Adapter options require at least one adapter",
            },
            {
                "kind": "less_or_equal",
                "within": "pass",
                "paths": ["minimum_length", "maximum_length"],
                "message": "minimum_length must not exceed maximum_length",
            },
            {
                "kind": "read2_unavailable",
                "within": "pass",
                "when": {"paired": False},
                "paths": ["read2"],
                "message": "R2 operations are unavailable for single-end input",
            },
            {
                "kind": "required_value",
                "within": "pass",
                "when": {"paired": False},
                "paths": ["pair_filter"],
                "allowed_values": ["any"],
                "message": "Non-default pair filters require paired-end input",
            },
        ],
        "umi": {
            "sources": list(UMI_SOURCES),
            "source_labels": {
                "none": "No UMI",
                "r1_5prime": "R1 5′ prefix",
                "r2_5prime": "R2 5′ prefix",
                "r1_r2_5prime": "R1 + R2 5′ prefixes",
                "read_name": "Existing read-name UMI",
            },
            "fields": {
                "source": {"kind": "choice", "options": list(UMI_SOURCES)},
                "read1_length": {
                    "kind": "integer",
                    "minimum": 0,
                    "maximum": 100,
                    "default": 12,
                    "applies_when": {"source": {"in": ["r1_5prime", "r1_r2_5prime", "read_name"]}},
                },
                "read2_length": {
                    "kind": "integer",
                    "minimum": 0,
                    "maximum": 100,
                    "default": 0,
                    "applies_when": {"source": {"in": ["r2_5prime", "r1_r2_5prime"]}},
                },
                "separator": {
                    "kind": "string",
                    "maximum_length": 4,
                    "default": "_",
                    "applies_when": {"source": {"equals": "read_name"}},
                },
            },
        },
        "passes": {
            "minimum_items": 0,
            "maximum_items": MAX_PASSES,
            "fields": pass_fields,
        },
        "empty_value": "Omit the optional field or leave it empty to skip that operation.",
    }


def _fail(path: str, message: str) -> None:
    raise ValueError(f"preprocessing.{path}: {message}")


def _mapping(value: Any, path: str, allowed: set[str]) -> dict[str, Any]:
    if not isinstance(value, Mapping):
        _fail(path, "must be an object")
    unknown = set(value) - allowed
    if unknown:
        _fail(path, f"unknown field(s): {', '.join(sorted(unknown))}")
    return dict(value)


def _optional_integer(
    value: Any,
    path: str,
    *,
    minimum: int,
    maximum: int,
) -> int | None:
    if value is None:
        return None
    if type(value) is not int or not minimum <= value <= maximum:
        _fail(path, f"integer in [{minimum}, {maximum}] required")
    return value


def _required_integer(
    value: Any,
    path: str,
    *,
    minimum: int,
    maximum: int,
) -> int:
    if value is None:
        _fail(path, f"integer in [{minimum}, {maximum}] is required")
    return _optional_integer(value, path, minimum=minimum, maximum=maximum)  # type: ignore[return-value]


def _optional_number(
    value: Any,
    path: str,
    *,
    minimum: float | None = None,
    exclusive_minimum: float | None = None,
    exclusive_maximum: float | None = None,
    maximum: float | None = None,
) -> int | float | None:
    if value is None:
        return None
    if type(value) not in (int, float) or not math.isfinite(value):
        _fail(path, "finite number required")
    if minimum is not None and value < minimum:
        _fail(path, f"must be at least {minimum:g}")
    if exclusive_minimum is not None and value <= exclusive_minimum:
        _fail(path, f"must be greater than {exclusive_minimum:g}")
    if maximum is not None and value > maximum:
        _fail(path, f"must be at most {maximum:g}")
    if exclusive_maximum is not None and value >= exclusive_maximum:
        _fail(path, f"must be less than {exclusive_maximum:g}")
    return value


def _boolean(value: Any, path: str) -> bool:
    if type(value) is not bool:
        _fail(path, "boolean required")
    return value


def _read_lengths(
    value: Any,
    path: str,
    paired: bool,
    *,
    minimum: int = 1,
) -> dict[str, int | None]:
    raw = _mapping(
        {} if value is None else value,
        path,
        set(_READ_KEYS),
    )
    result: dict[str, int | None] = {}
    for read in _READ_KEYS:
        if read == "read2" and not paired:
            if raw.get(read) not in (None, 0):
                _fail(path, "read2 operations are unavailable for single-end input")
            result[read] = None
            continue
        result[read] = _optional_integer(
            raw.get(read),
            f"{path}.{read}",
            minimum=minimum,
            maximum=100_000,
        )
    return result


def _validate_umi(value: Any, paired: bool) -> dict[str, Any]:
    allowed = {"source", "read1_length", "read2_length", "separator"}
    raw = _mapping(value, "cutadapt.umi", allowed)
    source = raw.get("source", "none")
    if source not in UMI_SOURCES:
        _fail("cutadapt.umi.source", f"choose one of {list(UMI_SOURCES)}")
    read1_required = source in {"r1_5prime", "r1_r2_5prime", "read_name"}
    read2_required = source in {"r2_5prime", "r1_r2_5prime"}
    read1_raw = raw.get("read1_length")
    read2_raw = raw.get("read2_length")
    read1_length = (
        _required_integer(
            read1_raw,
            "cutadapt.umi.read1_length",
            minimum=1,
            maximum=100,
        )
        if read1_required
        else (
            0
            if read1_raw is None
            else _optional_integer(
                read1_raw,
                "cutadapt.umi.read1_length",
                minimum=0,
                maximum=100,
            )
        )
    )
    read2_length = (
        _required_integer(
            read2_raw,
            "cutadapt.umi.read2_length",
            minimum=1,
            maximum=100,
        )
        if read2_required
        else (
            0
            if read2_raw is None
            else _optional_integer(
                read2_raw,
                "cutadapt.umi.read2_length",
                minimum=0,
                maximum=100,
            )
        )
    )
    separator = raw.get("separator", "_")
    if not isinstance(separator, str) or not 1 <= len(separator) <= 4:
        _fail("cutadapt.umi.separator", "1-4 characters required")
    if any(character.isspace() or character in "{}" for character in separator):
        _fail("cutadapt.umi.separator", "whitespace and braces are not allowed")
    assert read1_length is not None and read2_length is not None
    if source == "none":
        if read1_length or read2_length:
            _fail("cutadapt.umi", "lengths must be 0 when UMI source is none")
    elif source == "r1_5prime":
        if read1_length < 1 or read2_length:
            _fail("cutadapt.umi", "R1 5′ UMI requires read1_length and no read2_length")
    elif source == "r2_5prime":
        if not paired:
            _fail("cutadapt.umi", "R2 5′ UMI requires paired-end input")
        if read1_length or read2_length < 1:
            _fail("cutadapt.umi", "R2 5′ UMI requires read2_length and no read1_length")
    elif source == "r1_r2_5prime":
        if not paired:
            _fail("cutadapt.umi", "R1 + R2 5′ UMI requires paired-end input")
        if read1_length < 1 or read2_length < 1:
            _fail("cutadapt.umi", "both read1_length and read2_length are required")
    elif source == "read_name":
        if read1_length < 1 or read2_length:
            _fail("cutadapt.umi", "Read-name UMI requires read1_length as expected length")
    return {
        "source": source,
        "read1_length": read1_length,
        "read2_length": read2_length,
        "separator": separator,
    }


def _adapter(value: Any, path: str, paired: bool) -> dict[str, Any]:
    raw = _mapping(value, path, {"read", "end", "sequence", "anchored"})
    read = raw.get("read")
    allowed_reads = {"read1", "read2"} if paired else {"read1"}
    if read not in allowed_reads:
        _fail(f"{path}.read", f"choose one of {sorted(allowed_reads)}")
    end = raw.get("end")
    if end not in ADAPTER_ENDS:
        _fail(f"{path}.end", f"choose one of {list(ADAPTER_ENDS)}")
    sequence = raw.get("sequence")
    if not isinstance(sequence, str) or not 1 <= len(sequence) <= 500:
        _fail(f"{path}.sequence", "1-500 nucleotide characters required")
    if any(marker in sequence for marker in ("^", "$", " ", "\t", "\n", "\r")):
        _fail(f"{path}.sequence", "anchors and whitespace are not allowed in sequence")
    compact = re.sub(r"\{\d+\}", "", sequence)
    if not compact or not re.fullmatch(r"[ACGTRYWSKMBDHVN]+", compact, re.I):
        _fail(f"{path}.sequence", "use IUPAC nucleotide characters and optional {n} repeats")
    # The regex validates the repeat tokens more strictly than the compact check.
    if not _DNA_PATTERN.fullmatch(sequence):
        _fail(f"{path}.sequence", "invalid adapter pattern")
    anchored = _boolean(raw.get("anchored", False), f"{path}.anchored")
    if anchored and end == "anywhere":
        _fail(f"{path}.anchored", "anchoring applies only to 5′ or 3′ adapters")
    return {
        "read": read,
        "end": end,
        "sequence": sequence.upper(),
        "anchored": anchored,
    }


def _pass(value: Any, index: int, paired: bool) -> dict[str, Any]:
    path = f"cutadapt.passes[{index}]"
    raw = _mapping(value, path, set(_PASS_DEFAULTS))
    merged = copy.deepcopy(_PASS_DEFAULTS)
    merged.update(raw)
    name = merged["name"]
    if not isinstance(name, str) or not name.strip() or len(name.strip()) > 80:
        _fail(f"{path}.name", "1-80 non-empty characters required")
    for field in ("trim_5prime", "trim_3prime"):
        merged[field] = _read_lengths(merged[field], f"{path}.{field}", paired)
    adapters = merged["adapters"]
    if not isinstance(adapters, list) or len(adapters) > MAX_ADAPTERS_PER_PASS:
        _fail(f"{path}.adapters", f"a list of at most {MAX_ADAPTERS_PER_PASS} adapters is required")
    merged["adapters"] = [
        _adapter(adapter, f"{path}.adapters[{adapter_index}]", paired)
        for adapter_index, adapter in enumerate(adapters)
    ]
    merged["error_rate"] = _optional_number(
        merged["error_rate"],
        f"{path}.error_rate",
        minimum=0,
        exclusive_maximum=1,
    )
    merged["minimum_overlap"] = _optional_integer(
        merged["minimum_overlap"],
        f"{path}.minimum_overlap",
        minimum=1,
        maximum=500,
    )
    for field in ("quality_5prime", "quality_3prime"):
        quality = _read_lengths(merged[field], f"{path}.{field}", paired, minimum=0)
        merged[field] = {
            read: _optional_integer(
                cutoff,
                f"{path}.{field}.{read}",
                minimum=0,
                maximum=93,
            )
            for read, cutoff in quality.items()
        }
    merged["nextseq_trim"] = _optional_integer(
        merged["nextseq_trim"],
        f"{path}.nextseq_trim",
        minimum=1,
        maximum=93,
    )
    for field in ("poly_a", "trim_n", "discard_trimmed", "discard_untrimmed"):
        merged[field] = _boolean(merged[field], f"{path}.{field}")
    if merged["discard_trimmed"] and merged["discard_untrimmed"]:
        _fail(path, "discard_trimmed and discard_untrimmed cannot both be enabled")
    for field in ("minimum_length", "maximum_length"):
        length = _read_lengths(
            merged[field],
            f"{path}.{field}",
            paired,
            minimum=0 if field == "minimum_length" else 1,
        )
        merged[field] = {
            read: _optional_integer(
                cutoff,
                f"{path}.{field}.{read}",
                minimum=0,
                maximum=100_000,
            )
            for read, cutoff in length.items()
        }
    merged["max_n"] = _optional_number(
        merged["max_n"],
        f"{path}.max_n",
        minimum=0,
    )
    if isinstance(merged["max_n"], float) and merged["max_n"] >= 1:
        _fail(f"{path}.max_n", "fractions must be less than 1; integer counts are used for whole numbers")
    merged["max_expected_errors"] = _optional_number(
        merged["max_expected_errors"],
        f"{path}.max_expected_errors",
        exclusive_minimum=0,
    )
    if merged["pair_filter"] not in PAIR_FILTERS:
        _fail(f"{path}.pair_filter", f"choose one of {list(PAIR_FILTERS)}")
    if not paired and merged["pair_filter"] != "any":
        _fail(f"{path}.pair_filter", "non-default pair filters require paired-end input")
    if merged["nextseq_trim"] is not None and any(
        cutoff is not None
        for field in ("quality_5prime", "quality_3prime")
        for cutoff in merged[field].values()
    ):
        _fail(path, "nextseq_trim cannot be combined with Phred quality trimming in one pass")
    if not merged["adapters"] and any((
        merged["error_rate"] is not None,
        merged["minimum_overlap"] is not None,
        merged["discard_trimmed"],
        merged["discard_untrimmed"],
    )):
        _fail(path, "adapter error rate, minimum overlap and discard options require an adapter")
    for read in _READ_KEYS:
        minimum = merged["minimum_length"].get(read)
        maximum = merged["maximum_length"].get(read)
        if minimum is not None and maximum is not None and minimum > maximum:
            _fail(f"{path}.minimum_length.{read}", "must not exceed maximum_length")
    merged["name"] = name.strip()
    return merged


def validate_preprocessing(value: Any = None, paired: bool = False) -> dict[str, Any]:
    """Validate and normalize a structured preprocessing configuration."""

    if value is None:
        return preprocessing_defaults(paired)
    root = _mapping(value, "root", {"version", "cutadapt"})
    version = root.get("version", VERSION)
    if version != VERSION or type(version) is not int:
        _fail("version", f"must be {VERSION}")
    cutadapt = _mapping(
        root.get("cutadapt", {}),
        "cutadapt",
        {"umi", "passes"},
    )
    umi = _validate_umi(
        cutadapt.get("umi", {"source": "none"}),
        paired,
    )
    raw_passes = cutadapt.get("passes", [])
    if not isinstance(raw_passes, list) or len(raw_passes) > MAX_PASSES:
        _fail("cutadapt.passes", f"a list of at most {MAX_PASSES} passes is required")
    passes = [_pass(item, index, paired) for index, item in enumerate(raw_passes)]
    return {"version": VERSION, "cutadapt": {"umi": umi, "passes": passes}}


def _resolve_path(value: Any, label: str) -> Path:
    if isinstance(value, list):
        if len(value) != 1:
            raise ValueError(f"{label}: exactly one FASTQ path is required")
        value = value[0]
    if not isinstance(value, (str, os.PathLike)):
        raise ValueError(f"{label}: FASTQ path is required")
    path = Path(value)
    if not path.is_file():
        raise FileNotFoundError(path)
    return path.resolve()


def _sample_fastq(sample: Mapping[str, Any], files: Mapping[str, Any]) -> tuple[Path, Path | None]:
    read1_keys = sample.get("read1_keys") or sample.get("read1")
    read2_keys = sample.get("read2_keys") or sample.get("read2")
    if isinstance(read1_keys, str):
        read1_keys = [read1_keys]
    if isinstance(read2_keys, str):
        read2_keys = [read2_keys]
    if not isinstance(read1_keys, list) or len(read1_keys) != 1:
        raise ValueError("sample.read1_keys: exactly one file key is required")
    read1_value = files.get(read1_keys[0], read1_keys[0])
    read2: Path | None = None
    if read2_keys:
        if not isinstance(read2_keys, list) or len(read2_keys) != 1:
            raise ValueError("sample.read2_keys: exactly one file key is required")
        read2 = _resolve_path(files.get(read2_keys[0], read2_keys[0]), "read2")
    return _resolve_path(read1_value, "read1"), read2


def _count_fastq(path: Path) -> int:
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rb") as handle:
        records = 0
        while header := handle.readline():
            sequence = handle.readline()
            separator = handle.readline()
            quality = handle.readline()
            if not sequence or not separator.startswith(b"+") or not quality:
                raise ValueError(f"Malformed FASTQ record near record {records + 1}: {path}")
            if len(sequence.rstrip(b"\r\n")) != len(quality.rstrip(b"\r\n")):
                raise ValueError(f"FASTQ sequence and quality lengths differ near record {records + 1}: {path}")
            if not header.startswith(b"@"):
                raise ValueError(f"FASTQ header does not start with @ near record {records + 1}: {path}")
            records += 1
    return records


def _adapter_sequence(adapter: Mapping[str, Any]) -> str:
    sequence = adapter["sequence"]
    if not adapter["anchored"]:
        return sequence
    return "^" + sequence if adapter["end"] == "five_prime" else sequence + "$"


def _quality_argument(five_prime: int | None, three_prime: int | None) -> str | None:
    if five_prime is None and three_prime is None:
        return None
    if five_prime is None:
        return str(three_prime)
    return f"{five_prime or 0},{three_prime or 0}"


def _length_argument(
    value: Mapping[str, int | None],
    paired: bool,
    *,
    empty: int = 0,
) -> str | None:
    read1 = value.get("read1")
    read2 = value.get("read2") if paired else None
    if read1 is None and read2 is None:
        return None
    if paired:
        return f"{empty if read1 is None else read1}:{empty if read2 is None else read2}"
    return str(read1)


def _format_number(value: int | float) -> str:
    return str(value)


def _pass_arguments(
    spec: Mapping[str, Any],
    paired: bool,
    *,
    add_umi_capture: bool,
    umi: Mapping[str, Any],
) -> list[str]:
    arguments: list[str] = []
    captured_read1 = add_umi_capture and umi["source"] in {"r1_5prime", "r1_r2_5prime"}
    captured_read2 = add_umi_capture and umi["source"] in {"r2_5prime", "r1_r2_5prime"}
    if captured_read1:
        arguments += ["-u", str(umi["read1_length"])]
    if captured_read2:
        arguments += ["-U", str(umi["read2_length"])]

    for read, suffix in (("read1", ""), ("read2", "2")):
        if read == "read2" and not paired:
            continue
        five = spec["trim_5prime"].get(read)
        three = spec["trim_3prime"].get(read)
        option = "-U" if read == "read2" else "-u"
        if five:
            arguments += [option, str(five)]
        if three:
            arguments += [option, str(-three)]

    adapter_options = {
        ("read1", "three_prime"): "-a",
        ("read1", "five_prime"): "-g",
        ("read1", "anywhere"): "-b",
        ("read2", "three_prime"): "-A",
        ("read2", "five_prime"): "-G",
        ("read2", "anywhere"): "-B",
    }
    for adapter in spec["adapters"]:
        arguments += [
            adapter_options[(adapter["read"], adapter["end"])],
            _adapter_sequence(adapter),
        ]
    if spec["error_rate"] is not None:
        arguments += ["-e", _format_number(spec["error_rate"])]
    if spec["minimum_overlap"] is not None:
        arguments += ["-O", str(spec["minimum_overlap"])]

    quality1 = _quality_argument(
        spec["quality_5prime"].get("read1"),
        spec["quality_3prime"].get("read1"),
    )
    quality2 = _quality_argument(
        spec["quality_5prime"].get("read2"),
        spec["quality_3prime"].get("read2"),
    )
    if quality1 is not None:
        arguments += ["-q", quality1]
    if paired:
        # In paired mode, Cutadapt applies -q to both mates unless -Q overrides
        # the R2 cutoff. An explicit pair-specific null therefore means -Q 0.
        if quality1 is not None and quality2 is None:
            arguments += ["-Q", "0"]
        elif quality2 is not None:
            arguments += ["-Q", quality2]
    if spec["nextseq_trim"] is not None:
        arguments += ["--nextseq-trim", str(spec["nextseq_trim"])]
    if spec["poly_a"]:
        arguments.append("--poly-a")
    if spec["trim_n"]:
        arguments.append("--trim-n")

    minimum = _length_argument(spec["minimum_length"], paired)
    if minimum is not None:
        arguments += ["-m", minimum]
    maximum = _length_argument(
        spec["maximum_length"],
        paired,
        empty=2_147_483_647,
    )
    if maximum is not None:
        arguments += ["-M", maximum]
    if spec["max_n"] is not None:
        arguments += ["--max-n", _format_number(spec["max_n"])]
    if spec["max_expected_errors"] is not None:
        arguments += ["--max-expected-errors", _format_number(spec["max_expected_errors"])]
    if spec["discard_trimmed"]:
        arguments.append("--discard-trimmed")
    if spec["discard_untrimmed"]:
        arguments.append("--discard-untrimmed")
    if paired and spec["pair_filter"] != "any":
        arguments += ["--pair-filter", spec["pair_filter"]]

    if add_umi_capture:
        if paired:
            if umi["source"] == "r1_5prime":
                umi_expression = "{r1.cut_prefix}"
            elif umi["source"] == "r2_5prime":
                umi_expression = "{r2.cut_prefix}"
            else:
                umi_expression = "{r1.cut_prefix}{r2.cut_prefix}"
            arguments += ["--rename", f"{{id}} {UMI_TAG}{umi_expression}"]
        else:
            arguments += ["--rename", f"{{id}} {UMI_TAG}{{cut_prefix}}"]
    return arguments


def _pass_has_operation(spec: Mapping[str, Any], *, add_umi_capture: bool) -> bool:
    if add_umi_capture:
        return True
    if spec["adapters"] or spec["poly_a"] or spec["trim_n"]:
        return True
    if spec["error_rate"] is not None or spec["minimum_overlap"] is not None:
        return True
    if spec["nextseq_trim"] is not None or spec["max_n"] is not None:
        return True
    if spec["max_expected_errors"] is not None:
        return True
    if spec["discard_trimmed"] or spec["discard_untrimmed"]:
        return True
    for field in (
        "trim_5prime",
        "trim_3prime",
        "quality_5prime",
        "quality_3prime",
        "minimum_length",
        "maximum_length",
    ):
        if any(value is not None for value in spec[field].values()):
            return True
    return False


def _needs_separate_umi_capture(
    spec: Mapping[str, Any],
    umi: Mapping[str, Any],
) -> bool:
    """Detect operations whose 5-prime cut would be included in cut_prefix."""

    captured_reads: set[str] = set()
    source = umi["source"]
    if source in {"r1_5prime", "r1_r2_5prime"}:
        captured_reads.add("read1")
    if source in {"r2_5prime", "r1_r2_5prime"}:
        captured_reads.add("read2")
    for read in captured_reads:
        if spec["trim_5prime"].get(read) not in {None, 0}:
            return True
        if spec["quality_5prime"].get(read) not in {None, 0}:
            return True
    if spec["trim_n"]:
        return True
    return any(
        adapter["read"] in captured_reads
        and adapter["end"] in {"five_prime", "anywhere"}
        for adapter in spec["adapters"]
    )


def requires_cutadapt(
    preprocessing: Mapping[str, Any] | None,
    paired: bool = False,
) -> bool:
    """Return whether executing the validated plan invokes the Cutadapt binary."""

    normalized = validate_preprocessing(preprocessing, paired)
    cutadapt = normalized["cutadapt"]
    if cutadapt["umi"]["source"] in {"r1_5prime", "r2_5prime", "r1_r2_5prime"}:
        return True
    return any(
        _pass_has_operation(spec, add_umi_capture=False)
        for spec in cutadapt["passes"]
    )


def _threads() -> int:
    raw = os.environ.get("GLYCO_GENERAL_THREADS", "1")
    if not raw.isdigit() or not 1 <= int(raw) <= 128:
        raise ValueError("GLYCO_GENERAL_THREADS must be an integer from 1 to 128")
    return int(raw)


def _binary() -> str:
    from .general_tools import resolve
    return str(resolve("cutadapt"))


@lru_cache(maxsize=8)
def _version(binary: str) -> str:
    result = subprocess.run(
        [binary, "--version"],
        check=False,
        capture_output=True,
        text=True,
    )
    if result.returncode:
        raise RuntimeError(
            f"Unable to read the Cutadapt version: {result.stderr.strip() or result.stdout.strip()}"
        )
    lines = [line.strip() for line in result.stdout.splitlines() if line.strip()]
    match = re.search(r"cutadapt version\s+(\S+)", "\n".join(lines), re.I)
    return f"Cutadapt {match.group(1)}" if match else (lines[0] if lines else "Cutadapt")


def _report_counts(payload: Mapping[str, Any]) -> tuple[int, int]:
    counts = payload.get("read_counts")
    if not isinstance(counts, Mapping):
        raise RuntimeError("Cutadapt JSON report lacks read_counts")
    try:
        return int(counts["input"]), int(counts["output"])
    except (KeyError, TypeError, ValueError) as error:
        raise RuntimeError("Cutadapt JSON report has invalid read counts") from error


def _read_json(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        value = json.load(handle)
    if not isinstance(value, dict):
        raise RuntimeError(f"Cutadapt report is not an object: {path}")
    return value


def extract_umi(read_name: str, umi: Mapping[str, Any]) -> str:
    """Extract the standardized UMI for captured-prefix or read-name input."""

    source = umi.get("source", "none")
    header = str(read_name).strip()
    if header.startswith("@"):
        header = header[1:]
    identifier = re.sub(r"/[12]$", "", header.split(maxsplit=1)[0])
    if source == "none":
        return ""
    if source in {"r1_5prime", "r2_5prime", "r1_r2_5prime"}:
        if UMI_TAG not in header:
            raise ValueError(f"Read name lacks the captured UMI marker {UMI_TAG}: {read_name}")
        value = header.rsplit(UMI_TAG, 1)[1].split(maxsplit=1)[0]
        expected = int(umi.get("read1_length", 0)) + int(umi.get("read2_length", 0))
        if not value or len(value) != expected:
            raise ValueError(
                f"Captured UMI length is {len(value)}, expected {expected}: {read_name}"
            )
        return value
    if source == "read_name":
        separator = str(umi.get("separator") or "_")
        parts = identifier.split(separator)
        if len(parts) < 2:
            raise ValueError(f"Read name lacks the configured UMI separator {separator!r}: {read_name}")
        value = parts[-1]
        expected = int(umi.get("read1_length", 0))
        if len(value) != expected:
            raise ValueError(
                f"Read-name UMI length is {len(value)}, expected {expected}: {read_name}"
            )
        return value
    raise ValueError(f"Unknown UMI source: {source}")


def _stamped_header(header: str, identifier: str) -> str:
    raw = header.rstrip("\r\n")
    if not raw.startswith("@"):
        raise ValueError("FASTQ header does not start with @")
    pattern = re.compile(rf" {re.escape(IDENTITY_MARKER)}[rf][0-9]{{12}}$")
    raw = pattern.sub("", raw)
    return f"{raw} {IDENTITY_MARKER}{identifier}\n"


def stamp_alignment_identities(
    read1: str | os.PathLike[str],
    read2: str | os.PathLike[str] | None,
    sample_dir: str | os.PathLike[str],
    *,
    paired: bool,
) -> AlignmentInput:
    """Write FASTQ copies carrying one unique internal identity per read/fragment.

    The original full read name remains before the appended marker. Paired
    mates share one fragment identifier, while read-name and captured-prefix
    UMI semantics are preserved because they continue to be parsed from the
    original name before the marker.
    """

    if paired != (read2 is not None):
        raise ValueError("read_layout disagrees with the supplied R1/R2 files")
    first = Path(read1)
    second = Path(read2) if read2 is not None else None
    directory = Path(sample_dir)
    directory.mkdir(parents=True, exist_ok=True)
    output1 = directory / "alignment-input.R1.fastq"
    output2 = directory / "alignment-input.R2.fastq" if paired else None
    open1 = gzip.open if first.name.lower().endswith(".gz") else open
    open2 = (
        gzip.open if second is not None and second.name.lower().endswith(".gz") else open
    )
    input1 = open1(first, "rt", encoding="ascii")
    input2 = open2(second, "rt", encoding="ascii") if second is not None else None
    fragments = 0
    try:
        with output1.open("w", encoding="ascii", newline="") as left_output:
            right_output = (
                output2.open("w", encoding="ascii", newline="")
                if output2 is not None
                else None
            )
            try:
                while True:
                    left = [input1.readline() for _ in range(4)]
                    if not left[0]:
                        break
                    right = [input2.readline() for _ in range(4)] if input2 is not None else None
                    if right is not None and not right[0]:
                        raise ValueError("R1/R2 fragment counts differ while stamping alignment identities")
                    for record, label in (
                        (left, "R1"),
                        *(((right, "R2"),) if right is not None else ()),
                    ):
                        if (
                            not record[0]
                            or not record[1]
                            or not record[2].startswith("+")
                            or not record[3]
                        ):
                            raise ValueError(
                                f"Malformed FASTQ record in {label} while stamping alignment identities"
                            )
                    fragments += 1
                    identifier = f"{'f' if paired else 'r'}{fragments:012d}"
                    left_output.writelines(
                        (
                            _stamped_header(left[0], identifier),
                            left[1],
                            left[2],
                            left[3],
                        )
                    )
                    if right_output is not None:
                        assert right is not None
                        right_output.writelines(
                            (
                                _stamped_header(right[0], identifier),
                                right[1],
                                right[2],
                                right[3],
                            )
                        )
                    if right is None and len(left[1].rstrip("\r\n")) != len(left[3].rstrip("\r\n")):
                        raise ValueError("FASTQ sequence and quality lengths differ while stamping identities")
                    if right is not None and any(
                        len(record[1].rstrip("\r\n")) != len(record[3].rstrip("\r\n"))
                        for record in (left, right)
                    ):
                        raise ValueError("FASTQ sequence and quality lengths differ while stamping identities")
                if input2 is not None and input2.readline():
                    raise ValueError("R1/R2 fragment counts differ while stamping alignment identities")
            finally:
                if right_output is not None:
                    right_output.close()
    finally:
        input1.close()
        if input2 is not None:
            input2.close()
    metadata = {
        "schema_version": 1,
        "read_layout": "paired_end" if paired else "single_end",
        "fragments": fragments,
        "marker": IDENTITY_MARKER,
        "identifier_pattern": "f000000000001" if paired else "r000000000001",
        "original_read_name_retained": True,
    }
    with (directory / "alignment-identities.json").open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    return AlignmentInput(
        read1=output1,
        read2=output2,
        fragments=fragments,
    )


def cleanup_intermediate_reads(sample_dir: str | os.PathLike[str]) -> int:
    """Remove Cutadapt FASTQ copies created inside one sample work directory."""

    directory = Path(sample_dir).resolve()
    removed = 0
    for pattern in (
        "cutadapt-pass-*.fastq",
        "alignment-input.R*.fastq",
        "legacy-filtered.R*.fastq",
    ):
        for path in directory.glob(pattern):
            if path.is_file() or path.is_symlink():
                path.unlink()
                removed += 1
    return removed


def execute(
    sample: Mapping[str, Any],
    files: Mapping[str, Any],
    design: Mapping[str, Any],
    sample_dir: str | os.PathLike[str],
) -> PreprocessResult:
    """Execute the configured preprocessing plan for one sample."""

    paired = design.get("read_layout") == "paired_end"
    original_read1, original_read2 = _sample_fastq(sample, files)
    if paired != (original_read2 is not None):
        raise ValueError("read_layout disagrees with the supplied R1/R2 files")
    preprocessing = validate_preprocessing(design.get("preprocessing"), paired)
    cutadapt = preprocessing["cutadapt"]
    umi = cutadapt["umi"]
    capture_source = umi["source"] in {"r1_5prime", "r2_5prime", "r1_r2_5prime"}
    directory = Path(sample_dir)
    directory.mkdir(parents=True, exist_ok=True)

    passes: list[dict[str, Any]] = []
    read1, read2 = original_read1, original_read2
    binary: str | None = None
    version: str | None = None
    threads = _threads()
    executed = 0
    umi_pending = capture_source
    final_report_counts: tuple[int, int] | None = None
    input_fragments: int | None = None
    raw_passes = list(cutadapt["passes"])
    if capture_source and not raw_passes:
        raw_passes = [
            {
                **copy.deepcopy(_PASS_DEFAULTS),
                "name": "UMI capture",
            }
        ]

    def execute_pass(
        spec: Mapping[str, Any],
        *,
        add_umi_capture: bool,
        synthetic: bool = False,
    ) -> None:
        nonlocal binary, executed, final_report_counts
        nonlocal input_fragments, read1, read2, version
        index = len(passes) + 1
        if binary is None:
            binary = _binary()
            version = _version(binary)
        output1 = directory / f"cutadapt-pass-{index}.R1.fastq"
        output2 = directory / f"cutadapt-pass-{index}.R2.fastq" if paired else None
        report_path = directory / f"cutadapt-pass-{index}.json"
        command = [
            binary,
            *_pass_arguments(
                spec,
                paired,
                add_umi_capture=add_umi_capture,
                umi=umi,
            ),
            "-j",
            str(threads),
            "--json",
            str(report_path),
            "-o",
            str(output1),
        ]
        if paired:
            assert output2 is not None
            command += ["-p", str(output2)]
        command += [str(read1)]
        if paired:
            assert read2 is not None
            command.append(str(read2))
        result = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
        )
        if result.returncode:
            detail = (result.stderr or result.stdout).strip()[-2000:]
            raise RuntimeError(
                f"Cutadapt pass {index} failed with exit code {result.returncode}: {detail}"
            )
        report = _read_json(report_path)
        pass_input, pass_output = _report_counts(report)
        if input_fragments is None:
            input_fragments = pass_input
        passes.append(
            {
                "index": index,
                "name": spec["name"],
                "status": "complete",
                "input_fragments": pass_input,
                "output_fragments": pass_output,
                "removed_fragments": max(0, pass_input - pass_output),
                "report": str(report_path),
                "command": list(command),
                "umi_captured": add_umi_capture,
                "synthetic": synthetic,
                "cutadapt_version": report.get("cutadapt_version"),
            }
        )
        executed += 1
        read1, read2 = output1, output2
        final_report_counts = (pass_input, pass_output)

    for spec in raw_passes:
        add_umi_capture = umi_pending
        if not _pass_has_operation(spec, add_umi_capture=add_umi_capture):
            passes.append(
                {
                    "index": len(passes) + 1,
                    "name": spec["name"],
                    "status": "skipped",
                    "input_fragments": None,
                    "output_fragments": None,
                    "removed_fragments": None,
                    "report": None,
                }
            )
            continue
        if (
            add_umi_capture
            and capture_source
            and _needs_separate_umi_capture(spec, umi)
        ):
            execute_pass(
                {
                    **copy.deepcopy(_PASS_DEFAULTS),
                    "name": "UMI capture",
                },
                add_umi_capture=True,
                synthetic=True,
            )
            umi_pending = False
            add_umi_capture = False
        execute_pass(spec, add_umi_capture=add_umi_capture)
        if add_umi_capture:
            umi_pending = False

    if input_fragments is None:
        input_fragments = _count_fastq(original_read1)
        retained_fragments = input_fragments
    else:
        assert final_report_counts is not None
        retained_fragments = final_report_counts[1]

    metadata = {
        "schema_version": VERSION,
        "sample_id": sample.get("sample_id"),
        "read_layout": "paired_end" if paired else "single_end",
        "cutadapt_version": version if executed else None,
        "umi": dict(umi),
        "passes": passes,
        "input_fragments": input_fragments,
        "retained_fragments": retained_fragments,
        "filtered_fragments": max(0, input_fragments - retained_fragments),
        "read1": str(read1),
        "read2": str(read2) if read2 else None,
    }
    with (directory / "preprocessing.json").open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, ensure_ascii=False, allow_nan=False, indent=2)
        handle.write("\n")
    return PreprocessResult(
        read1=read1,
        read2=read2,
        input_fragments=input_fragments,
        retained_fragments=retained_fragments,
        passes=tuple(passes),
        umi=dict(umi),
        cutadapt_version=version if executed else None,
    )
