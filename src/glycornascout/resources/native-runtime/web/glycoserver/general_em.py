"""Sparse alignment-score EM for the Unified General Pipeline.

This is an independent implementation of the documented rPAL-seq assignment
contract.  It supports single-end reads and concordant paired fragments,
optional UMI grouping, compact aggregation of repeated candidate patterns,
and external sorting for full-size libraries.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Mapping

from .general_alignment_records import AlignmentCandidate, AlignmentUnit


def _finite_number(value, label: str) -> float | int:
    if isinstance(value, bool) or type(value) not in (int, float):
        raise ValueError(f"{label} must be a finite number")
    try:
        finite = math.isfinite(value)
    except (OverflowError, TypeError, ValueError) as error:
        raise ValueError(f"{label} must be a finite number") from error
    if not finite:
        raise ValueError(f"{label} must be a finite number")
    return value


@dataclass(frozen=True)
class EMConfig:
    """Parameters shared by the sparse EM implementation."""

    weight_mode: str = "AS"
    beta: float = 0.1
    gamma: float = 1.0
    per_read_delta_as: int | None = 2
    per_read_delta_nm: int | None = None
    per_read_top_k: int = 0
    max_iterations: int = 30
    relative_tolerance: float = 1e-3
    umi_expected: bool = False

    def __post_init__(self) -> None:
        if type(self.weight_mode) is not str or self.weight_mode not in {"AS", "NM"}:
            raise ValueError("weight_mode must be AS or NM")
        beta = _finite_number(self.beta, "beta")
        gamma = _finite_number(self.gamma, "gamma")
        tolerance = _finite_number(
            self.relative_tolerance, "relative_tolerance"
        )
        if beta <= 0:
            raise ValueError("beta must be a positive finite number")
        if gamma <= 0:
            raise ValueError("gamma must be a positive finite number")
        for name, value in (
            ("per_read_delta_as", self.per_read_delta_as),
            ("per_read_delta_nm", self.per_read_delta_nm),
        ):
            if value is None:
                continue
            if type(value) is not int:
                raise ValueError(f"{name} must be a non-negative integer or None")
            if value < 0:
                raise ValueError(f"{name} must be non-negative")
        if type(self.per_read_top_k) is not int or self.per_read_top_k < 0:
            raise ValueError("per_read_top_k must be a non-negative integer")
        if type(self.max_iterations) is not int or self.max_iterations < 1:
            raise ValueError("max_iterations must be a positive integer")
        if not 0 < tolerance < 1:
            raise ValueError("relative_tolerance must be between 0 and 1")
        if type(self.umi_expected) is not bool:
            raise ValueError("umi_expected must be a boolean")


@dataclass(frozen=True)
class EMResult:
    """Fractional feature counts and EM diagnostics."""

    counts: dict[str, float]
    qc: dict[str, object]


def _pruned_candidates(
    candidates: Iterable[AlignmentCandidate],
    config: EMConfig,
) -> list[AlignmentCandidate]:
    rows = list(candidates)
    if config.weight_mode == "AS":
        usable = [row for row in rows if row.alignment_score is not None]
        if not usable:
            return []
        best = max(int(row.alignment_score) for row in usable)
        if config.per_read_delta_as is not None:
            usable = [
                row
                for row in usable
                if int(row.alignment_score) >= best - config.per_read_delta_as
            ]
        usable.sort(
            key=lambda row: (
                int(row.alignment_score),
                -(
                    row.edit_distance
                    if row.edit_distance is not None
                    else -10**9
                ),
                row.feature,
            ),
            reverse=True,
        )
    else:
        usable = [row for row in rows if row.edit_distance is not None]
        if not usable:
            return []
        best = min(int(row.edit_distance) for row in usable)
        if config.per_read_delta_nm is not None:
            usable = [
                row
                for row in usable
                if int(row.edit_distance) <= best + config.per_read_delta_nm
            ]
        usable.sort(
            key=lambda row: (
                int(row.edit_distance),
                -(
                    row.alignment_score
                    if row.alignment_score is not None
                    else -10**9
                ),
                row.feature,
            )
        )
    if config.per_read_top_k:
        usable = usable[: config.per_read_top_k]
    return usable


def _merge_feature(
    target: dict[str, list[int | None]],
    candidate: AlignmentCandidate,
) -> None:
    slot = target.setdefault(candidate.feature, [None, None])
    if candidate.alignment_score is not None:
        slot[0] = (
            candidate.alignment_score
            if slot[0] is None
            else max(slot[0], candidate.alignment_score)
        )
    if candidate.edit_distance is not None:
        slot[1] = (
            candidate.edit_distance
            if slot[1] is None
            else min(slot[1], candidate.edit_distance)
        )


def _group_key(
    unit: AlignmentUnit,
    ordinal: int,
    *,
    umi_expected: bool,
) -> str:
    if umi_expected:
        if not unit.umi:
            raise ValueError("Expected UMI is missing from alignment unit")
        if not unit.sequences or any(not sequence for sequence in unit.sequences):
            raise ValueError("UMI-grouped alignment unit lacks query sequence")
        material = "\0".join(("U", unit.umi, *unit.sequences))
    else:
        if not unit.sequences or any(not sequence for sequence in unit.sequences):
            raise ValueError("Alignment unit lacks query sequence")
        material = "\0".join(
            ("Q", str(ordinal), unit.unit_id, *unit.sequences)
        )
    return hashlib.blake2b(material.encode("ascii"), digest_size=16).hexdigest()


class _PatternAccumulator:
    """Aggregate identical candidate/weight patterns before running EM."""

    def __init__(self, config: EMConfig) -> None:
        self.config = config
        self.singletons: Counter[str] = Counter()
        self.patterns: Counter[tuple[tuple[str, int], ...]] = Counter()
        self.groups = 0

    def add_group(self, features: Mapping[str, list[int | None]]) -> None:
        if self.config.weight_mode == "AS":
            values = {
                feature: int(metric[0])
                for feature, metric in features.items()
                if metric[0] is not None
            }
            if not values:
                return
            best = max(values.values())
            normalized = tuple(
                sorted(
                    (feature, value - best)
                    for feature, value in values.items()
                )
            )
        else:
            values = {
                feature: int(metric[1])
                for feature, metric in features.items()
                if metric[1] is not None
            }
            if not values:
                return
            best = min(values.values())
            normalized = tuple(
                sorted(
                    (feature, value - best)
                    for feature, value in values.items()
                )
            )
        self.groups += 1
        if len(normalized) == 1:
            self.singletons[normalized[0][0]] += 1
        else:
            self.patterns[normalized] += 1

    def estimate(self) -> EMResult:
        all_features = sorted(
            set(self.singletons)
            | {
                feature
                for pattern in self.patterns
                for feature, _delta in pattern
            }
        )
        if not all_features:
            method = (
                "as-weighted-em"
                if self.config.weight_mode == "AS"
                else "nm-weighted-em"
            )
            qc = {
                "method": method,
                "weight_mode": self.config.weight_mode,
                "usable_groups": 0,
                "singleton_groups": 0,
                "ambiguous_groups": 0,
                "unique_patterns": 0,
                "iterations": 0,
                "converged": True,
                "last_l1_change": 0.0,
                "conservation_error": 0.0,
                "parameters": asdict(self.config),
            }
            return EMResult(counts={}, qc=qc)

        weighted_patterns: list[
            tuple[int, tuple[tuple[str, float], ...]]
        ] = []
        for pattern, multiplicity in self.patterns.items():
            if self.config.weight_mode == "AS":
                weights = tuple(
                    (feature, math.exp(self.config.beta * delta))
                    for feature, delta in pattern
                )
            else:
                weights = tuple(
                    (feature, math.exp(-self.config.gamma * delta))
                    for feature, delta in pattern
                )
            weighted_patterns.append((multiplicity, weights))

        counts = {feature: 1.0 + self.singletons.get(feature, 0) for feature in all_features}
        usable = float(self.groups)
        threshold = self.config.relative_tolerance * usable
        converged = False
        last_change = 0.0
        iterations = 0
        for iterations in range(1, self.config.max_iterations + 1):
            updated = {
                feature: float(self.singletons.get(feature, 0))
                for feature in all_features
            }
            for multiplicity, weights in weighted_patterns:
                denominator = sum(counts[feature] * weight for feature, weight in weights)
                if denominator > 0:
                    for feature, weight in weights:
                        updated[feature] += (
                            multiplicity * counts[feature] * weight / denominator
                        )
                else:
                    share = multiplicity / len(weights)
                    for feature, _weight in weights:
                        updated[feature] += share
            last_change = sum(
                abs(updated[feature] - counts[feature]) for feature in all_features
            )
            counts = updated
            if last_change < threshold:
                converged = True
                break

        estimated_total = sum(counts.values())
        if estimated_total > 0 and estimated_total != usable:
            scale = usable / estimated_total
            counts = {feature: value * scale for feature, value in counts.items()}
            estimated_total = sum(counts.values())

        method = (
            "as-weighted-em"
            if self.config.weight_mode == "AS"
            else "nm-weighted-em"
        )
        qc = {
            "method": method,
            "weight_mode": self.config.weight_mode,
            "usable_groups": self.groups,
            "singleton_groups": sum(self.singletons.values()),
            "ambiguous_groups": sum(self.patterns.values()),
            "unique_patterns": len(self.patterns),
            "iterations": iterations,
            "converged": converged,
            "last_l1_change": last_change,
            "estimated_total": estimated_total,
            "conservation_error": abs(estimated_total - usable),
            "parameters": asdict(self.config),
        }
        return EMResult(
            counts={feature: counts[feature] for feature in sorted(counts)},
            qc=qc,
        )


class MemoryEMAccumulator:
    """In-memory accumulator for compact data and focused checks."""

    def __init__(self, config: EMConfig | None = None) -> None:
        self.config = config or EMConfig()
        self._ordinal = 0
        self._groups: dict[str, dict[str, list[int | None]]] = {}

    def add_unit(self, unit: AlignmentUnit) -> None:
        self._ordinal += 1
        candidates = _pruned_candidates(unit.candidates, self.config)
        if not candidates:
            return
        key = _group_key(
            unit, self._ordinal, umi_expected=self.config.umi_expected
        )
        target = self._groups.setdefault(key, {})
        for candidate in candidates:
            _merge_feature(target, candidate)

    def estimate(self) -> EMResult:
        accumulator = _PatternAccumulator(self.config)
        for features in self._groups.values():
            accumulator.add_group(features)
        return accumulator.estimate()


class ExternalEMAccumulator:
    """Disk-backed accumulator using sharded external sort for large libraries."""

    def __init__(
        self,
        work_dir: str | Path | None = None,
        config: EMConfig | None = None,
        *,
        shards: int = 32,
        sort_memory: str = "256M",
    ) -> None:
        if shards < 1:
            raise ValueError("shards must be positive")
        self.config = config or EMConfig()
        parent = Path(work_dir) if work_dir is not None else None
        if parent is not None:
            parent.mkdir(parents=True, exist_ok=True)
        self._directory = Path(
            tempfile.mkdtemp(prefix="general-em-", dir=str(parent) if parent else None)
        )
        self._sort_memory = sort_memory
        self._shards = shards
        self._handles = [
            (self._directory / f"shard-{index:03d}.tsv").open(
                "w", encoding="ascii", newline=""
            )
            for index in range(shards)
        ]
        self._ordinal = 0
        self._closed = False

    def add_unit(self, unit: AlignmentUnit) -> None:
        if self._closed:
            raise RuntimeError("EM accumulator is already closed")
        self._ordinal += 1
        candidates = _pruned_candidates(unit.candidates, self.config)
        if not candidates:
            return
        key = _group_key(
            unit, self._ordinal, umi_expected=self.config.umi_expected
        )
        payload = json.dumps(
            [
                [
                    candidate.feature,
                    candidate.alignment_score,
                    candidate.edit_distance,
                ]
                for candidate in candidates
            ],
            separators=(",", ":"),
            ensure_ascii=True,
        )
        shard = int(key[:8], 16) % self._shards
        self._handles[shard].write(f"{key}\t{payload}\n")

    def _sorted_file(self, source: Path, destination: Path) -> None:
        command = [
            "sort",
            "-T",
            str(self._directory),
            "-S",
            self._sort_memory,
            "--parallel",
            "1",
            "-o",
            str(destination),
            str(source),
        ]
        environment = os.environ.copy()
        environment["LC_ALL"] = "C"
        try:
            subprocess.run(command, check=True, env=environment)
        except FileNotFoundError as error:
            raise RuntimeError(
                "External EM accumulation requires the system sort executable"
            ) from error

    def estimate(self) -> EMResult:
        if self._closed:
            raise RuntimeError("EM accumulator is already closed")
        self._closed = True
        for handle in self._handles:
            handle.close()

        accumulator = _PatternAccumulator(self.config)
        try:
            for index in range(self._shards):
                source = self._directory / f"shard-{index:03d}.tsv"
                if source.stat().st_size == 0:
                    continue
                sorted_path = self._directory / f"shard-{index:03d}.sorted.tsv"
                self._sorted_file(source, sorted_path)
                current_key: str | None = None
                features: dict[str, list[int | None]] = {}
                with sorted_path.open("r", encoding="ascii") as handle:
                    for line in handle:
                        serialized_key, json_payload = line.rstrip("\n").split(
                            "\t", 1
                        )
                        if current_key is not None and serialized_key != current_key:
                            accumulator.add_group(features)
                            features = {}
                        current_key = serialized_key
                        for feature, alignment_score, edit_distance in json.loads(
                            json_payload
                        ):
                            _merge_feature(
                                features,
                                AlignmentCandidate(
                                    feature=feature,
                                    alignment_score=alignment_score,
                                    edit_distance=edit_distance,
                                ),
                            )
                if current_key is not None:
                    accumulator.add_group(features)
            return accumulator.estimate()
        finally:
            shutil.rmtree(self._directory, ignore_errors=True)


def estimate_alignment_units(
    units: Iterable[AlignmentUnit],
    *,
    config: EMConfig | None = None,
    work_dir: str | Path | None = None,
    shards: int = 32,
) -> EMResult:
    """Estimate fractional feature counts from alignment units.

    Passing ``work_dir`` selects disk-backed external sorting.  Use it for
    full libraries; the in-memory mode is intended for compact inputs.
    """

    config = config or EMConfig()
    accumulator: MemoryEMAccumulator | ExternalEMAccumulator
    if work_dir is None:
        accumulator = MemoryEMAccumulator(config)
    else:
        accumulator = ExternalEMAccumulator(work_dir, config, shards=shards)
    for unit in units:
        accumulator.add_unit(unit)
    return accumulator.estimate()
