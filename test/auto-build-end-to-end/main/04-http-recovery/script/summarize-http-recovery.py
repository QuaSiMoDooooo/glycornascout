#!/usr/bin/env python3
"""Purpose: Summarize installed-wheel HTTP recovery and reference build evidence.

Created: 2026-12-22
Creator: Quasimodo
Last modified: 2026-12-22
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import zipfile
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_time_file(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {"available": False, "path": str(path)}
    text = path.read_text(encoding="utf-8", errors="replace")
    fields: dict[str, Any] = {"available": True, "path": str(path)}
    patterns = {
        "elapsed_wall": r"Elapsed \(wall clock\) time \([^)]*\):\s*(.+)",
        "user_seconds": r"User time \(seconds\):\s*([0-9.]+)",
        "system_seconds": r"System time \(seconds\):\s*([0-9.]+)",
        "max_rss_kib": r"Maximum resident set size \(kbytes\):\s*([0-9]+)",
        "exit_status": r"Exit status:\s*([0-9]+)",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        if match:
            value = match.group(1).strip()
            fields[key] = int(value) if value.isdigit() else value
    return fields


def _read_tsv(archive: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    with archive.open(member) as raw:
        return list(
            csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8", newline=""), delimiter="\t")
        )


def _read_fasta(archive: zipfile.ZipFile, member: str) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current: str | None = None
    with archive.open(member) as raw:
        for line in io.TextIOWrapper(raw, encoding="utf-8", newline=""):
            text = line.strip()
            if not text:
                continue
            if text.startswith(">"):
                current = text[1:].split()[0]
                if current in sequences:
                    raise ValueError(f"duplicate FASTA record {current!r} in {member}")
                sequences[current] = []
            elif current is None:
                raise ValueError(f"sequence before header in {member}")
            else:
                sequences[current].append(text)
    return {name: "".join(parts) for name, parts in sequences.items()}


def _role_map(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item["role"]): item
        for item in manifest.get("files", [])
        if isinstance(item, dict) and "role" in item
    }


def _audit_repeat_and_trna(archive: zipfile.ZipFile, manifest: dict[str, Any]) -> dict[str, Any]:
    root = str(manifest.get("reference_root") or "reference").rstrip("/")
    roles = _role_map(manifest)
    repeat_rows = _read_tsv(archive, f"{root}/{roles['repeat_segments']['path']}")
    repeat_fasta = _read_fasta(archive, f"{root}/{roles['repeat_fasta']['path']}")
    container = repeat_fasta["Repeat_regions"]
    segment_checks = []
    spacer_lengths: Counter[int] = Counter()
    for row in repeat_rows:
        start = int(row["segment_start_0"])
        end = int(row["segment_end_0"])
        spacer_length = int(row["spacer_before_length"])
        spacer_lengths[spacer_length] += 1
        segment = container[start:end]
        spacer = row["spacer_before_sequence"]
        segment_checks.append(
            {
                "segment_order": int(row["segment_order"]),
                "reference_id": row["source_reference_id"],
                "length_matches": len(segment) == int(row["source_length"]),
                "sha256_matches": hashlib.sha256(segment.encode()).hexdigest()
                == row["source_sequence_sha256"],
                "spacer_matches": container[start - spacer_length : start] == spacer
                and len(spacer) == spacer_length,
            }
        )
    trna_rows = _read_tsv(archive, f"{root}/{roles['trna_sequences']['path']}")
    trna_fasta = _read_fasta(archive, f"{root}/{roles['trna_fasta']['path']}")
    cca_counts: Counter[str] = Counter(row["cca_added"] for row in trna_rows)
    trna_checks = []
    for row in trna_rows:
        identity = row["alignment_reference_id"]
        sequence = trna_fasta.get(identity)
        if sequence is None:
            trna_checks.append({"identity": identity, "present": False})
            continue
        post_sha = hashlib.sha256(sequence.encode()).hexdigest()
        cca_added = row["cca_added"] == "True"
        trna_checks.append(
            {
                "identity": identity,
                "present": True,
                "length_matches": len(sequence) == int(row["post_cca_length"]),
                "sha256_matches": post_sha == row["post_cca_sequence_sha256"],
                "identity_matches": identity == f"TRNA_{post_sha}",
                "cca_rule_matches": (
                    len(sequence) == int(row["source_length"]) + 3 and sequence.endswith("CCA")
                    if cca_added
                    else len(sequence) == int(row["source_length"])
                ),
            }
        )
    return {
        "repeat_container_length": len(container),
        "repeat_container_sha256": hashlib.sha256(container.encode()).hexdigest(),
        "repeat_rows": len(repeat_rows),
        "repeat_orders": sorted(int(row["segment_order"]) for row in repeat_rows),
        "repeat_total_source_length": sum(int(row["source_length"]) for row in repeat_rows),
        "repeat_total_spacer_length": sum(spacer_lengths.elements()),
        "repeat_spacer_lengths": {str(key): value for key, value in sorted(spacer_lengths.items())},
        "repeat_all_checks_passed": all(
            row["length_matches"] and row["sha256_matches"] and row["spacer_matches"]
            for row in segment_checks
        ),
        "trna_rows": len(trna_rows),
        "trna_fasta_records": len(trna_fasta),
        "trna_unique_sequences": len(set(trna_fasta.values())),
        "trna_cca_added": int(cca_counts.get("True", 0)),
        "trna_without_cca_addition": int(cca_counts.get("False", 0)),
        "trna_all_checks_passed": all(
            row.get("present")
            and row.get("length_matches")
            and row.get("sha256_matches")
            and row.get("identity_matches")
            and row.get("cca_rule_matches")
            for row in trna_checks
        ),
    }


def _compare_reference_audits(
    baseline_path: Path,
    current_path: Path,
    public_zip: Path,
) -> dict[str, Any]:
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    current = json.loads(current_path.read_text(encoding="utf-8"))
    baseline_human = next(
        row for row in baseline["audits"] if str(row["label"]).lower().startswith("human")
    )
    current_human = next(
        row for row in current["audits"] if str(row["label"]).lower().startswith("human")
    )
    ignore = {"zip", "zip_bytes", "label", "web_reference"}
    baseline_metrics = {k: v for k, v in baseline_human.items() if k not in ignore}
    current_metrics = {k: v for k, v in current_human.items() if k not in ignore}
    baseline_manifest = baseline_human["web_reference"]
    current_manifest = current_human["web_reference"]
    baseline_roles = {
        role: item.get("sha256") for role, item in _role_map(baseline_manifest).items()
    }
    current_roles = {role: item.get("sha256") for role, item in _role_map(current_manifest).items()}
    differing_roles = sorted(
        role
        for role in set(baseline_roles) | set(current_roles)
        if baseline_roles.get(role) != current_roles.get(role)
    )
    with zipfile.ZipFile(public_zip) as archive:
        manifest = json.loads(archive.read("web-reference.json").decode("utf-8"))
        repeat_trna = _audit_repeat_and_trna(archive, manifest)
    return {
        "baseline_audit": str(baseline_path),
        "current_audit": str(current_path),
        "whole_library_metrics_equal": baseline_metrics == current_metrics,
        "baseline_metrics": baseline_metrics,
        "current_metrics": current_metrics,
        "role_hashes_equal": not differing_roles,
        "role_count": len(current_roles),
        "differing_roles": differing_roles,
        "reference_revision": current_manifest.get("reference_revision"),
        "reference_schema": current_manifest.get("reference_schema"),
        "reference_snapshot": current_manifest.get("reference_snapshot"),
        "contract_version": current_manifest.get("contract_version"),
        "assembly": current_manifest.get("assembly"),
        "repeat_and_trna": repeat_trna,
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--baseline-audit", type=Path, required=True)
    parser.add_argument("--current-audit", type=Path, required=True)
    parser.add_argument("--download-dir", type=Path, default=None)
    parser.add_argument("--build-dir", type=Path, default=None)
    args = parser.parse_args()

    scratch_argument = args.scratch
    scratch = args.scratch.resolve()
    download_dir = (
        args.download_dir.resolve()
        if args.download_dir is not None
        else scratch / "reference-human"
    )
    build_dir = (
        args.build_dir.resolve() if args.build_dir is not None else scratch / "reference-build"
    )
    download_receipt_path = download_dir / "source-download.json"
    build_source_receipt_path = build_dir / "source-download.json"
    build_receipt_path = build_dir / "reference-build.json"
    lock_path = build_dir / "auto-build.lock.yml"
    public_zip = build_dir / "public-reference.zip"
    if not download_receipt_path.is_file() or not build_receipt_path.is_file():
        raise SystemExit("download and build receipts must both exist")

    download_receipt = json.loads(download_receipt_path.read_text(encoding="utf-8"))
    build_receipt = json.loads(build_receipt_path.read_text(encoding="utf-8"))
    lock = yaml.safe_load(lock_path.read_text(encoding="utf-8")) if lock_path.is_file() else {}
    installed_import_path = scratch / "logs/installed-import-final.json"
    if not installed_import_path.is_file():
        installed_import_path = scratch / "logs/installed-import.json"
    installed_import = json.loads(installed_import_path.read_text(encoding="utf-8"))
    source_rows = []
    retry_events = []
    total_bytes = 0
    status_counts: Counter[str] = Counter()
    last_attempt_outcomes: Counter[str] = Counter()
    for row in download_receipt.get("inputs", []):
        total_bytes += int(row["bytes"])
        download = row.get("download") or {}
        attempts = download.get("attempts") or []
        outcomes = [str(attempt.get("outcome")) for attempt in attempts]
        status = str(download.get("status"))
        status_counts[status] += 1
        last_outcome = str(attempts[-1].get("outcome")) if attempts else "missing"
        last_attempt_outcomes[last_outcome] += 1
        source_rows.append(
            {
                "source_id": row["source_id"],
                "role": row["role"],
                "database": row.get("database"),
                "release": row.get("release"),
                "assembly": row.get("assembly"),
                "bytes": row["bytes"],
                "requested_sha256": row.get("requested_sha256"),
                "observed_sha256": row.get("observed_sha256"),
                "checksum_matches": row.get("requested_sha256") == row.get("observed_sha256"),
                "download_status": status,
                "resumed_from": download.get("resumed_from"),
                "total_bytes": download.get("total_bytes"),
                "etag": download.get("etag"),
                "attempt_count": len(attempts),
                "attempt_outcomes": outcomes,
                "last_attempt_outcome": last_outcome,
                "last_attempt_completed_offset": (
                    attempts[-1].get("completed_offset") if attempts else None
                ),
            }
        )
        for attempt in attempts:
            if attempt.get("outcome") != "success":
                retry_events.append(
                    {
                        "source_id": row["source_id"],
                        "attempt": attempt.get("attempt"),
                        "status_code": attempt.get("status_code"),
                        "outcome": attempt.get("outcome"),
                        "message": attempt.get("message"),
                        "received_bytes": attempt.get("received_bytes"),
                        "delay_seconds": attempt.get("delay_seconds"),
                        "retry_after_seconds": attempt.get("retry_after_seconds"),
                    }
                )
    source_download_sha = _sha256(download_receipt_path)
    build_source_download_sha = (
        _sha256(build_source_receipt_path) if build_source_receipt_path.is_file() else None
    )
    build_source_receipt = (
        json.loads(build_source_receipt_path.read_text(encoding="utf-8"))
        if build_source_receipt_path.is_file()
        else None
    )

    def normalized_receipt_sha(receipt: dict[str, Any] | None, output_root: Path) -> str | None:
        if receipt is None:
            return None
        normalized = json.dumps(receipt, indent=2, sort_keys=True).replace(
            str(output_root), "<OUTPUT_DIR>"
        )
        return hashlib.sha256(normalized.encode("utf-8")).hexdigest()

    download_receipt_normalized_sha = normalized_receipt_sha(download_receipt, download_dir)
    build_receipt_normalized_sha = normalized_receipt_sha(build_source_receipt, build_dir)
    public_sha = _sha256(public_zip)
    native_path = Path(str(build_receipt.get("native_bundle", {}).get("path", "")))
    cache_states = []
    for state_path in sorted((scratch / "download-cache").rglob("*.part.json")):
        state = json.loads(state_path.read_text(encoding="utf-8"))
        part_path = state_path.with_name(state_path.name.removesuffix(".json"))
        attempts = state.get("attempts") or []
        last_attempt = attempts[-1] if attempts else {}
        cache_states.append(
            {
                "source_id": state.get("source_id"),
                "filename": state.get("filename"),
                "status": state.get("status"),
                "offset": state.get("offset"),
                "total_bytes": state.get("total_bytes"),
                "verified_sha256": state.get("verified_sha256"),
                "attempt_count": len(attempts),
                "last_attempt_outcome": last_attempt.get("outcome"),
                "last_attempt_completed_offset": last_attempt.get("completed_offset"),
                "last_attempt_requested_offset": last_attempt.get("requested_offset"),
                "part_exists": part_path.is_file(),
                "part_bytes": part_path.stat().st_size if part_path.is_file() else None,
            }
        )
    attempt1_cache_path = scratch / "logs/attempt1-cache-summary.json"
    attempt2_cache_path = scratch / "logs/attempt2-cache-summary.json"
    attempt1_cache = (
        json.loads(attempt1_cache_path.read_text(encoding="utf-8"))
        if attempt1_cache_path.is_file()
        else []
    )
    attempt2_cache = (
        json.loads(attempt2_cache_path.read_text(encoding="utf-8"))
        if attempt2_cache_path.is_file()
        else []
    )

    def log_error_line(path: Path) -> str | None:
        if not path.is_file():
            return None
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.strip().startswith("Error:"):
                return line.strip()
        return None

    def pid_value(path: Path) -> int | None:
        if not path.is_file():
            return None
        text = path.read_text(encoding="utf-8", errors="replace").strip()
        return int(text) if text.isdigit() else None

    attempt2_receipt_path = scratch / "logs/source-download-attempt2.json"
    attempt2_receipt = (
        json.loads(attempt2_receipt_path.read_text(encoding="utf-8"))
        if attempt2_receipt_path.is_file()
        else None
    )
    attempt2_sources = (
        attempt2_receipt.get("inputs", []) if isinstance(attempt2_receipt, dict) else []
    )

    summary = {
        "schema_version": 1,
        "recorded_at": datetime.now(UTC).isoformat(),
        "package_commit": args.commit,
        "wheel": {
            "path": str(args.wheel),
            "name": args.wheel.name,
            "sha256": _sha256(args.wheel),
        },
        "installed_import": installed_import,
        "download": {
            "final_offline_reuse": {
                "time": _parse_time_file(
                    scratch / "logs/human-reference-download-offline-final.time"
                ),
                "log_error_line": log_error_line(
                    scratch / "logs/human-reference-download-offline-final.log"
                ),
            },
            "historical_runs": {
                "attempt1": {
                    "pid": pid_value(scratch / "logs/human-reference-download-attempt1.pid"),
                    "time": _parse_time_file(
                        scratch / "logs/human-reference-download-attempt1.time"
                    ),
                    "log_error_line": log_error_line(
                        scratch / "logs/human-reference-download-attempt1.log"
                    ),
                    "cache_states": attempt1_cache,
                },
                "attempt2": {
                    "pid": pid_value(scratch / "logs/human-reference-download-attempt2.pid"),
                    "time": _parse_time_file(
                        scratch / "logs/human-reference-download-attempt2.time"
                    ),
                    "log_error_line": log_error_line(
                        scratch / "logs/human-reference-download-attempt2.log"
                    ),
                    "source_receipt_sha256": (
                        _sha256(attempt2_receipt_path) if attempt2_receipt_path.is_file() else None
                    ),
                    "source_count": len(attempt2_sources),
                    "total_bytes": sum(int(row.get("bytes", 0)) for row in attempt2_sources),
                    "all_checksums_match": bool(attempt2_sources)
                    and all(
                        row.get("requested_sha256") == row.get("observed_sha256")
                        for row in attempt2_sources
                    ),
                    "cache_states": attempt2_cache,
                    "known_old_wheel_issue": (
                        "attempt2 used the previous candidate wheel; verified cache reuse was "
                        "saved before the terminal attempt fields, so its historical cache "
                        "summary records last_outcome=pending. The historical receipt is kept "
                        "unchanged; final wheel verification records success."
                    ),
                },
            },
            "source_count": len(source_rows),
            "total_bytes": total_bytes,
            "all_checksums_match": all(row["checksum_matches"] for row in source_rows),
            "all_provider_url": all(
                row.get("provider") == "url" for row in download_receipt.get("inputs", [])
            ),
            "status_counts": dict(sorted(status_counts.items())),
            "last_attempt_outcome_counts": dict(sorted(last_attempt_outcomes.items())),
            "all_last_attempts_success": set(last_attempt_outcomes) == {"success"},
            "all_partial_cache_verified": (
                len(cache_states) == len(source_rows)
                and all(state["status"] == "verified" for state in cache_states)
                and all(state["last_attempt_outcome"] == "success" for state in cache_states)
            ),
            "retry_event_count": len(retry_events),
            "retry_events": retry_events,
            "sources": source_rows,
            "source_download_sha256": source_download_sha,
            "build_source_download_sha256": build_source_download_sha,
            "download_receipt_normalized_sha256": download_receipt_normalized_sha,
            "build_receipt_normalized_sha256": build_receipt_normalized_sha,
            "download_and_build_receipts_equal_except_output_dir": (
                download_receipt_normalized_sha == build_receipt_normalized_sha
            ),
            "cache_states": cache_states,
        },
        "build": {
            "time": _parse_time_file(scratch / "logs/human-reference-build-final.time"),
            "pid": pid_value(scratch / "logs/human-reference-build-final.pid"),
            "plan_reuse_failure": {
                "time": _parse_time_file(scratch / "logs/human-reference-build-plan-conflict.time"),
                "log_error_line": log_error_line(
                    scratch / "logs/human-reference-build-plan-conflict.log"
                ),
            },
            "workflow": build_receipt.get("workflow"),
            "assembly": build_receipt.get("assembly"),
            "source_download_sha256_matches": build_receipt.get("source_download_sha256")
            == source_download_sha,
            "public_bundle": {
                "path": str(public_zip),
                "bytes": public_zip.stat().st_size,
                "sha256": public_sha,
                "receipt_sha256_matches": build_receipt.get("public_bundle", {}).get("sha256")
                == public_sha,
            },
            "native_bundle": {
                "path": str(native_path),
                "exists": native_path.is_file(),
                "receipt_sha256": build_receipt.get("native_bundle", {}).get("sha256"),
            },
            "lock_sha256": _sha256(lock_path) if lock_path.is_file() else None,
            "lock_entries": len(lock.get("sources", [])) if isinstance(lock, dict) else None,
        },
        "qualification_logs": {
            "twine_check": {
                "path": str(scratch / "logs/twine-check-final.log"),
                "text": (scratch / "logs/twine-check-final.log")
                .read_text(encoding="utf-8", errors="replace")
                .strip()
                if (scratch / "logs/twine-check-final.log").is_file()
                else None,
            },
            "mypy_src": {
                "path": str(scratch / "logs/mypy-src.log"),
                "text": (scratch / "logs/mypy-src.log")
                .read_text(encoding="utf-8", errors="replace")
                .strip()
                if (scratch / "logs/mypy-src.log").is_file()
                else None,
            },
            "ruff_check": {
                "path": str(scratch / "logs/ruff-check.log"),
                "text": (scratch / "logs/ruff-check.log")
                .read_text(encoding="utf-8", errors="replace")
                .strip()
                if (scratch / "logs/ruff-check.log").is_file()
                else None,
            },
            "ruff_format_check": {
                "path": str(scratch / "logs/ruff-format-check.log"),
                "text": (scratch / "logs/ruff-format-check.log")
                .read_text(encoding="utf-8", errors="replace")
                .strip()
                if (scratch / "logs/ruff-format-check.log").is_file()
                else None,
            },
        },
        "reference_comparison": _compare_reference_audits(
            args.baseline_audit,
            args.current_audit,
            public_zip,
        ),
        "ephemeral_paths_removed_after_summary": {
            "scratch_logical": str(scratch_argument),
            "scratch_real": str(scratch.resolve()),
            "note": (
                "Large downloads, wheel, environments, native tools, compiler output and "
                "full logs live only in the dedicated scratch and are removed after this "
                "summary is written; the scratch paths are retained only as audit provenance."
            ),
        },
    }
    args.result_dir.mkdir(parents=True, exist_ok=True)
    target = args.result_dir / "http-recovery-summary.json"
    target.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
