"""Validate committed result receipts and their immutable public artifacts."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from glycornascout.errors import ResultError
from glycornascout.execution import (
    open_utf8_text,
    read_utf8_text,
    require_regular_file,
)
from glycornascout.result_schema import CANDIDATE_ID_PATTERN
from glycornascout.runtime import public_native_label

RUN_RECEIPT = "glycornascout-run.json"
RUN_STATE = ".glycornascout-run-state.json"
COMPATIBILITY_MARKER = ".glycornascout-result-compatibility.json"
PACKAGED_EXAMPLE_ID = "wga-pmn-real-subset"
PUBLIC_RESULT_DIRECTORY = Path("analysis/public")
NATIVE_RESULT_DIRECTORY = Path("analysis/result")
ARTIFACT_FILES = {
    "candidates": "candidates.tsv",
    "evidence": "evidence.tsv",
    "annotations": "candidate-annotations.json",
}
_PUBLIC_CANDIDATE = CANDIDATE_ID_PATTERN


@dataclass(frozen=True)
class ResultReceipt:
    """Public directory selected from a committed receipt or legacy result."""

    directory: Path
    legacy: bool
    artifacts_validated: bool


def packaged_example_compatibility_marker(example_id: str) -> dict[str, object]:
    """Return the explicit marker used by a bundled, checksum-pinned result."""
    return {
        "schema_version": 1,
        "kind": "packaged-example",
        "status": "committed",
        "example_id": example_id,
    }


def _lexical_absolute(path: Path) -> Path:
    return Path(os.path.abspath(path.expanduser()))  # noqa: PTH100


def _sha256_and_size(path: Path) -> tuple[str, int]:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as stream:
            size = os.fstat(stream.fileno()).st_size
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
    except (OSError, RuntimeError, ValueError) as error:
        raise ResultError(
            f"Could not hash result artifact: {public_native_label(str(error))}"
        ) from None
    return digest.hexdigest(), size


def _tsv_rows(path: Path, *, context: str) -> list[dict[str, str]]:
    try:
        with open_utf8_text(
            path,
            error_type=ResultError,
            context=context,
            newline="",
        ) as stream:
            return list(csv.DictReader(stream, delimiter="\t"))
    except (OSError, UnicodeError, csv.Error) as error:
        raise ResultError(f"Could not read {context}: {public_native_label(str(error))}") from None


def candidate_contract(path: Path) -> dict[str, Any]:
    """Return the ordered public candidate namespace stored in a TSV."""
    rows = _tsv_rows(path, context="candidate artifact")
    candidate_ids: list[str] = []
    seen: set[str] = set()
    for row in rows:
        candidate_id = row.get("candidate_id") or row.get("rna_id") or ""
        if not _PUBLIC_CANDIDATE.fullmatch(candidate_id):
            raise ResultError(
                "Public candidate artifact contains a missing or non-public candidate ID"
            )
        if candidate_id in seen:
            raise ResultError(f"Public candidate artifact repeats {candidate_id}")
        seen.add(candidate_id)
        candidate_ids.append(candidate_id)
    encoded = "\n".join(candidate_ids).encode("utf-8")
    return {
        "namespace": "Candidate-NNNNNN",
        "count": len(candidate_ids),
        "first": candidate_ids[0] if candidate_ids else None,
        "last": candidate_ids[-1] if candidate_ids else None,
        "ids_sha256": hashlib.sha256(encoded).hexdigest(),
    }


def annotation_record_count(path: Path) -> int:
    """Return the number of candidate records in a public annotation file."""
    try:
        payload = json.loads(
            read_utf8_text(
                path,
                error_type=ResultError,
                context="candidate annotation artifact",
            )
        )
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(
            f"Could not read candidate annotation artifact: {public_native_label(str(error))}"
        ) from None
    if not isinstance(payload, dict) or not isinstance(payload.get("candidates"), dict):
        raise ResultError("Candidate annotation artifact must contain a candidates object")
    candidates = payload["candidates"]
    if any(not _PUBLIC_CANDIDATE.fullmatch(str(key)) for key in candidates):
        raise ResultError("Candidate annotation artifact contains a non-public candidate ID")
    return len(candidates)


def build_artifact_inventory(
    staging_directory: Path,
    public_directory: Path,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Build the receipt inventory from staged files and their published paths."""
    inventory: dict[str, dict[str, Any]] = {}
    public_directory = _lexical_absolute(public_directory)
    for kind, filename in ARTIFACT_FILES.items():
        source = require_regular_file(
            staging_directory / filename,
            error_type=ResultError,
            context=f"{kind} artifact",
        )
        target = _lexical_absolute(public_directory / filename)
        sha256, size = _sha256_and_size(source)
        record: dict[str, Any] = {
            "path": str(target),
            "sha256": sha256,
            "bytes": size,
        }
        if kind in {"candidates", "evidence"}:
            record["rows"] = len(_tsv_rows(source, context=f"{kind} artifact"))
        else:
            record["records"] = annotation_record_count(source)
        inventory[kind] = record
    contract = candidate_contract(staging_directory / ARTIFACT_FILES["candidates"])
    _validate_annotation_candidates(
        staging_directory / ARTIFACT_FILES["annotations"],
        contract,
    )
    return inventory, contract


def _validate_annotation_candidates(path: Path, contract: dict[str, Any]) -> None:
    count = int(contract["count"])
    first = contract["first"]
    last = contract["last"]
    expected = {f"Candidate-{index:06d}" for index in range(1, count + 1)}
    if count and (first != "Candidate-000001" or last != f"Candidate-{count:06d}"):
        raise ResultError("Public candidate namespace is not contiguous")
    try:
        payload = json.loads(
            read_utf8_text(
                path,
                error_type=ResultError,
                context="candidate annotation artifact",
            )
        )
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(
            f"Could not read candidate annotation artifact: {public_native_label(str(error))}"
        ) from None
    if not isinstance(payload, dict) or not isinstance(payload.get("candidates"), dict):
        raise ResultError("Candidate annotation artifact must contain a candidates object")
    unexpected = set(payload["candidates"]) - expected
    if unexpected:
        raise ResultError("Candidate annotation artifact references unknown public candidates")


def _receipt_payload(root: Path) -> dict[str, Any] | None:
    receipt = root / RUN_RECEIPT
    if not receipt.exists() and not receipt.is_symlink():
        return None
    require_regular_file(receipt, error_type=ResultError, context="analysis run receipt")
    try:
        payload = json.loads(
            read_utf8_text(
                receipt,
                error_type=ResultError,
                context="analysis run receipt",
            )
        )
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(
            f"Could not read analysis run receipt: {public_native_label(str(error))}"
        ) from None
    if not isinstance(payload, dict):
        raise ResultError("Analysis run receipt must contain a JSON object")
    return payload


def _lifecycle_payload(root: Path) -> dict[str, Any] | None:
    path = root / RUN_STATE
    if path.is_symlink():
        raise ResultError("Analysis lifecycle state must not be a symlink")
    if not path.exists():
        return None
    require_regular_file(
        path,
        error_type=ResultError,
        context="analysis lifecycle state",
    )
    try:
        payload = json.loads(
            read_utf8_text(
                path,
                error_type=ResultError,
                context="analysis lifecycle state",
            )
        )
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(
            f"Could not read analysis lifecycle state: {public_native_label(str(error))}"
        ) from None
    if not isinstance(payload, dict):
        raise ResultError("Analysis lifecycle state must contain a JSON object")
    if payload.get("schema_version") not in {1, 2}:
        raise ResultError("Analysis lifecycle state has an unsupported schema version")
    if payload.get("status") not in {"staging", "failed", "committed"}:
        raise ResultError("Analysis lifecycle state has an unsupported status")
    return payload


def _compatibility_kind(root: Path) -> str | None:
    path = root / COMPATIBILITY_MARKER
    if path.is_symlink():
        raise ResultError("Result compatibility marker must not be a symlink")
    if not path.exists():
        return None
    require_regular_file(
        path,
        error_type=ResultError,
        context="result compatibility marker",
    )
    try:
        payload = json.loads(
            read_utf8_text(
                path,
                error_type=ResultError,
                context="result compatibility marker",
            )
        )
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(
            f"Could not read result compatibility marker: {public_native_label(str(error))}"
        ) from None
    if not isinstance(payload, dict) or payload.get("schema_version") != 1:
        raise ResultError("Result compatibility marker has an unsupported schema version")
    if payload.get("status") != "committed":
        raise ResultError("Result compatibility marker is not committed")
    kind = payload.get("kind")
    if kind == "packaged-example":
        if payload.get("example_id") != PACKAGED_EXAMPLE_ID:
            raise ResultError("Packaged example compatibility marker has an unknown identifier")
        return "packaged-example"
    if kind == "legacy-result":
        if payload.get("candidate_namespace") != "native":
            raise ResultError("Legacy result compatibility marker has an invalid namespace")
        return "legacy-result"
    raise ResultError("Result compatibility marker has an unsupported kind")


def _verify_artifact(
    root: Path,
    public_directory: Path,
    kind: str,
    record: object,
) -> None:
    if not isinstance(record, dict):
        raise ResultError(f"Analysis run receipt artifact {kind!r} must be an object")
    expected = _lexical_absolute(public_directory / ARTIFACT_FILES[kind])
    raw_path = record.get("path")
    if not isinstance(raw_path, str) or not raw_path:
        raise ResultError(f"Analysis run receipt artifact {kind!r} has no path")
    candidate = Path(raw_path).expanduser()
    if not candidate.is_absolute():
        candidate = root / candidate
    path = _lexical_absolute(candidate)
    if path != expected:
        raise ResultError(f"Analysis run receipt artifact {kind!r} does not match its public path")
    require_regular_file(path, error_type=ResultError, context=f"{kind} artifact")
    expected_sha = record.get("sha256")
    expected_bytes = record.get("bytes")
    if not isinstance(expected_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", expected_sha):
        raise ResultError(f"Analysis run receipt artifact {kind!r} has no valid SHA-256")
    if type(expected_bytes) is not int or expected_bytes < 0:
        raise ResultError(f"Analysis run receipt artifact {kind!r} has no valid size")
    actual_sha, actual_bytes = _sha256_and_size(path)
    if actual_bytes != expected_bytes:
        raise ResultError(f"Committed {kind} artifact size does not match its receipt")
    if actual_sha != expected_sha:
        raise ResultError(f"Committed {kind} artifact SHA-256 does not match its receipt")
    if kind in {"candidates", "evidence"}:
        rows = record.get("rows")
        if type(rows) is not int or rows < 0:
            raise ResultError(f"Analysis run receipt artifact {kind!r} has no valid row count")
        if len(_tsv_rows(path, context=f"{kind} artifact")) != rows:
            raise ResultError(f"Committed {kind} artifact row count does not match its receipt")
    elif kind == "annotations":
        records = record.get("records")
        if type(records) is not int or records < 0:
            raise ResultError("Analysis run receipt annotations have no valid record count")
        if annotation_record_count(path) != records:
            raise ResultError("Committed annotation record count does not match its receipt")


def resolve_result_receipt(
    root: Path,
    *,
    allow_internal_staging: bool = False,
) -> ResultReceipt:
    """Select and validate the only result directory exposed by the package."""
    public_directory = root / PUBLIC_RESULT_DIRECTORY
    native_directory = root / NATIVE_RESULT_DIRECTORY
    lifecycle = _lifecycle_payload(root)
    payload = _receipt_payload(root)
    if lifecycle is not None:
        status = lifecycle.get("status")
        if status == "failed":
            raise ResultError(
                "Analysis lifecycle is failed; public results are unavailable until a "
                "successful retry commits a new receipt"
            )
        if status == "staging":
            if not allow_internal_staging:
                raise ResultError(
                    "Analysis lifecycle is staging; public results are unavailable before commit"
                )
            if payload is not None:
                raise ResultError(
                    "Analysis lifecycle is staging but a committed run receipt already exists"
                )
            if public_directory.exists() or public_directory.is_symlink():
                raise ResultError(
                    "Analysis lifecycle is staging but public result files already exist"
                )
            return ResultReceipt(
                directory=native_directory,
                legacy=False,
                artifacts_validated=False,
            )
        if status != "committed":
            raise ResultError(f"Analysis lifecycle is not committed: status={status!r}")
    if payload is None:
        if public_directory.exists() or public_directory.is_symlink():
            raise ResultError("Public results exist without a committed analysis run receipt")
        if lifecycle is not None:
            raise ResultError("Committed analysis lifecycle has no committed run receipt")
        compatibility = _compatibility_kind(root)
        if compatibility is None:
            raise ResultError(
                "Result directory has no committed run receipt or explicit compatibility marker"
            )
        return ResultReceipt(
            directory=native_directory,
            legacy=True,
            artifacts_validated=False,
        )

    status = payload.get("status")
    artifacts = payload.get("artifacts")
    if status is None:
        schema_version = payload.get("schema_version", 1)
        if type(schema_version) is not int or schema_version < 1:
            raise ResultError("Analysis run receipt has an unsupported schema version")
        if (
            lifecycle is not None
            or schema_version >= 2
            or artifacts is not None
            or public_directory.exists()
            or public_directory.is_symlink()
        ):
            raise ResultError("Analysis run receipt has no committed status")
        return ResultReceipt(
            directory=native_directory,
            legacy=True,
            artifacts_validated=False,
        )
    if status != "committed":
        raise ResultError(f"Analysis run receipt is not committed: status={status!r}")

    if artifacts is None:
        schema_version = payload.get("schema_version")
        if type(schema_version) is int and schema_version >= 2:
            raise ResultError("Committed analysis run receipt has no complete artifact inventory")
        if lifecycle is not None:
            if _compatibility_kind(root) != "legacy-result":
                raise ResultError(
                    "Committed analysis run receipt has no complete artifact inventory; "
                    "add the explicit legacy-result compatibility marker only after auditing "
                    "the saved result"
                )
            directory = native_directory if native_directory.is_dir() else public_directory
        else:
            directory = public_directory if public_directory.is_dir() else native_directory
        return ResultReceipt(
            directory=directory,
            legacy=True,
            artifacts_validated=False,
        )
    if not isinstance(artifacts, dict):
        raise ResultError("Analysis run receipt artifacts must be a JSON object")
    if set(artifacts) != set(ARTIFACT_FILES):
        raise ResultError(
            "Analysis run receipt must inventory candidates, evidence and annotations"
        )
    schema_version = payload.get("schema_version")
    if schema_version != 2:
        raise ResultError("Receipt artifact inventory requires schema_version 2")
    for kind in ARTIFACT_FILES:
        _verify_artifact(root, public_directory, kind, artifacts[kind])
    contract = payload.get("candidate_contract")
    if not isinstance(contract, dict):
        raise ResultError("Analysis run receipt has no public candidate contract")
    if contract != candidate_contract(public_directory / ARTIFACT_FILES["candidates"]):
        raise ResultError("Committed candidate IDs do not match their receipt contract")
    _validate_annotation_candidates(
        public_directory / ARTIFACT_FILES["annotations"],
        contract,
    )
    return ResultReceipt(
        directory=public_directory,
        legacy=False,
        artifacts_validated=True,
    )
