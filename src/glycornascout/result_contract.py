"""Validate committed result receipts and their immutable public artifacts."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

from glycornascout.errors import ResultError
from glycornascout.execution import (
    open_utf8_text,
    read_utf8_text,
    require_regular_file,
    write_text_atomic,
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
DERIVED_ARTIFACT_FILES = {
    "sections": "result-sections.json",
    "distribution": "rna-distribution.json",
    "samples": "samples.tsv",
    "alignment": "alignment.tsv",
}
REQUIRED_DERIVED_ARTIFACTS = frozenset({"sections", "distribution"})
TABLE_ARTIFACTS = frozenset({"candidates", "evidence", "samples", "alignment"})
JSON_ARTIFACTS = frozenset({"annotations", "sections", "distribution"})
_PUBLIC_CANDIDATE = CANDIDATE_ID_PATTERN


@dataclass(frozen=True)
class ResultReceipt:
    """Public directory selected from a committed receipt or legacy result."""

    directory: Path
    legacy: bool
    artifacts_validated: bool
    schema_version: int = 0
    artifact_kinds: tuple[str, ...] = ()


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
    *,
    derived_kinds: Iterable[str] = (),
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Build the receipt inventory from staged files and their published paths."""
    inventory: dict[str, dict[str, Any]] = {}
    selected_derived = frozenset(derived_kinds)
    unknown = selected_derived - set(DERIVED_ARTIFACT_FILES)
    if unknown:
        raise ResultError("Unknown derived result artifacts: " + ", ".join(sorted(unknown)))
    missing_required = REQUIRED_DERIVED_ARTIFACTS - selected_derived
    if selected_derived and missing_required:
        raise ResultError(
            "Committed results must seal sections and distribution artifacts: "
            + ", ".join(sorted(missing_required))
        )
    for kind, filename in {**ARTIFACT_FILES, **DERIVED_ARTIFACT_FILES}.items():
        if kind in DERIVED_ARTIFACT_FILES and kind not in selected_derived:
            continue
        source = require_regular_file(
            staging_directory / filename,
            error_type=ResultError,
            context=f"{kind} artifact",
        )
        sha256, size = _sha256_and_size(source)
        record: dict[str, Any] = {
            "path": (PUBLIC_RESULT_DIRECTORY / filename).as_posix(),
            "sha256": sha256,
            "bytes": size,
        }
        if kind in TABLE_ARTIFACTS:
            record["rows"] = len(_tsv_rows(source, context=f"{kind} artifact"))
        elif kind == "annotations":
            record["records"] = annotation_record_count(source)
        inventory[kind] = record
    contract = candidate_contract(staging_directory / ARTIFACT_FILES["candidates"])
    _validate_evidence_candidates(
        staging_directory / ARTIFACT_FILES["evidence"],
        contract,
    )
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


def _validate_evidence_candidates(path: Path, contract: dict[str, Any]) -> None:
    """Reject evidence joins that do not resolve to the public candidate contract."""
    count = int(contract["count"])
    expected = {f"Candidate-{index:06d}" for index in range(1, count + 1)}
    try:
        with open_utf8_text(
            path,
            error_type=ResultError,
            context="evidence artifact",
            newline="",
        ) as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if "candidate_id" not in (reader.fieldnames or []):
                raise ResultError("Public evidence artifact has no candidate_id column")
            for row in reader:
                candidate_id = row.get("candidate_id") or ""
                if not _PUBLIC_CANDIDATE.fullmatch(candidate_id):
                    raise ResultError(
                        "Public evidence artifact contains a missing or non-public candidate ID"
                    )
                if candidate_id not in expected:
                    raise ResultError(
                        "Public evidence artifact references an unknown public candidate"
                    )
    except (OSError, UnicodeError, csv.Error) as error:
        raise ResultError(
            f"Could not read evidence artifact: {public_native_label(str(error))}"
        ) from None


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
    filename = {**ARTIFACT_FILES, **DERIVED_ARTIFACT_FILES}[kind]
    expected = _lexical_absolute(public_directory / filename)
    raw_path = record.get("path")
    if not isinstance(raw_path, str) or not raw_path:
        raise ResultError(f"Analysis run receipt artifact {kind!r} has no path")
    candidate = Path(raw_path).expanduser()
    if not candidate.is_absolute():
        candidate = root / candidate
    path = _lexical_absolute(candidate)
    if path != expected:
        expected_suffix = (*PUBLIC_RESULT_DIRECTORY.parts, filename)
        if path.parts[-len(expected_suffix) :] != expected_suffix:
            raise ResultError(
                f"Analysis run receipt artifact {kind!r} does not match its public path"
            )
        # Moved schema-2 tasks may still contain the old absolute task root. Only the
        # fixed task-local public suffix is accepted; the actual bytes are read from
        # the task receiving the request and remain bound by size and SHA-256.
        path = expected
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
    if kind in TABLE_ARTIFACTS:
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


def _validate_public_directory(root: Path, public_directory: Path) -> None:
    """Require the public result directory to remain physically inside the task."""
    if public_directory.is_symlink():
        raise ResultError("Public result directory must not be a symlink")
    analysis_directory = root / PUBLIC_RESULT_DIRECTORY.parent
    if analysis_directory.is_symlink():
        raise ResultError("Public result parent directory must not be a symlink")
    try:
        root_real = root.resolve(strict=True)
        public_real = public_directory.resolve(strict=True)
    except OSError as error:
        raise ResultError(
            f"Could not resolve the public result directory: {public_native_label(str(error))}"
        ) from None
    expected = root_real / PUBLIC_RESULT_DIRECTORY
    if public_real != expected or not public_real.is_dir():
        raise ResultError("Public result directory escapes the committed task directory")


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
    if payload is None:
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
                        "Analysis lifecycle is staging; public results are unavailable "
                        "before commit"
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
    schema_version = payload.get("schema_version")
    if schema_version == 2:
        expected_kinds = set(ARTIFACT_FILES)
    elif schema_version == 3:
        expected_kinds = set(ARTIFACT_FILES) | set(REQUIRED_DERIVED_ARTIFACTS)
        if not set(artifacts) <= set(ARTIFACT_FILES) | set(DERIVED_ARTIFACT_FILES):
            raise ResultError("Analysis run receipt contains an unsupported artifact kind")
        if not expected_kinds <= set(artifacts):
            raise ResultError(
                "Schema 3 receipts must inventory candidates, evidence, annotations, "
                "sections and distribution"
            )
        expected_kinds = set(artifacts)
    else:
        raise ResultError("Receipt artifact inventory requires schema_version 2 or 3")
    if set(artifacts) != expected_kinds:
        raise ResultError(
            "Analysis run receipt must inventory exactly its schema-required artifacts"
        )
    _validate_public_directory(root, public_directory)
    for kind in artifacts:
        _verify_artifact(root, public_directory, kind, artifacts[kind])
    contract = payload.get("candidate_contract")
    if not isinstance(contract, dict):
        raise ResultError("Analysis run receipt has no public candidate contract")
    if contract != candidate_contract(public_directory / ARTIFACT_FILES["candidates"]):
        raise ResultError("Committed candidate IDs do not match their receipt contract")
    _validate_evidence_candidates(
        public_directory / ARTIFACT_FILES["evidence"],
        contract,
    )
    _validate_annotation_candidates(
        public_directory / ARTIFACT_FILES["annotations"],
        contract,
    )
    return ResultReceipt(
        directory=public_directory,
        legacy=False,
        artifacts_validated=True,
        schema_version=schema_version,
        artifact_kinds=tuple(sorted(artifacts)),
    )


def _task_relative_suffix(path: Path, marker: str) -> str | None:
    """Return a task-relative path for a known marker directory or file."""
    marker_parts = Path(marker).parts
    parts = path.parts
    for index in range(len(parts) - len(marker_parts), -1, -1):
        if tuple(parts[index : index + len(marker_parts)]) == marker_parts:
            return Path(*parts[index:]).as_posix()
    return None


def migrate_result_receipt(root: Path, *, dry_run: bool = False) -> dict[str, Any]:
    """Canonicalize a moved legacy receipt without touching scientific artifacts."""
    root = _lexical_absolute(root)
    resolve_result_receipt(root)
    payload = _receipt_payload(root)
    if payload is None or payload.get("status") != "committed":
        raise ResultError("Only a committed analysis run receipt can be migrated")
    artifacts = payload.get("artifacts")
    if not isinstance(artifacts, dict):
        raise ResultError("Analysis run receipt has no artifact inventory to migrate")
    migrated = cast(dict[str, Any], json.loads(json.dumps(payload)))
    migrated_artifacts = migrated["artifacts"]
    for kind, filename in {**ARTIFACT_FILES, **DERIVED_ARTIFACT_FILES}.items():
        record = migrated_artifacts.get(kind)
        if isinstance(record, dict):
            record["path"] = (PUBLIC_RESULT_DIRECTORY / filename).as_posix()
    known_paths = {
        "configuration": "config.json",
        "effective_configuration": "effective.json",
        "public_directory": PUBLIC_RESULT_DIRECTORY.as_posix(),
        "candidates": (PUBLIC_RESULT_DIRECTORY / ARTIFACT_FILES["candidates"]).as_posix(),
        "evidence": (PUBLIC_RESULT_DIRECTORY / ARTIFACT_FILES["evidence"]).as_posix(),
        "annotations": (PUBLIC_RESULT_DIRECTORY / ARTIFACT_FILES["annotations"]).as_posix(),
        "report": "report.html",
        "motif_directory": "analysis/motif",
        "motif_receipt": "analysis/motif",
    }
    for field, marker in known_paths.items():
        value = migrated.get(field)
        if value is None:
            continue
        if not isinstance(value, str) or not value:
            raise ResultError(f"Analysis run receipt field {field!r} is not a valid path")
        path = Path(value)
        if not path.is_absolute():
            continue
        relative = _task_relative_suffix(path, marker)
        if relative is None:
            raise ResultError(
                f"Analysis run receipt field {field!r} does not match a task-local path"
            )
        migrated[field] = relative
    migrated["path_schema"] = "task-relative-v1"
    if dry_run:
        return migrated
    receipt = root / RUN_RECEIPT
    original = read_utf8_text(
        receipt,
        error_type=ResultError,
        context="analysis run receipt",
    )
    backup = root / ".glycornascout-run.pre-relative-paths.json"
    if not backup.exists():
        receipt.replace(backup)
        try:
            write_text_atomic(
                receipt,
                json.dumps(migrated, indent=2) + "\n",
                error_type=ResultError,
                context="migrated analysis run receipt",
                overwrite=False,
            )
        except BaseException:
            backup.replace(receipt)
            raise
    else:
        write_text_atomic(
            receipt,
            json.dumps(migrated, indent=2) + "\n",
            error_type=ResultError,
            context="migrated analysis run receipt",
            overwrite=True,
        )
    if original and not backup.is_file():
        raise ResultError("Analysis run receipt migration backup was not preserved")
    return migrated
