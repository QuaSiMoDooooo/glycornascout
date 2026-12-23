"""Resumable HTTP source downloads with strict byte-range validation."""

from __future__ import annotations

import fcntl
import hashlib
import json
import os
import random
import re
import tempfile
import time
from collections.abc import Callable, Iterator
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from datetime import UTC, datetime
from email.utils import parsedate_to_datetime
from pathlib import Path

import httpx

from glycornascout.errors import ReferenceError, ReferenceProviderUnavailableError


@dataclass(frozen=True)
class DownloadPolicy:
    """Bounded retry and checkpoint policy for one resumable source file."""

    max_attempts: int = 64
    max_no_progress_attempts: int = 5
    max_elapsed_seconds: float = 21600.0
    backoff_base_seconds: float = 1.0
    backoff_max_seconds: float = 60.0
    read_chunk_bytes: int = 1024 * 1024
    state_update_bytes: int = 16 * 1024 * 1024
    range_chunk_bytes: int = 64 * 1024 * 1024
    max_range_segments: int = 512
    retry_status_codes: frozenset[int] = frozenset({408, 425, 429, 500, 502, 503, 504})


DEFAULT_DOWNLOAD_POLICY = DownloadPolicy()


class _RetryableError(Exception):
    def __init__(
        self,
        outcome: str,
        message: str,
        *,
        status_code: int | None = None,
        retry_after: float | None = None,
        bytes_written: int = 0,
    ) -> None:
        super().__init__(message)
        self.outcome = outcome
        self.message = message
        self.status_code = status_code
        self.retry_after = retry_after
        self.bytes_written = bytes_written


class _ProtocolError(Exception):
    def __init__(self, message: str, *, discard_partial: bool = True) -> None:
        super().__init__(message)
        self.message = message
        self.discard_partial = discard_partial


class _PermanentHTTPError(Exception):
    def __init__(self, status_code: int) -> None:
        super().__init__(f"HTTP {status_code}")
        self.status_code = status_code


class _LocalIOError(Exception):
    def __init__(self, message: str) -> None:
        super().__init__(message)
        self.message = message


class _ChecksumError(Exception):
    pass


@dataclass
class _ResumeState:
    attempts: list[dict[str, object]]
    offset: int
    etag: str | None
    total_bytes: int | None
    reset_reason: str | None = None


def _strong_etag(value: str | None) -> str | None:
    if value is None:
        return None
    candidate = value.strip()
    if not candidate or candidate.casefold().startswith("w/"):
        return None
    return candidate


def _content_length(response: httpx.Response) -> int | None:
    value = response.headers.get("Content-Length")
    if value is None:
        return None
    try:
        parsed = int(value.strip())
    except ValueError as error:
        raise _ProtocolError("Invalid Content-Length response header") from error
    if parsed < 0:
        raise _ProtocolError("Invalid Content-Length response header")
    return parsed


def _parse_content_range(value: str | None) -> tuple[int, int, int | None] | None:
    if value is None:
        return None
    match = re.fullmatch(
        r"bytes\s+([0-9]+)-([0-9]+)/([0-9]+|\*)",
        value.strip(),
        flags=re.IGNORECASE,
    )
    if match is None:
        return None
    start = int(match.group(1))
    end = int(match.group(2))
    total = None if match.group(3) == "*" else int(match.group(3))
    return start, end, total


def _parse_unsatisfied_range(value: str | None) -> int | None:
    if value is None:
        return None
    match = re.fullmatch(r"bytes\s+\*/([0-9]+)", value.strip(), flags=re.IGNORECASE)
    return int(match.group(1)) if match else None


def _retry_after_seconds(value: str | None, *, now: datetime | None = None) -> float | None:
    if value is None:
        return None
    text = value.strip()
    if not text:
        return None
    if text.isdigit():
        return float(int(text))
    try:
        parsed = parsedate_to_datetime(text)
    except (TypeError, ValueError, OverflowError):
        return None
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=UTC)
    return max(0.0, (parsed - (now or datetime.now(UTC))).total_seconds())


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        raise _LocalIOError(f"Could not read partial download {path.name}: {error}") from None
    return digest.hexdigest()


def _discard_files(*paths: Path) -> None:
    for path in paths:
        if path.is_symlink():
            raise _LocalIOError(f"Download cache file must not be a symlink: {path.name}")
    for path in paths:
        try:
            path.unlink(missing_ok=True)
        except OSError as error:
            raise _LocalIOError(
                f"Could not remove download cache file {path.name}: {error}"
            ) from None


def _write_state(path: Path, payload: dict[str, object]) -> None:
    temporary: Path | None = None
    try:
        if path.is_symlink():
            raise OSError(f"Download state path is a symlink: {path}")
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as stream:
            temporary = Path(stream.name)
            stream.write(json.dumps(payload, indent=2, sort_keys=True) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
        temporary = None
    except OSError as error:
        raise _LocalIOError(f"Could not write download state: {error}") from None
    finally:
        if temporary is not None:
            with suppress(OSError):
                temporary.unlink(missing_ok=True)


@contextmanager
def _cache_lock(directory: Path) -> Iterator[None]:
    try:
        directory.mkdir(parents=True, exist_ok=True)
        if directory.is_symlink():
            raise OSError(f"Download cache directory is a symlink: {directory}")
        lock_path = directory / ".download.lock"
        if lock_path.is_symlink():
            raise OSError(f"Download cache lock is a symlink: {lock_path}")
        with lock_path.open("a+", encoding="utf-8") as stream:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
    except OSError as error:
        raise ReferenceError(f"Local I/O error while locking download cache: {error}") from None


def _load_resume_state(
    state_path: Path,
    part_path: Path,
    *,
    identity_sha256: str,
    url_sha256: str,
    filename: str,
    expected_sha256: str,
) -> _ResumeState:
    if not state_path.exists() and not part_path.exists():
        return _ResumeState([], 0, None, None)
    if state_path.is_symlink() or part_path.is_symlink():
        raise ReferenceError("Local I/O error: download cache file must not be a symlink")
    if not state_path.is_file():
        _discard_files(part_path)
        return _ResumeState([], 0, None, None, "missing download metadata")
    try:
        raw = state_path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as error:
        raise ReferenceError(f"Local I/O error while reading download state: {error}") from None
    try:
        payload = json.loads(raw)
    except json.JSONDecodeError:
        _discard_files(part_path, state_path)
        return _ResumeState([], 0, None, None, "invalid download metadata")
    if not isinstance(payload, dict):
        _discard_files(part_path, state_path)
        return _ResumeState([], 0, None, None, "invalid download metadata")
    attempts_raw = payload.get("attempts")
    attempts = (
        [dict(row) for row in attempts_raw if isinstance(row, dict)]
        if isinstance(attempts_raw, list)
        else []
    )
    if (
        payload.get("schema_version") != 1
        or payload.get("identity_sha256") != identity_sha256
        or payload.get("url_sha256") != url_sha256
        or payload.get("filename") != filename
        or payload.get("expected_sha256") != (expected_sha256 or None)
    ):
        _discard_files(part_path, state_path)
        return _ResumeState([], 0, None, None, "download metadata identity differs")
    offset_raw = payload.get("offset")
    total_raw = payload.get("total_bytes")
    etag_raw = payload.get("etag")
    if (
        type(offset_raw) is not int
        or offset_raw < 0
        or (total_raw is not None and (type(total_raw) is not int or total_raw < 1))
        or (
            etag_raw is not None
            and (not isinstance(etag_raw, str) or _strong_etag(etag_raw) is None)
        )
    ):
        _discard_files(part_path, state_path)
        return _ResumeState([], 0, None, None, "invalid download metadata")
    if payload.get("status") == "checksum_failed":
        _discard_files(part_path, state_path)
        return _ResumeState(attempts, 0, None, None, "discarded checksum-failed partial")
    if not part_path.is_file():
        if part_path.exists():
            _discard_files(part_path, state_path)
            return _ResumeState(attempts, 0, None, None, "invalid partial path")
        return _ResumeState(attempts, 0, None, None, "partial file missing")
    try:
        actual = part_path.stat().st_size
    except OSError as error:
        raise ReferenceError(
            f"Local I/O error while inspecting partial download: {error}"
        ) from None
    exceeds_total = total_raw is not None and actual > int(total_raw)
    if exceeds_total or actual < int(offset_raw):
        _discard_files(part_path, state_path)
        return _ResumeState(attempts, 0, None, None, "partial size differs from metadata")
    complete_with_pinned_checksum = (
        total_raw is not None and actual == int(total_raw) and bool(expected_sha256)
    )
    if actual > 0 and (
        total_raw is None or (etag_raw is None and not complete_with_pinned_checksum)
    ):
        _discard_files(part_path, state_path)
        return _ResumeState(attempts, 0, None, None, "no strong validator or total length")
    return _ResumeState(
        attempts,
        actual,
        etag_raw if isinstance(etag_raw, str) else None,
        int(total_raw) if total_raw is not None else None,
    )


def _retry_delay(
    policy: DownloadPolicy,
    attempt_number: int,
    retry_after: float | None,
) -> float:
    exponential = min(
        policy.backoff_max_seconds,
        policy.backoff_base_seconds * (2 ** max(0, attempt_number - 1)),
    )
    jittered = exponential * random.uniform(0.5, 1.0)
    return float(max(jittered, retry_after or 0.0))


def download_resumable(
    client: httpx.Client,
    *,
    url: str,
    cache_directory: Path,
    source_id: str,
    filename: str,
    identity_sha256: str,
    expected_sha256: str,
    redacted_url: str,
    sanitize: Callable[[str], str],
    publish: Callable[[Path, str, dict[str, object]], None],
    policy: DownloadPolicy | None = None,
    sleep: Callable[[float], None] | None = None,
    monotonic: Callable[[], float] | None = None,
    restart: bool = False,
    allow_network: bool = True,
) -> dict[str, object]:
    """Download one URL with validated resume state and atomic publication."""
    selected = policy or DEFAULT_DOWNLOAD_POLICY
    sleep_fn = sleep or time.sleep
    clock = monotonic or time.monotonic
    expected = expected_sha256.casefold()
    url_sha256 = hashlib.sha256(url.encode("utf-8")).hexdigest()
    part_path = cache_directory / f"{filename}.part"
    state_path = cache_directory / f"{filename}.part.json"
    with _cache_lock(cache_directory):
        if restart:
            _discard_files(part_path, state_path)
        state = _load_resume_state(
            state_path,
            part_path,
            identity_sha256=identity_sha256,
            url_sha256=url_sha256,
            filename=filename,
            expected_sha256=expected,
        )
        attempts = state.attempts
        offset = state.offset
        saved_etag = state.etag
        saved_total = state.total_bytes
        report: dict[str, object] = {
            "schema_version": 1,
            "source_id": source_id,
            "filename": filename,
            "url": redacted_url,
            "url_sha256": url_sha256,
            "expected_sha256": expected or None,
            "resumed_from": offset,
            "cache_reset": state.reset_reason,
            "attempts": attempts,
        }

        def save_state(status: str, observed_sha256: str | None = None) -> None:
            payload: dict[str, object] = {
                "schema_version": 1,
                "source_id": source_id,
                "filename": filename,
                "identity_sha256": identity_sha256,
                "url_sha256": url_sha256,
                "redacted_url": redacted_url,
                "expected_sha256": expected or None,
                "offset": offset,
                "total_bytes": saved_total,
                "etag": saved_etag,
                "status": status,
                "verified_sha256": observed_sha256,
                "attempts": attempts,
            }
            try:
                _write_state(state_path, payload)
            except _LocalIOError as error:
                raise ReferenceError(
                    f"Local I/O error during download of {source_id}: {sanitize(error.message)}"
                ) from None

        def finish(observed: str, status: str) -> dict[str, object]:
            report.update(
                {
                    "status": status,
                    "observed_sha256": observed,
                    "total_bytes": saved_total,
                    "etag": saved_etag,
                }
            )
            try:
                publish(part_path, observed, report)
            except ReferenceError:
                raise
            except OSError as error:
                raise ReferenceError(
                    f"Local I/O error while publishing {source_id}: {sanitize(str(error))}"
                ) from None
            return report

        if offset > 0 and saved_total is not None and offset == saved_total:
            try:
                observed = _sha256_file(part_path)
            except _LocalIOError as error:
                raise ReferenceError(
                    f"Local I/O error during download of {source_id}: {sanitize(error.message)}"
                ) from None
            if expected and observed != expected:
                _discard_files(part_path, state_path)
                offset = 0
                saved_etag = None
                saved_total = None
                report["cache_reset"] = "complete partial failed checksum"
            else:
                if attempts and attempts[-1].get("outcome") == "pending":
                    attempts[-1]["outcome"] = "success"
                    attempts[-1]["completed_offset"] = offset
                save_state("verified", observed)
                return finish(observed, "reused-partial")
        if not allow_network:
            raise ReferenceError(
                f"Network download is disabled and source is not cached: {source_id}/{filename}"
            )

        started = clock()
        attempts_made = 0
        no_progress_attempts = 0
        while attempts_made < selected.max_attempts:
            remaining = selected.max_elapsed_seconds - (clock() - started)
            if remaining <= 0:
                raise ReferenceProviderUnavailableError(
                    f"Download failed for {source_id}: total time limit reached"
                )
            attempts_made += 1
            before_offset = offset
            attempt_record: dict[str, object] = {
                "attempt": len(attempts) + 1,
                "pid": os.getpid(),
                "started_at": datetime.now(UTC).isoformat(),
                "requested_offset": offset,
                "if_range": saved_etag if offset else None,
                "outcome": "pending",
            }
            attempts.append(attempt_record)
            retry_error: _RetryableError | None = None
            try:
                headers: dict[str, str] = {}
                requested_range_end: int | None = None
                if offset:
                    if saved_etag is None or saved_total is None:
                        _discard_files(part_path, state_path)
                        offset = 0
                        saved_etag = None
                        saved_total = None
                    else:
                        requested_range_end = min(
                            offset + selected.range_chunk_bytes - 1,
                            saved_total - 1,
                        )
                        headers = {
                            "Range": f"bytes={offset}-{requested_range_end}",
                            "If-Range": saved_etag,
                        }
                range_segments = 0
                while True:
                    range_segments += 1
                    if range_segments > selected.max_range_segments:
                        raise _RetryableError(
                            "range_segment_limit",
                            "server returned too many consecutive partial ranges",
                        )
                    with client.stream("GET", url, headers=headers) as response:
                        status = response.status_code
                        attempt_record["status_code"] = status
                        if status == 416:
                            content_range = response.headers.get("Content-Range")
                            advertised_total = _parse_unsatisfied_range(content_range)
                            response_etag = _strong_etag(response.headers.get("ETag"))
                            try:
                                complete = (
                                    offset > 0
                                    and saved_total is not None
                                    and saved_etag is not None
                                    and response_etag == saved_etag
                                    and advertised_total == saved_total
                                    and part_path.is_file()
                                    and not part_path.is_symlink()
                                    and part_path.stat().st_size == saved_total
                                )
                            except OSError as error:
                                raise _LocalIOError(
                                    f"Could not inspect partial download: {error}"
                                ) from None
                            if complete:
                                observed = _sha256_file(part_path)
                                if expected and observed != expected:
                                    _discard_files(part_path, state_path)
                                    offset = 0
                                    saved_etag = None
                                    saved_total = None
                                    raise _RetryableError(
                                        "range_complete_checksum_mismatch",
                                        "complete partial failed final checksum",
                                        status_code=416,
                                    )
                                attempt_record["outcome"] = "range-complete-verified"
                                save_state("verified", observed)
                                return finish(observed, "completed")
                            if offset == 0:
                                raise _PermanentHTTPError(416)
                            _discard_files(part_path, state_path)
                            offset = 0
                            saved_etag = None
                            saved_total = None
                            raise _RetryableError(
                                "range_not_satisfiable_restart",
                                "HTTP 416 did not confirm a complete partial download",
                                status_code=416,
                            )
                        if status in selected.retry_status_codes:
                            raise _RetryableError(
                                "retryable_http",
                                f"HTTP {status}",
                                status_code=status,
                                retry_after=_retry_after_seconds(
                                    response.headers.get("Retry-After")
                                ),
                            )
                        if status not in {200, 206}:
                            raise _PermanentHTTPError(status)
                        encoding = response.headers.get("Content-Encoding", "").strip().casefold()
                        if encoding not in {"", "identity"}:
                            raise _ProtocolError(
                                f"unsupported HTTP Content-Encoding {encoding!r}",
                                discard_partial=True,
                            )
                        response_etag = _strong_etag(response.headers.get("ETag"))
                        content_length = _content_length(response)
                        if status == 200:
                            if "content-range" in response.headers:
                                raise _ProtocolError(
                                    "HTTP 200 response included Content-Range",
                                    discard_partial=True,
                                )
                            if offset:
                                attempt_record["range_ignored"] = True
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                            saved_etag = response_etag
                            saved_total = content_length
                            segment_length = content_length
                            append = False
                            part_start = 0
                        else:
                            if offset <= 0:
                                raise _ProtocolError(
                                    "HTTP 206 response arrived for a full request",
                                    discard_partial=False,
                                )
                            if response_etag is None or saved_etag is None:
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                                raise _RetryableError(
                                    "validator_missing",
                                    "HTTP 206 response lacks a strong ETag",
                                )
                            if response_etag != saved_etag:
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                                raise _RetryableError(
                                    "validator_changed",
                                    "HTTP 206 response ETag differs from saved validator",
                                )
                            parsed_range = _parse_content_range(
                                response.headers.get("Content-Range")
                            )
                            if parsed_range is None:
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                                raise _RetryableError(
                                    "invalid_content_range",
                                    "HTTP 206 response has an invalid Content-Range",
                                )
                            range_start, range_end, range_total = parsed_range
                            if (
                                range_start != offset
                                or range_end < range_start
                                or range_total is None
                                or range_end >= range_total
                                or requested_range_end is None
                                or range_end > requested_range_end
                            ):
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                                raise _RetryableError(
                                    "invalid_content_range",
                                    "HTTP 206 Content-Range does not match the requested offset",
                                )
                            if saved_total is not None and range_total != saved_total:
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                                raise _RetryableError(
                                    "object_size_changed",
                                    "HTTP 206 total length differs from saved metadata",
                                )
                            expected_segment = range_end - range_start + 1
                            if content_length is not None and content_length != expected_segment:
                                _discard_files(part_path, state_path)
                                offset = 0
                                saved_etag = None
                                saved_total = None
                                raise _RetryableError(
                                    "invalid_content_length",
                                    "HTTP 206 Content-Length differs from Content-Range",
                                )
                            saved_total = range_total
                            segment_length = expected_segment
                            append = True
                            part_start = offset
                        save_state("downloading")
                        received = 0
                        last_state_update = 0
                        try:
                            with part_path.open("ab" if append else "wb") as stream:
                                iterator = (
                                    iter((response.content,))
                                    if response.is_stream_consumed
                                    else response.iter_raw()
                                )
                                while True:
                                    try:
                                        raw_chunk = next(iterator)
                                    except StopIteration:
                                        break
                                    except httpx.HTTPError as error:
                                        offset = part_start + received
                                        raise _RetryableError(
                                            "transport_error",
                                            sanitize(str(error)),
                                            bytes_written=received,
                                        ) from None
                                    except OSError as error:
                                        offset = part_start + received
                                        raise _RetryableError(
                                            "transport_io",
                                            sanitize(str(error)),
                                            bytes_written=received,
                                        ) from None
                                    if not raw_chunk:
                                        continue
                                    for chunk_start in range(
                                        0, len(raw_chunk), selected.read_chunk_bytes
                                    ):
                                        chunk = raw_chunk[
                                            chunk_start : chunk_start + selected.read_chunk_bytes
                                        ]
                                        if clock() - started >= selected.max_elapsed_seconds:
                                            offset = part_start + received
                                            raise _RetryableError(
                                                "time_budget",
                                                "total download time limit reached",
                                                bytes_written=received,
                                            )
                                        if (
                                            segment_length is not None
                                            and received + len(chunk) > segment_length
                                        ):
                                            raise _ProtocolError(
                                                "response body exceeds declared segment length"
                                            )
                                        if (
                                            saved_total is not None
                                            and part_start + received + len(chunk) > saved_total
                                        ):
                                            raise _ProtocolError(
                                                "response body exceeds declared length"
                                            )
                                        try:
                                            stream.write(chunk)
                                            received += len(chunk)
                                            if (
                                                received - last_state_update
                                                >= selected.state_update_bytes
                                            ):
                                                stream.flush()
                                                offset = part_start + received
                                                save_state("downloading")
                                                last_state_update = received
                                        except OSError as error:
                                            raise _LocalIOError(
                                                f"Could not write partial download: {error}"
                                            ) from None
                                try:
                                    stream.flush()
                                except OSError as error:
                                    raise _LocalIOError(
                                        f"Could not flush partial download: {error}"
                                    ) from None
                        except OSError as error:
                            raise _LocalIOError(
                                f"Could not open partial download: {error}"
                            ) from None
                        if segment_length is not None and received != segment_length:
                            offset = part_start + received
                            if saved_total is not None and offset > saved_total:
                                offset = part_start
                            save_state("failed")
                            if received < segment_length:
                                raise _RetryableError(
                                    "truncated_body",
                                    f"received {received} of {segment_length} expected bytes",
                                    bytes_written=received,
                                )
                            raise _ProtocolError("response body exceeds expected segment length")
                        offset = part_start + received
                        if saved_total is None:
                            saved_total = offset
                        if offset < saved_total:
                            save_state("downloading")
                            if received == 0:
                                raise _RetryableError(
                                    "zero_progress_range",
                                    "HTTP 206 returned an empty range",
                                    status_code=status,
                                )
                            if status != 206 or saved_etag is None:
                                raise _ProtocolError("incomplete HTTP 200 response body")
                            requested_range_end = min(
                                offset + selected.range_chunk_bytes - 1,
                                saved_total - 1,
                            )
                            headers = {
                                "Range": f"bytes={offset}-{requested_range_end}",
                                "If-Range": saved_etag,
                            }
                            continue
                        observed = _sha256_file(part_path)
                        try:
                            actual_size = part_path.stat().st_size
                        except OSError as error:
                            raise _LocalIOError(
                                f"Could not inspect partial download: {error}"
                            ) from None
                        if saved_total is not None and actual_size != saved_total:
                            raise _ProtocolError("partial download size differs from total length")
                        if expected and observed != expected:
                            _discard_files(part_path, state_path)
                            raise _ChecksumError(f"SHA-256 mismatch for {source_id}: {filename}")
                        attempt_record["outcome"] = "success"
                        attempt_record["received_bytes"] = received
                        attempt_record["completed_offset"] = offset
                        save_state("verified", observed)
                        return finish(observed, "downloaded")
            except _RetryableError as error:
                retry_error = error
                attempt_record["outcome"] = error.outcome
                attempt_record["message"] = sanitize(error.message)
                if error.status_code is not None:
                    attempt_record["status_code"] = error.status_code
                if error.retry_after is not None:
                    attempt_record["retry_after_seconds"] = error.retry_after
                if error.bytes_written:
                    attempt_record["received_bytes"] = error.bytes_written
                save_state("failed")
            except _PermanentHTTPError as error:
                attempt_record["outcome"] = "permanent_http"
                attempt_record["message"] = f"HTTP {error.status_code}"
                save_state("failed")
                raise ReferenceError(
                    f"Download failed for {source_id}: HTTP {error.status_code}"
                ) from None
            except _ProtocolError as error:
                attempt_record["outcome"] = "protocol_error"
                attempt_record["message"] = sanitize(error.message)
                if error.discard_partial:
                    try:
                        _discard_files(part_path, state_path)
                    except _LocalIOError as discard_error:
                        raise ReferenceError(
                            f"Local I/O error during download of {source_id}: "
                            f"{sanitize(discard_error.message)}"
                        ) from None
                    offset = 0
                    saved_etag = None
                    saved_total = None
                save_state("failed")
                raise ReferenceError(
                    f"Download failed for {source_id}: {sanitize(error.message)}"
                ) from None
            except _ChecksumError as error:
                attempt_record["outcome"] = "checksum_error"
                attempt_record["message"] = sanitize(str(error))
                with suppress(ReferenceError):
                    save_state("checksum_failed")
                raise ReferenceError(str(error)) from None
            except _LocalIOError as error:
                attempt_record["outcome"] = "local_io_error"
                attempt_record["message"] = sanitize(error.message)
                with suppress(ReferenceError):
                    save_state("failed")
                raise ReferenceError(
                    f"Local I/O error during download of {source_id}: {sanitize(error.message)}"
                ) from None
            except httpx.HTTPError as error:
                retry_error = _RetryableError("transport_error", sanitize(str(error)))
                attempt_record["outcome"] = retry_error.outcome
                attempt_record["message"] = retry_error.message
                save_state("failed")
            if retry_error is not None:
                progressed = offset > before_offset
                no_progress_attempts = 0 if progressed else no_progress_attempts + 1
                if (
                    no_progress_attempts >= selected.max_no_progress_attempts
                    or attempts_made >= selected.max_attempts
                ):
                    detail = sanitize(retry_error.message)
                    retained = (
                        f"partial download state retained at {cache_directory}"
                        if part_path.is_file()
                        else f"download diagnostics retained at {state_path}"
                    )
                    raise ReferenceProviderUnavailableError(
                        f"Download failed for {source_id} after {attempts_made} "
                        f"attempt(s): {detail}; {retained}"
                    ) from None
                delay = _retry_delay(selected, attempts_made, retry_error.retry_after)
                remaining = selected.max_elapsed_seconds - (clock() - started)
                if remaining <= 0 or delay >= remaining:
                    raise ReferenceProviderUnavailableError(
                        f"Download failed for {source_id}: retry delay exceeds remaining "
                        "time budget"
                    ) from None
                attempt_record["delay_seconds"] = delay
                save_state("failed")
                sleep_fn(delay)
        raise ReferenceProviderUnavailableError(
            f"Download failed for {source_id} after {attempts_made} attempt(s)"
        )
