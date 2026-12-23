"""Cross-database species resolution and reference source planning."""

from __future__ import annotations

import errno
import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import tempfile
import time
from collections.abc import Iterator
from contextlib import contextmanager, suppress
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, cast
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

import httpx
import yaml

from glycornascout.catalog import GENERAL_PIPELINE, RT_STOP, get_workflow, workflow_by_id
from glycornascout.distribution import ensure_supported_platform
from glycornascout.errors import (
    ConfigurationError,
    MissingReferenceRolesError,
    ReferenceError,
    SpeciesResolutionError,
)
from glycornascout.execution import (
    OutputDirectoryTransaction,
    normalize_absolute_path,
    require_regular_file,
    validate_utf8_source,
    write_text_atomic,
)
from glycornascout.http_download import DownloadPolicy, download_resumable
from glycornascout.runtime import (
    RuntimePaths,
    activated_runtime,
    call_native_workflow,
    native_design,
    public_native_label,
    public_reference_bundle,
)

SPECIES_ALIASES: dict[str, tuple[str, ...]] = {
    "human": (
        "human",
        "homo sapiens",
        "homo_sapiens",
        "hs",
        "hg38",
        "grch38",
    ),
    "mouse": ("mouse", "mus musculus", "mus_musculus", "mm", "mm10", "mm39", "grcm39"),
    "rat": ("rat", "rattus norvegicus", "rattus_norvegicus", "rn6", "grcr8"),
    "zebrafish": (
        "zebrafish",
        "danio rerio",
        "danio_rerio",
        "grc z11",
        "grcz11",
    ),
    "fruit-fly": (
        "fruit-fly",
        "fruit fly",
        "drosophila melanogaster",
        "drosophila_melanogaster",
        "dm6",
        "bdgp6",
    ),
    "yeast": ("yeast", "saccharomyces cerevisiae", "saccharomyces_cerevisiae", "r64"),
    "arabidopsis": (
        "arabidopsis",
        "arabidopsis thaliana",
        "arabidopsis_thaliana",
        "tair10",
    ),
}

COMBINED_SOURCES = {
    "source__rfam-family-fastas": "rfam.fa.gz",
    "source__rnacentral-metadata-pages": "rnacentral.json.gz",
}
DOWNLOAD_MAX_ATTEMPTS = 64
DOWNLOAD_MAX_NO_PROGRESS_ATTEMPTS = 5
DOWNLOAD_MAX_ELAPSED_SECONDS = 21600.0
DOWNLOAD_BACKOFF_BASE_SECONDS = 1.0
DOWNLOAD_BACKOFF_MAX_SECONDS = 60.0
DOWNLOAD_READ_CHUNK_BYTES = 1024 * 1024
DOWNLOAD_STATE_UPDATE_BYTES = 16 * 1024 * 1024
DOWNLOAD_RANGE_CHUNK_BYTES = 64 * 1024 * 1024
DOWNLOAD_CONNECT_TIMEOUT_SECONDS = 30.0
DOWNLOAD_READ_TIMEOUT_SECONDS = 120.0
DOWNLOAD_WRITE_TIMEOUT_SECONDS = 60.0
DOWNLOAD_POOL_TIMEOUT_SECONDS = 30.0
DOWNLOAD_POLICY = DownloadPolicy(
    max_attempts=DOWNLOAD_MAX_ATTEMPTS,
    max_no_progress_attempts=DOWNLOAD_MAX_NO_PROGRESS_ATTEMPTS,
    max_elapsed_seconds=DOWNLOAD_MAX_ELAPSED_SECONDS,
    backoff_base_seconds=DOWNLOAD_BACKOFF_BASE_SECONDS,
    backoff_max_seconds=DOWNLOAD_BACKOFF_MAX_SECONDS,
    read_chunk_bytes=DOWNLOAD_READ_CHUNK_BYTES,
    state_update_bytes=DOWNLOAD_STATE_UPDATE_BYTES,
    range_chunk_bytes=DOWNLOAD_RANGE_CHUNK_BYTES,
)
AUTO_BUILD_LOCK = "auto-build.lock.yml"


def _download_sleep(seconds: float) -> None:
    """Sleep between retries through one testable boundary."""
    time.sleep(seconds)


def _native_source_workflow(public_id: str) -> str:
    """Use the registered rPAL source contract for General references."""
    return "rPAL-seq" if get_workflow(public_id).public_id == GENERAL_PIPELINE else public_id


def _core_source_design(
    public_id: str,
    species: str,
    assembly: str,
    *,
    reference_input_schema: str,
) -> dict[str, Any]:
    """Select the fixed human Cell21 method contract for core source builds."""
    fields: dict[str, Any] = {
        "species": species,
        "assembly": assembly,
        "reference_source": "custom",
        "reference_input_schema": reference_input_schema,
    }
    if workflow_by_id(public_id).public_id == RT_STOP and species == "human":
        from glycoserver.reference_contracts import PAPERLIKE_REVISION, PAPERLIKE_SCHEMA

        fields.update(
            reference_revision=PAPERLIKE_REVISION,
            reference_schema=PAPERLIKE_SCHEMA,
        )
    return native_design(_native_source_workflow(public_id), **fields)


def _canonical_json_sha256(value: object) -> str:
    encoded = json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _expected_source_sha256(
    item: SourcePlanItem,
    *,
    filename: str | None = None,
    index: int | None = None,
) -> str:
    if filename is not None and item.sha256_by_filename:
        return item.sha256_by_filename.get(filename, "").casefold()
    if index is not None and item.sha256_by_index:
        if 0 <= index < len(item.sha256_by_index):
            return item.sha256_by_index[index].casefold()
        return ""
    return item.sha256.casefold()


def _verify_source(
    path: Path,
    item: SourcePlanItem,
    *,
    filename: str | None = None,
    index: int | None = None,
) -> None:
    expected = _expected_source_sha256(item, filename=filename or path.name, index=index)
    if not expected:
        return
    digest = hashlib.sha256()
    try:
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        message = public_native_label(str(error))
        raise ReferenceError(f"Could not read source {item.source_id}: {message}") from None
    if digest.hexdigest() != expected:
        raise ReferenceError(f"SHA-256 mismatch for {item.source_id}: {path.name}")


def _source_filename(filename: str) -> str:
    if (
        not filename
        or filename in {".", ".."}
        or Path(filename).name != filename
        or "\\" in filename
    ):
        raise ReferenceError(f"Unsafe source filename: {filename!r}")
    return filename


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _source_identity(item: SourcePlanItem) -> str:
    """Hash stable origin identity without making cache paths depend on expectations."""
    payload = {
        "source_id": item.source_id,
        "role": item.role,
        "provider": item.provider,
        "urls": item.urls,
        "local_source": item.local_source if item.provider == "local" else None,
        "filenames": item.filenames,
        "expected_records": item.expected_records,
        "database": item.database,
        "release": item.release,
        "assembly": item.assembly,
        "accession": item.accession,
        "snapshot": item.snapshot,
        "archive_schema_version": item.archive_schema_version,
        "archive_url": item.archive_url,
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _species_lock_id(value: str) -> str:
    """Normalize benign slug separator differences for lock matching."""
    return re.sub(r"[-_]+", "-", value.strip().casefold())


def _redact_url(value: str) -> str:
    """Remove credentials, query values and fragments from a public URL record."""
    try:
        split = urlsplit(value)
        port = f":{split.port}" if split.port is not None else ""
    except ValueError:
        return "<invalid-url>"
    hostname = split.hostname or ""
    if ":" in hostname:
        hostname = f"[{hostname}]"
    netloc = f"{hostname}{port}"
    if split.scheme:
        return urlunsplit((split.scheme, netloc, split.path, "", ""))
    return split.path


def _redact_url_text(value: str) -> str:
    """Redact URL-like fragments in low-level error messages."""
    return re.sub(
        r"https?://[^\s'\"<>]+",
        lambda match: _redact_url(match.group(0).rstrip(".,);]")),
        value,
    )


def _source_destination(item: SourcePlanItem) -> Path:
    default_name = item.filenames[0] if item.filenames else _source_filename(item.name)
    value = item.destination or f"source/{default_name}"
    destination = Path(value)
    if (
        destination.is_absolute()
        or "\\" in value
        or not destination.parts
        or any(part in {"", ".", ".."} for part in destination.parts)
    ):
        raise ReferenceError(f"Unsafe source destination: {value!r}")
    return destination


def _source_cache_directory(plan: AutoBuildPlan, item: SourcePlanItem) -> Path:
    destination = _source_destination(item)
    slug = re_slug(item.source_id)[:48] or "source"
    return plan.output_dir / destination.parent / f"{slug}-{_source_identity(item)[:16]}"


def _download_cache_root() -> Path:
    """Locate the persistent cache used only for resumable partial downloads."""
    configured = os.environ.get("GLYCORNASCOUT_DOWNLOAD_CACHE")
    if configured:
        return Path(configured).expanduser().resolve()
    home = os.environ.get("GLYCORNASCOUT_HOME")
    if home:
        return Path(home).expanduser().resolve() / "source-download-cache"
    xdg = os.environ.get("XDG_CACHE_HOME")
    if xdg:
        return Path(xdg).expanduser().resolve() / "glycornascout" / "source-download-cache"
    return Path.home() / ".cache" / "glycornascout" / "source-download-cache"


def _download_cache_directory(
    item: SourcePlanItem,
    filename: str,
    url: str,
    expected_sha256: str,
    index: int | None,
) -> Path:
    """Key partial download state by source identity, URL and expected digest."""
    payload = {
        "identity_sha256": _source_identity(item),
        "filename": filename,
        "url_sha256": hashlib.sha256(url.encode("utf-8")).hexdigest(),
        "expected_sha256": expected_sha256.casefold(),
        "index": index,
    }
    file_key = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()[:32]
    return _download_cache_root() / file_key


def _method_source_cache_root() -> Path:
    """Locate the persistent cache shared with the native reference compiler."""
    configured = os.environ.get("GLYCORNASCOUT_METHOD_SOURCE_CACHE")
    if configured:
        return Path(configured).expanduser().resolve()
    home = os.environ.get("GLYCORNASCOUT_HOME")
    if home:
        return Path(home).expanduser() / "runtime/method-reference-sources"
    xdg = os.environ.get("XDG_CACHE_HOME")
    if xdg:
        return Path(xdg).expanduser() / "glycornascout" / "runtime" / "method-reference-sources"
    return Path.home() / ".cache" / "glycornascout" / "runtime" / "method-reference-sources"


def _required_method_sources(
    runtime: RuntimePaths | None, plan: AutoBuildPlan
) -> list[dict[str, str]]:
    """Return fixed method sources required by the selected reference build."""
    if plan.species.canonical != "human":
        return []
    if workflow_by_id(plan.workflow).public_id != RT_STOP:
        return []
    if runtime is None or not hasattr(runtime, "webserver_root"):
        raise ReferenceError("The fixed method source contract is unavailable for this runtime")
    contract_path = (
        Path(runtime.webserver_root)
        / "glycoserver"
        / "source_compiler"
        / "config"
        / "method-reference-sources.json"
    )
    try:
        payload = json.loads(contract_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        message = public_native_label(_redact_url_text(str(error)))
        raise ReferenceError(
            f"Could not read the fixed method source contract: {message}"
        ) from None
    rows = payload.get("sources") if isinstance(payload, dict) else None
    if not isinstance(rows, list) or not rows:
        raise ReferenceError("The fixed method source contract is empty or invalid")
    result: list[dict[str, str]] = []
    for row in rows:
        if not isinstance(row, dict):
            raise ReferenceError("The fixed method source contract contains an invalid entry")
        identifier = row.get("id")
        relative = row.get("path")
        digest = row.get("sha256")
        source_url = row.get("source_url")
        if (
            not isinstance(identifier, str)
            or not identifier
            or not isinstance(relative, str)
            or not relative
            or not isinstance(digest, str)
            or len(digest) != 64
            or any(character not in "0123456789abcdefABCDEF" for character in digest)
            or not isinstance(source_url, str)
            or not source_url
        ):
            raise ReferenceError(
                f"The fixed method source contract has invalid fields: {identifier!r}"
            )
        candidate = Path(relative)
        if (
            candidate.is_absolute()
            or "\\" in relative
            or any(part in {"", ".", ".."} for part in relative.split("/"))
        ):
            raise ReferenceError(f"Unsafe fixed method source path: {relative!r}")
        result.append(
            {
                "id": identifier,
                "path": relative,
                "sha256": digest.casefold(),
                "source_url": source_url,
            }
        )
    return result


def _source_provenance_path(target: Path) -> Path:
    return target.with_name(f"{target.name}.source.json")


def _source_provenance(
    item: SourcePlanItem,
    target: Path,
    observed_sha256: str,
    *,
    download: dict[str, object] | None = None,
) -> dict[str, object]:
    payload: dict[str, object] = {
        "schema_version": 1,
        "source_id": item.source_id,
        "role": item.role,
        "provider": item.provider,
        "urls": [_redact_url(url) for url in item.urls],
        "local_source": item.local_source if item.provider == "local" else None,
        "requested_sha256": (_expected_source_sha256(item, filename=target.name) or None),
        "observed_sha256": observed_sha256,
        "bytes": target.stat().st_size,
        "identity_sha256": _source_identity(item),
        "database": item.database or None,
        "release": item.release or None,
        "assembly": item.assembly or None,
        "accession": item.accession or None,
        "snapshot": item.snapshot or None,
        "checksum_status": item.checksum_status,
        "archive": {
            "schema_version": item.archive_schema_version,
            "url": _redact_url(item.archive_url) if item.archive_url else None,
            "sha256": item.archive_sha256 or None,
            "bytes": item.archive_bytes,
        }
        if item.archive_url
        else None,
    }
    if download is not None:
        payload["download"] = download
    return payload


def _write_source_provenance(
    item: SourcePlanItem,
    target: Path,
    observed_sha256: str,
    *,
    download: dict[str, object] | None = None,
) -> None:
    path = _source_provenance_path(target)
    payload = _source_provenance(item, target, observed_sha256, download=download)
    write_text_atomic(
        path,
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        error_type=ReferenceError,
        context=f"source provenance for {item.source_id}",
    )


def _source_provenance_record(
    item: SourcePlanItem,
    target: Path,
    observed_sha256: str,
) -> dict[str, object]:
    """Read the persisted provenance so download diagnostics stay in the receipt."""
    path = _source_provenance_path(target)
    if not path.is_file():
        return _source_provenance(item, target, observed_sha256)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ReferenceError(
            f"Source provenance is unreadable for {item.source_id}: {error}"
        ) from None
    if not isinstance(payload, dict):
        raise ReferenceError(f"Source provenance is invalid for {item.source_id}")
    return payload


def _verify_cached_source(target: Path, item: SourcePlanItem) -> str:
    provenance_path = _source_provenance_path(target)
    if (
        target.is_symlink()
        or provenance_path.is_symlink()
        or not target.is_file()
        or not provenance_path.is_file()
    ):
        raise ReferenceError(
            f"Source cache has no matching provenance: {item.source_id}/{target.name}"
        )
    try:
        payload = json.loads(provenance_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ReferenceError(
            f"Source cache provenance is unreadable for {item.source_id}: {error}"
        ) from None
    identity = _source_identity(item)
    if not isinstance(payload, dict) or payload.get("identity_sha256") != identity:
        raise ReferenceError(
            f"Source cache belongs to a different origin: {item.source_id}/{target.name}"
        )
    try:
        observed = _sha256(target)
    except OSError as error:
        raise ReferenceError(
            f"Local I/O error while reading cached source {item.source_id}: {error}"
        ) from None
    if payload.get("observed_sha256") != observed:
        raise ReferenceError(
            f"SHA-256 mismatch from cache provenance: {item.source_id}/{target.name}"
        )
    expected = _expected_source_sha256(item, filename=target.name)
    if expected and observed != expected:
        raise ReferenceError(f"SHA-256 mismatch for {item.source_id}: {target.name}")
    return observed


def _install_staged_source(staged: Path, target: Path, observed_sha256: str) -> None:
    """Atomically install a verified staged file, copying across filesystems."""
    if target.is_symlink():
        raise ReferenceError(f"Source cache destination must not be a symlink: {target}")
    try:
        os.link(staged, target)
        return
    except OSError as error:
        if error.errno not in {errno.EXDEV, errno.EPERM, errno.EACCES, errno.EOPNOTSUPP}:
            raise ReferenceError(
                f"Local I/O error while installing {target.name}: {error}"
            ) from None
    temporary: Path | None = None
    try:
        with (
            tempfile.NamedTemporaryFile(
                mode="wb",
                dir=target.parent,
                prefix=f".{target.name}.",
                suffix=".install",
                delete=False,
            ) as destination,
            staged.open("rb") as source,
        ):
            temporary = Path(destination.name)
            digest = hashlib.sha256()
            for chunk in iter(lambda: source.read(8 * 1024 * 1024), b""):
                destination.write(chunk)
                digest.update(chunk)
            destination.flush()
            os.fsync(destination.fileno())
        if digest.hexdigest() != observed_sha256:
            raise ReferenceError(f"SHA-256 mismatch while installing {target.name}")
        temporary.replace(target)
        temporary = None
    except ReferenceError:
        raise
    except OSError as error:
        raise ReferenceError(f"Local I/O error while installing {target.name}: {error}") from None
    finally:
        if temporary is not None:
            with suppress(OSError):
                temporary.unlink(missing_ok=True)


def _publish_verified_source(
    staged: Path,
    target: Path,
    item: SourcePlanItem,
    observed_sha256: str,
    report: dict[str, object],
    *,
    overwrite: bool,
) -> None:
    """Publish a verified source and provenance with rollback of replaced files."""
    provenance = _source_provenance_path(target)
    if target.exists() and not overwrite:
        raise ReferenceError(f"Source cache destination already exists: {target.name}")
    backups: list[tuple[Path, Path]] = []
    target_installed = False
    try:
        for path in (target, provenance):
            if path.exists():
                if path.is_symlink():
                    raise ReferenceError(f"Source cache file must not be a symlink: {path.name}")
                backup = path.with_name(f".{path.name}.backup-{os.getpid()}-{time.time_ns()}")
                path.replace(backup)
                backups.append((path, backup))
        _install_staged_source(staged, target, observed_sha256)
        target_installed = True
        _write_source_provenance(
            item,
            target,
            observed_sha256,
            download=report,
        )
    except BaseException:
        if target_installed:
            with suppress(OSError):
                target.unlink(missing_ok=True)
        for original, backup in reversed(backups):
            with suppress(OSError):
                if backup.exists():
                    original.unlink(missing_ok=True)
                    backup.replace(original)
        raise
    else:
        for _, backup in backups:
            with suppress(OSError):
                backup.unlink(missing_ok=True)


@contextmanager
def _download_lock(directory: Path) -> Iterator[None]:
    lock_path = directory / ".source-download.lock"
    with lock_path.open("a+", encoding="utf-8") as stream:
        fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


def _metadata_page(
    page: Any,
    seen: set[str],
    total: int | None,
    *,
    expected_records: int | None = None,
) -> int:
    if not isinstance(page, dict) or not isinstance(page.get("entries"), list):
        raise ReferenceError("RNAcentral returned an invalid metadata response")
    hits = page.get("hitCount")
    if type(hits) is not int or hits < 1 or (total is not None and total != hits):
        raise ReferenceError("RNAcentral returned an invalid or changing hit count")
    if expected_records is not None and hits != expected_records:
        raise ReferenceError(
            f"RNAcentral returned {hits} records; the pinned snapshot requires {expected_records}"
        )
    for entry in page["entries"]:
        name = entry.get("id") if isinstance(entry, dict) else None
        if not isinstance(name, str) or not name or name in seen:
            raise ReferenceError("RNAcentral metadata contains a missing or duplicate record ID")
        seen.add(name)
    return hits


@dataclass(frozen=True)
class SpeciesResolution:
    """Canonical and provider-facing species identity."""

    requested: str
    canonical: str
    scientific_name: str
    aliases: tuple[str, ...]
    core: bool

    def as_dict(self) -> dict[str, object]:
        """Return a serializable record."""
        return asdict(self)


@dataclass
class SourcePlanItem:
    """One upstream source required by an auto-build plan."""

    source_id: str
    role: str
    name: str
    format: str
    urls: list[str] = field(default_factory=list)
    sha256: str = ""
    sha256_by_filename: dict[str, str] = field(default_factory=dict)
    sha256_by_index: list[str] = field(default_factory=list)
    expected_records: int | None = None
    multiple: bool = False
    destination: str = ""
    reason: str = ""
    filenames: list[str] = field(default_factory=list)
    provider: str = "url"
    local_source: str | None = None
    database: str = ""
    release: str = ""
    assembly: str = ""
    accession: str = ""
    snapshot: str = ""
    checksum_status: str = "unpinned"
    archive_schema_version: int | None = None
    archive_url: str = ""
    archive_sha256: str = ""
    archive_bytes: int | None = None

    @property
    def resolvable(self) -> bool:
        """Return whether the source can be resolved without manual editing."""
        if self.provider == "local":
            return bool(self.local_source and Path(self.local_source).is_file())
        return bool(self.urls) and all(self.urls)

    @property
    def pinned(self) -> bool:
        """Return whether every expected source artifact has a predeclared digest."""
        if self.sha256_by_filename:
            return bool(self.filenames) and all(
                self.sha256_by_filename.get(filename) for filename in self.filenames
            )
        if self.sha256_by_index:
            return self.checksum_status in {"pinned", "snapshot"}
        return bool(self.sha256)


def _rnacentral_archive_contract_errors(item: SourcePlanItem) -> list[str]:
    """Return missing or malformed immutable snapshot fields."""
    errors: list[str] = []
    if item.archive_schema_version != 1:
        errors.append("schema_version must be 1")
    try:
        archive_url = urlsplit(item.archive_url)
        if archive_url.scheme not in {"http", "https"} or not archive_url.netloc:
            errors.append("archive URL must be an HTTP(S) URL")
    except ValueError:
        errors.append("archive URL is invalid")
    if not re.fullmatch(r"[0-9a-fA-F]{64}", item.archive_sha256):
        errors.append("archive SHA-256 must contain 64 hexadecimal digits")
    if type(item.archive_bytes) is not int or item.archive_bytes < 1:
        errors.append("archive size must be a positive integer")
    return errors


def _validate_rnacentral_snapshot_pages(
    page_rows: list[dict[str, Any]],
    item: SourcePlanItem,
    *,
    expected_records: int | None,
    size: int,
) -> tuple[int, list[str]]:
    """Validate archive and cache page sets with one canonical contract."""
    if expected_records is None or expected_records < 1:
        raise ReferenceError(f"{item.source_id}: snapshot record count is missing or invalid")
    if item.expected_records is not None and expected_records != item.expected_records:
        raise ReferenceError(
            f"{item.source_id}: snapshot contains {expected_records} records; "
            f"the source lock requires {item.expected_records}"
        )
    if item.sha256_by_index and len(page_rows) != len(item.sha256_by_index):
        raise ReferenceError(f"{item.source_id}: snapshot page count differs from the source lock")
    seen: set[str] = set()
    canonical: list[str] = []
    for page_index, page in enumerate(page_rows):
        total = _metadata_page(
            page,
            seen,
            expected_records,
            expected_records=item.expected_records,
        )
        if len(page.get("entries", [])) != min(size, total - page_index * size):
            raise ReferenceError(f"{item.source_id}: snapshot page {page_index} is incomplete")
        expected_page = _expected_source_sha256(item, index=page_index)
        if item.sha256_by_index and not expected_page:
            raise ReferenceError(
                f"{item.source_id}: source lock has no digest for page {page_index}"
            )
        page_sha = _canonical_json_sha256(page)
        if expected_page and page_sha != expected_page:
            raise ReferenceError(
                f"{item.source_id}: snapshot page {page_index} differs from the source lock"
            )
        canonical.append(page_sha)
    if len(seen) != expected_records:
        raise ReferenceError(
            f"{item.source_id}: snapshot contains {len(seen)} records; "
            f"the source lock requires {expected_records}"
        )
    return expected_records, canonical


def _validate_rnacentral_snapshot_archive(
    payload: object,
    item: SourcePlanItem,
    species: str,
    *,
    size: int,
) -> tuple[list[dict[str, Any]], int, list[str]]:
    """Validate the immutable archive manifest and all canonical page hashes."""
    if not isinstance(payload, dict):
        raise ReferenceError(f"{item.source_id}: snapshot archive has no JSON object manifest")
    page_rows_raw = payload.get("pages")
    records = payload.get("records")
    page_count = payload.get("page_count")
    if (
        payload.get("schema_version") != item.archive_schema_version
        or payload.get("snapshot") != item.snapshot
        or payload.get("species") != species
        or type(records) is not int
        or type(page_count) is not int
        or not isinstance(page_rows_raw, list)
        or page_count != len(page_rows_raw)
    ):
        raise ReferenceError(
            f"{item.source_id}: immutable snapshot manifest differs from its lock "
            f"(snapshot={item.snapshot!r}, species={species!r})"
        )
    page_rows: list[dict[str, Any]] = []
    for page_index, page in enumerate(page_rows_raw):
        if not isinstance(page, dict):
            raise ReferenceError(
                f"{item.source_id}: snapshot page {page_index} is not a JSON object"
            )
        page_rows.append(page)
    validated_records, canonical = _validate_rnacentral_snapshot_pages(
        page_rows,
        item,
        expected_records=records,
        size=size,
    )
    return page_rows, validated_records, canonical


@dataclass
class AutoBuildPlan:
    """Resolved source list and whether it can be downloaded without user input."""

    workflow: str
    species: SpeciesResolution
    assembly: str
    output_dir: Path
    sources: list[SourcePlanItem]
    manual_required: list[str] = field(default_factory=list)
    source_metadata: dict[str, object] = field(default_factory=dict)

    @property
    def executable(self) -> bool:
        """Return whether every source has an explicit URL."""
        return bool(self.sources) and not self.manual_required

    @property
    def integrity(self) -> dict[str, object]:
        """Summarize predeclared, dynamic and unpinned source coverage."""
        static_pinned = [
            item.source_id
            for item in self.sources
            if item.pinned and item.checksum_status != "snapshot"
        ]
        dynamic_snapshot = [
            item.source_id
            for item in self.sources
            if item.pinned and item.checksum_status == "snapshot"
        ]
        dynamic_observed = [
            item.source_id
            for item in self.sources
            if item.checksum_status == "dynamic" and item.source_id not in dynamic_snapshot
        ]
        classified = set(static_pinned) | set(dynamic_snapshot) | set(dynamic_observed)
        unpinned = [item.source_id for item in self.sources if item.source_id not in classified]
        return {
            "source_count": len(self.sources),
            "static_pinned_count": len(static_pinned),
            "dynamic_snapshot_count": len(dynamic_snapshot),
            "dynamic_observed_count": len(dynamic_observed),
            "unpinned_count": len(unpinned),
            "static_pinned_sources": static_pinned,
            "dynamic_snapshot_sources": dynamic_snapshot,
            "dynamic_observed_sources": dynamic_observed,
            "unpinned_sources": unpinned,
        }

    def as_dict(self) -> dict[str, object]:
        """Return a serializable plan."""
        payload = asdict(self)
        rows = payload.get("sources")
        if isinstance(rows, list):
            for row in rows:
                if isinstance(row, dict) and isinstance(row.get("urls"), list):
                    row["urls"] = [_redact_url(str(url)) for url in row["urls"]]
        payload["species"] = self.species.as_dict()
        payload["output_dir"] = str(self.output_dir)
        payload["executable"] = self.executable
        payload["integrity"] = self.integrity
        payload["workflow_name"] = workflow_by_id(self.workflow).display_name
        return payload


def normalize_name(value: str) -> str:
    """Normalize a scientific or common species name for alias matching."""
    return " ".join(value.strip().casefold().replace("_", " ").replace("-", " ").split())


def resolve_species(name: str, runtime: RuntimePaths | None = None) -> SpeciesResolution:
    """Resolve a common name, scientific name, assembly alias or core taxonomy."""
    normalized = normalize_name(name)
    for canonical, aliases in SPECIES_ALIASES.items():
        if normalized in {normalize_name(alias) for alias in aliases}:
            scientific = canonical.replace("-", " ").title()
            scientific = {
                "human": "Homo sapiens",
                "mouse": "Mus musculus",
                "rat": "Rattus norvegicus",
                "zebrafish": "Danio rerio",
                "fruit-fly": "Drosophila melanogaster",
                "yeast": "Saccharomyces cerevisiae",
                "arabidopsis": "Arabidopsis thaliana",
            }[canonical]
            return SpeciesResolution(name, canonical, scientific, aliases, True)
    if runtime is not None:
        with activated_runtime(runtime):
            from glycoserver.source_compiler import source_contract

            for row in source_contract.config("species.json"):
                values = {
                    normalize_name(row["species"]),
                    normalize_name(row.get("scientific_name", "")),
                }
                if normalized in values:
                    return SpeciesResolution(
                        name,
                        row["species"],
                        row.get("scientific_name", row["species"]),
                        tuple(filter(None, (row["species"], row.get("scientific_name", "")))),
                        bool(row.get("core")),
                    )
    slug = re_slug(name)
    return SpeciesResolution(name, slug, name.strip(), (name,), False)


def re_slug(value: str) -> str:
    """Create a conservative provider slug from a free-text species name."""
    text = normalize_name(value).replace(" ", "_")
    safe = "".join(character for character in text if character.isalnum() or character in "._-")
    return safe or "custom-species"


class SpeciesAliasResolver:
    """Resolve aliases and optionally query Ensembl for a scientific name."""

    def __init__(
        self,
        runtime: RuntimePaths | None = None,
        *,
        client: httpx.Client | None = None,
    ) -> None:
        self.runtime = runtime
        self.client = client

    def resolve(self, value: str) -> SpeciesResolution:
        """Resolve an alias using local sources first."""
        return resolve_species(value, self.runtime)

    def resolve_ensembl(self, value: str) -> SpeciesResolution:
        """Resolve a species through the official Ensembl REST endpoint."""
        local = self.resolve(value)
        if local.core:
            return local
        client = self.client or httpx.Client(
            timeout=httpx.Timeout(30.0),
            headers={"User-Agent": "GlycoRNAScout/0.1"},
        )
        try:
            response = client.get(
                "https://rest.ensembl.org/lookup/name/" + httpx.URL(value).path.rsplit("/", 1)[-1],
                params={"content-type": "application/json"},
            )
            if response.status_code == 404:
                raise ReferenceError(
                    f"Ensembl could not resolve species {value!r}. "
                    "Supply an explicit auto-build YAML."
                )
            response.raise_for_status()
            payload = response.json()
        except httpx.HTTPError as error:
            raise ReferenceError(f"Ensembl species resolution failed: {error}") from error
        finally:
            if self.client is None:
                client.close()
        scientific = payload.get("name") or payload.get("species") or value
        canonical = re_slug(payload.get("species") or scientific)
        return SpeciesResolution(value, canonical, scientific, (value, scientific), False)


class AutoBuildManager:
    """Build an explicit source plan and download declared original files."""

    def __init__(self, runtime: RuntimePaths) -> None:
        self.runtime = runtime

    def resolve(self, value: str) -> SpeciesResolution:
        """Resolve a species without network access."""
        return resolve_species(value)

    def plan(
        self,
        workflow_name: str,
        species_name: str,
        output_dir: str | Path,
        *,
        spec_file: str | Path | None = None,
        allow_network: bool = True,
    ) -> AutoBuildPlan:
        """Create a source plan from the frozen Web contract or explicit YAML."""
        workflow = get_workflow(workflow_name)
        species = self.resolve(species_name)
        destination = normalize_absolute_path(
            output_dir,
            error_type=ReferenceError,
            context="auto-build output directory",
        )
        if spec_file is not None:
            return self._apply_source_lock(
                self._explicit_plan(workflow.id, species, destination, Path(spec_file)),
                Path(spec_file),
            )
        reusable_spec = destination / "auto-build.yml"
        if not allow_network and reusable_spec.is_file() and not reusable_spec.is_symlink():
            return self._apply_source_lock(
                self._explicit_plan(workflow.id, species, destination, reusable_spec),
                reusable_spec,
            )
        if not species.core:
            from glycornascout.ensembl_autobuild import (
                ENSEMBL_ONLY_WORKFLOWS,
                EnsemblOnlyBuilder,
            )

            if workflow.id in ENSEMBL_ONLY_WORKFLOWS:
                try:
                    return EnsemblOnlyBuilder(self.runtime).plan(
                        workflow.name,
                        species_name,
                        destination,
                        allow_network=allow_network,
                    )
                except (SpeciesResolutionError, MissingReferenceRolesError) as error:
                    template = self.manual_template(workflow.name, species, str(error))
                    return AutoBuildPlan(
                        workflow=workflow.id,
                        species=species,
                        assembly="",
                        output_dir=destination,
                        sources=template,
                        manual_required=[item.source_id for item in template],
                        source_metadata={
                            "builder": "prepared-role",
                            "provider": "prepared-role",
                            "scientific_name": species.scientific_name,
                            "species_label": species.scientific_name,
                            "manual_reason": str(error),
                        },
                    )
            if not allow_network:
                raise ReferenceError(
                    "Offline planning for this non-core workflow requires an explicit "
                    f"auto-build YAML at {destination / 'auto-build.yml'} or via --spec."
                )
            template = self.manual_template(
                workflow.name,
                species,
                "The species is outside the seven registered genomes. Fill provider URLs.",
            )
            return AutoBuildPlan(
                workflow=workflow.id,
                species=species,
                assembly="",
                output_dir=destination,
                sources=template,
                manual_required=[
                    item.source_id for item in template if item.reason and not item.urls
                ],
            )
        with activated_runtime(self.runtime):
            from glycoserver.source_compiler import source_contract

            spec = source_contract.species_spec(species.canonical)
            rows = call_native_workflow(
                _native_source_workflow(workflow.public_id),
                source_contract.requirements,
                species.canonical,
            )
            from glycoserver import rfam_sources

            rfam = call_native_workflow(
                _native_source_workflow(workflow.public_id),
                rfam_sources.family_details,
                species.canonical,
            )
            lock_factory = getattr(source_contract, "source_lock", None)
            lock_payload = lock_factory() if callable(lock_factory) else {}
            source_snapshot = (
                str(lock_payload.get("source_snapshot", ""))
                if isinstance(lock_payload, dict)
                else ""
            )
            sources: list[SourcePlanItem] = []
            missing: list[str] = []
            for row in rows:
                urls: list[str] = []
                filenames: list[str] = []
                provider = "url"
                local_source = None
                if row["source_id"] == "rfam-family-fastas":
                    provider = "rfam"
                    filenames = [item["filename"] for item in rfam]
                    urls = [rfam_sources.DIRECTORY_URL + filename for filename in filenames]
                elif row["source_id"] == "rnacentral-metadata-pages":
                    provider = "rnacentral-pages"
                    if row.get("source_url"):
                        urls = [str(row["source_url"])]
                    else:
                        from glycoserver import rnacentral_sources

                        urls = [rnacentral_sources.source_url(species.canonical)]
                    filenames = ["RNAcentral-response-pages.json"]
                elif row.get("source_url"):
                    urls = [row["source_url"]]
                    filenames = [row["name"]]
                elif row["source_id"] == "adapter":
                    provider = "local"
                    adapter = Path(__file__).with_name("resources") / "surface-seq-adapter.fa"
                    local_source = str(adapter)
                    filenames = [row["name"]]
                item = SourcePlanItem(
                    source_id=row["source_id"],
                    role=row["role"],
                    name=row["name"],
                    format=row["format"],
                    urls=urls,
                    multiple=bool(row.get("multiple")),
                    destination=f"source/{filenames[0] if filenames else row['name']}",
                    reason=""
                    if urls or local_source
                    else "The frozen source contract has no direct URL.",
                    filenames=filenames,
                    provider=provider,
                    local_source=local_source,
                    database=str(row.get("database") or ""),
                    release=str(row.get("release") or ""),
                    assembly=str(row.get("assembly") or ""),
                    accession=str(row.get("accession") or ""),
                    snapshot=str(row.get("snapshot") or ""),
                    sha256=str(
                        row.get("sha256")
                        or (_sha256(Path(local_source)) if local_source is not None else "")
                    ),
                    sha256_by_filename={
                        str(name): str(digest)
                        for name, digest in cast(
                            dict[str, str], row.get("sha256_by_filename") or {}
                        ).items()
                    },
                    sha256_by_index=[
                        str(digest) for digest in cast(list[str], row.get("sha256_by_index") or [])
                    ],
                    expected_records=(
                        int(row["expected_records"])
                        if row.get("expected_records") is not None
                        else None
                    ),
                    checksum_status=str(
                        row.get("checksum_status")
                        or (
                            "snapshot"
                            if row.get("sha256_by_index")
                            else "pinned"
                            if row.get("sha256_by_filename") or row.get("sha256")
                            else "unpinned"
                        )
                    ),
                    archive_schema_version=(
                        int(row["archive_schema_version"])
                        if row.get("archive_schema_version") is not None
                        else None
                    ),
                    archive_url=str(row.get("archive_url") or ""),
                    archive_sha256=str(row.get("archive_sha256") or ""),
                    archive_bytes=(
                        int(row["archive_bytes"]) if row.get("archive_bytes") is not None else None
                    ),
                )
                if not item.resolvable:
                    missing.append(item.source_id)
                sources.append(item)
        return AutoBuildPlan(
            workflow=workflow.id,
            species=species,
            assembly=spec["assembly"],
            output_dir=destination,
            sources=sources,
            manual_required=missing,
            source_metadata={
                "provider": "bundled-source-lock",
                "source_snapshot": source_snapshot,
            },
        )

    def _explicit_plan(
        self,
        workflow: str,
        species: SpeciesResolution,
        output_dir: Path,
        spec_file: Path,
    ) -> AutoBuildPlan:
        selected_spec = normalize_absolute_path(
            spec_file,
            error_type=ConfigurationError,
            context="auto-build specification",
        )
        require_regular_file(
            selected_spec,
            error_type=ConfigurationError,
            context="Auto-build specification",
        )
        try:
            payload = yaml.safe_load(selected_spec.read_text(encoding="utf-8"))
        except yaml.YAMLError as error:
            mark = getattr(error, "problem_mark", None)
            location = f" at line {mark.line + 1}" if mark else ""
            raise ConfigurationError(f"Invalid auto-build YAML{location}") from None
        except (OSError, UnicodeError) as error:
            message = public_native_label(str(error))
            raise ConfigurationError(
                f"Could not read auto-build specification: {message}"
            ) from None
        if not isinstance(payload, dict):
            raise ConfigurationError("Auto-build specification must be a YAML object")
        declared_workflow = payload.get("workflow")
        if not isinstance(declared_workflow, str) or get_workflow(declared_workflow).id != workflow:
            raise ConfigurationError("Auto-build workflow differs from the analysis workflow")
        source_metadata = _explicit_source_metadata(payload)
        declared_species = payload.get("species")
        resolved_species = species
        if declared_species is not None:
            if not isinstance(declared_species, str):
                raise ConfigurationError("Auto-build species must be a string")
            resolved_species = self.resolve(declared_species)
            if resolved_species.canonical != species.canonical:
                raise ConfigurationError("Auto-build species differs from the analysis species")
        resolved_species = _restore_explicit_species(
            resolved_species,
            declared_species,
            source_metadata,
        )
        assembly = payload.get("assembly")
        if not isinstance(assembly, str) or not 1 <= len(assembly.strip()) <= 120:
            raise ConfigurationError("Explicit auto-build requires an assembly label")
        rows = payload.get("sources")
        if not isinstance(rows, list) or not rows:
            raise ConfigurationError("Auto-build specification requires a sources list")
        sources: list[SourcePlanItem] = []
        missing: list[str] = []
        for index, row in enumerate(rows, 1):
            if not isinstance(row, dict):
                raise ConfigurationError(f"auto-build sources[{index}] must be an object")
            urls = row.get("urls", [])
            if isinstance(urls, str):
                urls = [urls]
            if not isinstance(urls, list) or not all(isinstance(url, str) for url in urls):
                raise ConfigurationError(f"auto-build sources[{index}].urls must be strings")
            filenames = row.get("filenames", [])
            if isinstance(filenames, str):
                filenames = [filenames]
            if not isinstance(filenames, list) or not all(
                isinstance(filename, str) for filename in filenames
            ):
                raise ConfigurationError(f"auto-build sources[{index}].filenames must be strings")
            sha256_by_filename = row.get("sha256_by_filename", {})
            if not isinstance(sha256_by_filename, dict) or not all(
                isinstance(name, str) and isinstance(digest, str)
                for name, digest in sha256_by_filename.items()
            ):
                raise ConfigurationError(
                    f"auto-build sources[{index}].sha256_by_filename must be a string map"
                )
            sha256_by_index = row.get("sha256_by_index", [])
            if not isinstance(sha256_by_index, list) or not all(
                isinstance(digest, str) for digest in sha256_by_index
            ):
                raise ConfigurationError(
                    f"auto-build sources[{index}].sha256_by_index must be a string list"
                )
            expected_records = row.get("expected_records")
            if expected_records is not None and (
                type(expected_records) is not int or expected_records < 0
            ):
                raise ConfigurationError(
                    f"auto-build sources[{index}].expected_records must be a non-negative integer"
                )
            archive_schema_version = row.get("archive_schema_version")
            if archive_schema_version is not None and type(archive_schema_version) is not int:
                raise ConfigurationError(
                    f"auto-build sources[{index}].archive_schema_version must be an integer"
                )
            archive_url = row.get("archive_url")
            if archive_url is not None and not isinstance(archive_url, str):
                raise ConfigurationError(
                    f"auto-build sources[{index}].archive_url must be a string"
                )
            archive_sha256 = row.get("archive_sha256")
            if archive_sha256 is not None and not isinstance(archive_sha256, str):
                raise ConfigurationError(
                    f"auto-build sources[{index}].archive_sha256 must be a string"
                )
            archive_bytes = row.get("archive_bytes")
            if archive_bytes is not None and (type(archive_bytes) is not int or archive_bytes < 1):
                raise ConfigurationError(
                    f"auto-build sources[{index}].archive_bytes must be a positive integer"
                )
            item = SourcePlanItem(
                source_id=str(row.get("source_id") or f"source-{index}"),
                role=str(row.get("role") or ""),
                name=str(row.get("name") or ""),
                format=str(row.get("format") or ""),
                urls=urls,
                sha256=str(row.get("sha256") or ""),
                sha256_by_filename=sha256_by_filename,
                sha256_by_index=sha256_by_index,
                expected_records=expected_records,
                multiple=bool(row.get("multiple")),
                destination=str(row.get("destination") or f"source/{row.get('name', index)}"),
                reason=str(row.get("reason") or ""),
                filenames=filenames,
                provider=str(row.get("provider") or "url"),
                local_source=row.get("local_source"),
                database=str(row.get("database") or ""),
                release=str(row.get("release") or ""),
                assembly=str(row.get("assembly") or ""),
                accession=str(row.get("accession") or ""),
                snapshot=str(row.get("snapshot") or ""),
                checksum_status=str(row.get("checksum_status") or ""),
                archive_schema_version=archive_schema_version,
                archive_url=str(archive_url or ""),
                archive_sha256=str(archive_sha256 or ""),
                archive_bytes=archive_bytes,
            )
            if not item.resolvable:
                missing.append(item.source_id)
            sources.append(item)
        return AutoBuildPlan(
            workflow=workflow,
            species=resolved_species,
            assembly=assembly.strip(),
            output_dir=output_dir,
            sources=sources,
            manual_required=missing,
            source_metadata=source_metadata,
        )

    def manual_template(
        self,
        workflow_name: str,
        species: SpeciesResolution,
        reason: str,
    ) -> list[SourcePlanItem]:
        """Create unresolved source rows for user-edited YAML."""
        workflow_id = get_workflow(workflow_name).id
        from glycornascout.prepared_roles import (
            REQUIRED_ROLES,
            output_format,
            template_name,
        )

        return [
            SourcePlanItem(
                source_id=role,
                role=f"source__{role}",
                name=template_name(role),
                format=output_format(role),
                reason=reason,
            )
            for role in REQUIRED_ROLES[workflow_id]
        ]

    def write_spec(self, plan: AutoBuildPlan, path: str | Path) -> Path:
        """Write a user-editable auto-build YAML matching the plan."""
        destination = Path(path)
        payload: dict[str, Any] = {
            "schema_version": 1,
            "workflow": plan.workflow,
            "species": plan.species.scientific_name,
            "assembly": plan.assembly or "custom-assembly",
            **plan.source_metadata,
            "source_integrity": plan.integrity,
            "sources": [
                {
                    "source_id": item.source_id,
                    "role": item.role,
                    "name": item.name,
                    "format": item.format,
                    "urls": item.urls,
                    "sha256": item.sha256,
                    "sha256_by_filename": item.sha256_by_filename,
                    "sha256_by_index": item.sha256_by_index,
                    "expected_records": item.expected_records,
                    "multiple": item.multiple,
                    "destination": item.destination,
                    "reason": item.reason,
                    "filenames": item.filenames,
                    "provider": item.provider,
                    "local_source": item.local_source,
                    "database": item.database,
                    "release": item.release,
                    "assembly": item.assembly,
                    "accession": item.accession,
                    "snapshot": item.snapshot,
                    "checksum_status": item.checksum_status,
                    "archive_schema_version": item.archive_schema_version,
                    "archive_url": item.archive_url,
                    "archive_sha256": item.archive_sha256,
                    "archive_bytes": item.archive_bytes,
                }
                for item in plan.sources
            ],
        }
        return write_text_atomic(
            destination,
            yaml.safe_dump(payload, sort_keys=False),
            error_type=ReferenceError,
            context="auto-build specification",
        )

    @staticmethod
    def _source_lock_path(spec_file: Path) -> Path:
        candidates = (
            spec_file.with_name(f"{spec_file.stem}.lock.yml"),
            spec_file.with_name(AUTO_BUILD_LOCK),
        )
        return next((path for path in candidates if path.is_file()), candidates[0])

    def _apply_source_lock(self, plan: AutoBuildPlan, spec_file: Path) -> AutoBuildPlan:
        """Apply a completed first-download lock to an otherwise editable plan."""
        lock_path = self._source_lock_path(spec_file)
        if not lock_path.is_file():
            return plan
        try:
            payload = yaml.safe_load(lock_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, yaml.YAMLError) as error:
            raise ReferenceError(
                f"Could not read auto-build source lock: {public_native_label(str(error))}"
            ) from None
        if (
            not isinstance(payload, dict)
            or payload.get("schema_version") != 1
            or payload.get("workflow") != plan.workflow
            or not isinstance(payload.get("species"), str)
            or _species_lock_id(payload["species"]) != _species_lock_id(plan.species.canonical)
            or payload.get("assembly") != plan.assembly
        ):
            raise ReferenceError("Auto-build source lock does not match the requested workflow")
        rows = payload.get("sources")
        if not isinstance(rows, list):
            raise ReferenceError("Auto-build source lock has no sources list")
        locked: dict[str, dict[str, str]] = {}
        for index, row in enumerate(rows, 1):
            if not isinstance(row, dict) or not isinstance(row.get("source_id"), str):
                raise ReferenceError(f"Auto-build source lock row {index} is invalid")
            source_id = row["source_id"]
            files = row.get("files")
            if not isinstance(files, dict) or not files:
                raise ReferenceError(f"Auto-build source lock has no files for {source_id}")
            mapping: dict[str, str] = {}
            for filename, digest in files.items():
                if (
                    not isinstance(filename, str)
                    or not isinstance(digest, str)
                    or Path(filename).name != filename
                    or re.fullmatch(r"[0-9a-f]{64}", digest) is None
                ):
                    raise ReferenceError(
                        f"Auto-build source lock has an invalid file digest for {source_id}"
                    )
                mapping[filename] = digest
            if source_id in locked:
                raise ReferenceError(f"Auto-build source lock repeats {source_id}")
            locked[source_id] = mapping
        expected_ids = {item.source_id for item in plan.sources}
        if set(locked) != expected_ids:
            raise ReferenceError("Auto-build source lock source set differs from its plan")
        for item in plan.sources:
            if item.checksum_status == "snapshot" or item.sha256_by_index:
                continue
            item.sha256_by_filename = dict(locked[item.source_id])
            item.sha256 = ""
            item.checksum_status = "pinned"
        plan.source_metadata["source_lock"] = lock_path.name
        return plan

    def _write_source_lock(
        self,
        plan: AutoBuildPlan,
        mapping: dict[str, Path | list[Path]],
        spec_file: Path,
    ) -> Path:
        """Write the independently reusable digest lock after a verified download."""
        rows: list[dict[str, object]] = []
        for item in plan.sources:
            value = mapping.get(item.role)
            if value is None:
                raise ReferenceError(f"Source lock has no downloaded files for {item.source_id}")
            paths = value if isinstance(value, list) else [value]
            files = {
                path.name: _sha256(path)
                for path in paths
                if path.is_file() and not path.is_symlink()
            }
            if len(files) != len(paths):
                raise ReferenceError(f"Source lock found a missing file for {item.source_id}")
            rows.append(
                {
                    "source_id": item.source_id,
                    "role": item.role,
                    "provider": item.provider,
                    "urls": [_redact_url(url) for url in item.urls],
                    "database": item.database,
                    "release": item.release,
                    "assembly": item.assembly,
                    "accession": item.accession,
                    "snapshot": item.snapshot,
                    "files": files,
                }
            )
        payload = {
            "schema_version": 1,
            "workflow": plan.workflow,
            "species": _species_lock_id(plan.species.canonical),
            "assembly": plan.assembly,
            "plan": spec_file.name,
            "sources": rows,
        }
        destination = self._source_lock_path(spec_file)
        return write_text_atomic(
            destination,
            yaml.safe_dump(payload, sort_keys=False),
            error_type=ReferenceError,
            context="auto-build source lock",
        )

    def download(
        self,
        plan: AutoBuildPlan,
        *,
        overwrite: bool = False,
        allow_network: bool = True,
    ) -> list[Path]:
        """Download every resolved source and return the flattened file list."""
        mapping = self.download_plan(
            plan,
            overwrite=overwrite,
            allow_network=allow_network,
        )
        return [
            path
            for value in mapping.values()
            for path in (value if isinstance(value, list) else [value])
        ]

    def download_plan(
        self,
        plan: AutoBuildPlan,
        *,
        overwrite: bool = False,
        allow_network: bool = True,
    ) -> dict[str, Path | list[Path]]:
        """Download sources and retain the role-to-file mapping for compilation."""
        if not plan.executable:
            raise ReferenceError(
                "Auto-build still needs explicit URLs for: "
                + ", ".join(plan.manual_required)
                + ". Generate and edit the YAML template."
            )
        roles: set[str] = set()
        source_ids: set[str] = set()
        for item in plan.sources:
            if item.role in roles:
                raise ReferenceError(
                    f"Original source role is specified more than once: {item.role}"
                )
            roles.add(item.role)
            if item.source_id in source_ids:
                raise ReferenceError(
                    f"Original source ID is specified more than once: {item.source_id}"
                )
            source_ids.add(item.source_id)
            _source_destination(item)
            if item.sha256 and (
                not re.fullmatch(r"[0-9a-fA-F]{64}", item.sha256)
                or (item.provider != "local" and len(item.urls) != 1)
                or item.provider == "rnacentral-pages"
            ):
                raise ReferenceError(
                    f"{item.source_id}: sha256 requires one source file and 64 hex digits"
                )
            for filename, digest in item.sha256_by_filename.items():
                _source_filename(filename)
                if not re.fullmatch(r"[0-9a-fA-F]{64}", digest):
                    raise ReferenceError(
                        f"{item.source_id}: invalid sha256_by_filename digest for {filename}"
                    )
            if item.sha256_by_filename and set(item.filenames) != set(item.sha256_by_filename):
                raise ReferenceError(
                    f"{item.source_id}: sha256_by_filename keys differ from filenames"
                )
            if any(not re.fullmatch(r"[0-9a-fA-F]{64}", digest) for digest in item.sha256_by_index):
                raise ReferenceError(
                    f"{item.source_id}: sha256_by_index contains an invalid digest"
                )
            if item.expected_records is not None and item.expected_records < 0:
                raise ReferenceError(f"{item.source_id}: expected_records must be non-negative")
            if item.archive_url or item.archive_sha256 or item.archive_bytes is not None:
                archive_errors = _rnacentral_archive_contract_errors(item)
                if item.provider != "rnacentral-pages" or archive_errors:
                    detail = "; ".join(archive_errors) or "unsupported source provider"
                    raise ReferenceError(
                        f"{item.source_id}: invalid immutable snapshot archive ({detail})"
                    )
            if item.provider == "rnacentral-pages" and item.snapshot:
                archive_errors = _rnacentral_archive_contract_errors(item)
                if archive_errors:
                    raise ReferenceError(
                        f"{item.source_id}: locked snapshot {item.snapshot!r} requires an "
                        "immutable archive; "
                        + "; ".join(archive_errors)
                        + ". Restore the locked public archive and retry."
                    )
            if item.provider == "local":
                if item.local_source is None:
                    raise ReferenceError(f"Local source is missing: {item.source_id}")
                source = normalize_absolute_path(
                    item.local_source,
                    error_type=ReferenceError,
                    context=f"local source {item.source_id}",
                )
                require_regular_file(
                    source,
                    error_type=ReferenceError,
                    context=f"Local source {item.source_id}",
                )
                validate_utf8_source(
                    source,
                    source_format=item.format,
                    error_type=ReferenceError,
                    context=f"local source {item.source_id}",
                )
        try:
            method_entries = _required_method_sources(getattr(self, "runtime", None), plan)
            with (
                OutputDirectoryTransaction(plan.output_dir, error_type=ReferenceError),
                _download_lock(plan.output_dir),
            ):
                mapping: dict[str, Path | list[Path]] = {}
                records: list[dict[str, object]] = []
                with httpx.Client(
                    follow_redirects=True,
                    timeout=httpx.Timeout(
                        connect=DOWNLOAD_CONNECT_TIMEOUT_SECONDS,
                        read=DOWNLOAD_READ_TIMEOUT_SECONDS,
                        write=DOWNLOAD_WRITE_TIMEOUT_SECONDS,
                        pool=DOWNLOAD_POOL_TIMEOUT_SECONDS,
                    ),
                    headers={
                        "User-Agent": "GlycoRNAScout/0.1",
                        "Accept-Encoding": "identity",
                    },
                ) as client:
                    method_sources = self._download_method_sources(
                        client,
                        method_entries,
                        overwrite=overwrite,
                        allow_network=allow_network,
                    )
                    for item in plan.sources:
                        if item.provider == "local":
                            source = Path(cast(str, item.local_source)).expanduser()
                            filename = item.filenames[0] if item.filenames else source.name
                            target = _source_cache_directory(plan, item) / _source_filename(
                                filename
                            )
                            same_file = source.resolve() == target.resolve()
                            if not same_file and (overwrite or not target.is_file()):
                                partial = target.with_name(f".{target.name}.part")
                                with OutputDirectoryTransaction(
                                    target.parent,
                                    error_type=ReferenceError,
                                ):
                                    try:
                                        partial.unlink(missing_ok=True)
                                        shutil.copy2(source, partial)
                                        _verify_source(partial, item)
                                        partial.replace(target)
                                    finally:
                                        partial.unlink(missing_ok=True)
                            if (
                                same_file
                                or overwrite
                                or not _source_provenance_path(target).is_file()
                            ):
                                observed = _sha256(target)
                                if item.sha256 and observed != item.sha256.casefold():
                                    raise ReferenceError(
                                        f"SHA-256 mismatch for {item.source_id}: {target.name}"
                                    )
                                _write_source_provenance(item, target, observed)
                            else:
                                observed = _verify_cached_source(target, item)
                            mapping[item.role] = target
                            records.append(_source_provenance_record(item, target, observed))
                            continue
                        if item.provider == "rnacentral-pages":
                            files = self._download_rnacentral_pages(
                                client,
                                item,
                                plan.output_dir,
                                plan.species.canonical,
                                overwrite,
                                allow_network,
                            )
                            mapping[item.role] = files
                            for path in files:
                                records.append(_source_provenance_record(item, path, _sha256(path)))
                            continue
                        files = self._download_urls(
                            client,
                            item,
                            plan,
                            overwrite,
                            allow_network,
                        )
                        mapping[item.role] = files if item.multiple else files[0]
                        for path in files:
                            records.append(_source_provenance_record(item, path, _sha256(path)))
                    receipt = plan.output_dir / "source-download.json"
                    payload: dict[str, object] = {
                        "schema_version": 2,
                        "workflow": plan.workflow,
                        "species": plan.species.as_dict(),
                        "assembly": plan.assembly,
                        "integrity": plan.integrity,
                        "sources": {
                            role: (
                                [str(path) for path in value]
                                if isinstance(value, list)
                                else str(value)
                            )
                            for role, value in mapping.items()
                        },
                        "inputs": records,
                    }
                    if method_sources:
                        payload["method_sources"] = method_sources
                    write_text_atomic(
                        receipt,
                        json.dumps(payload, indent=2, sort_keys=True) + "\n",
                        error_type=ReferenceError,
                        context="source download receipt",
                    )
                    spec_file = plan.output_dir / "auto-build.yml"
                    if spec_file.is_file() and not spec_file.is_symlink():
                        self._write_source_lock(plan, mapping, spec_file)
                    return mapping
        except ReferenceError:
            raise
        except (OSError, UnicodeError, httpx.HTTPError, KeyError, TypeError, ValueError) as error:
            message = public_native_label(_redact_url_text(str(error)))
            raise ReferenceError(f"Reference source download failed: {message}") from None

    def _download_urls(
        self,
        client: httpx.Client,
        item: SourcePlanItem,
        plan: AutoBuildPlan,
        overwrite: bool,
        allow_network: bool,
    ) -> list[Path]:
        if not item.urls:
            raise ReferenceError(f"No URL is declared for {item.source_id}")
        if not item.multiple and len(item.urls) != 1:
            raise ReferenceError(f"{item.source_id}: provide one URL for this source role")
        if len(item.filenames) not in {0, len(item.urls)}:
            raise ReferenceError(f"{item.source_id}: filename count differs from URL count")
        result: list[Path] = []
        for index, url in enumerate(item.urls):
            filename = item.filenames[index] if item.filenames else Path(urlsplit(url).path).name
            cache_filename = _source_filename(filename)
            target = _source_cache_directory(plan, item) / cache_filename
            if target.exists() and not overwrite:
                _verify_cached_source(target, item)
                result.append(target)
                continue
            if target.is_symlink():
                raise ReferenceError(f"Source cache destination must not be a symlink: {target}")
            expected_sha256 = _expected_source_sha256(
                item,
                filename=filename,
                index=index,
            ).casefold()
            cache_directory = _download_cache_directory(
                item,
                cache_filename,
                url,
                expected_sha256,
                index,
            )

            def publish(
                staged: Path,
                observed: str,
                report: dict[str, object],
                *,
                selected_target: Path = target,
                selected_item: SourcePlanItem = item,
                selected_overwrite: bool = overwrite,
            ) -> None:
                with OutputDirectoryTransaction(
                    selected_target.parent,
                    error_type=ReferenceError,
                ):
                    _publish_verified_source(
                        staged,
                        selected_target,
                        selected_item,
                        observed,
                        report,
                        overwrite=selected_overwrite,
                    )

            download_resumable(
                client,
                url=url,
                cache_directory=cache_directory,
                source_id=item.source_id,
                filename=cache_filename,
                identity_sha256=_source_identity(item),
                expected_sha256=expected_sha256,
                redacted_url=_redact_url(url),
                sanitize=_redact_url_text,
                publish=publish,
                policy=DOWNLOAD_POLICY,
                sleep=_download_sleep,
                restart=overwrite,
                allow_network=allow_network,
            )
            result.append(target)
        return result

    def _download_method_sources(
        self,
        client: httpx.Client,
        entries: list[dict[str, str]],
        *,
        overwrite: bool,
        allow_network: bool,
    ) -> dict[str, dict[str, object]]:
        """Acquire or reuse fixed method sources without writing them into auto-build.yml."""
        if not entries:
            return {}
        if self.runtime is None or not hasattr(self.runtime, "webserver_root"):
            raise ReferenceError("The fixed method source contract is unavailable for this runtime")
        installed_root = Path(self.runtime.webserver_root) / "runtime" / "method-reference-sources"
        cache_root = _method_source_cache_root()
        records: dict[str, dict[str, object]] = {}
        for entry in entries:
            identifier = entry["id"]
            relative = entry["path"]
            expected = entry["sha256"]
            source_url = entry["source_url"]
            installed = installed_root / relative
            cached = cache_root / relative
            selected: Path | None = None
            observed = ""
            status = ""
            report: dict[str, object] | None = None
            if installed.is_file():
                try:
                    observed = _sha256(installed)
                except OSError as error:
                    raise ReferenceError(
                        "Local I/O error while reading bundled fixed method source "
                        f"{identifier}: {error}"
                    ) from None
                if observed != expected:
                    raise ReferenceError(
                        "Bundled fixed method source differs from its pinned checksum: "
                        f"{identifier}"
                    )
                selected = installed
                status = "bundled"
            else:
                if cached.is_symlink() or (cached.exists() and not cached.is_file()):
                    raise ReferenceError(
                        f"Fixed method source cache must be a regular file: {identifier}"
                    )
                if cached.is_file():
                    try:
                        observed = _sha256(cached)
                    except OSError as error:
                        raise ReferenceError(
                            "Local I/O error while reading fixed method source cache "
                            f"{identifier}: {error}"
                        ) from None
                    if observed == expected:
                        selected = cached
                        status = "reused"
                    elif not overwrite:
                        raise ReferenceError(
                            "Fixed method source cache differs from its pinned checksum: "
                            f"{identifier}; "
                            "rerun with overwrite to replace it"
                        )
                if selected is None:
                    part = cached.with_name(f"{cached.name}.part")
                    state = cached.with_name(f"{cached.name}.part.json")
                    if not allow_network and not (part.is_file() and state.is_file()):
                        raise ReferenceError(
                            f"Required fixed method source is not cached for offline use: "
                            f"{identifier} ({relative}). Run an online `reference --download` "
                            "step for this workflow and species first."
                        )
                    try:
                        cached.parent.mkdir(parents=True, exist_ok=True)
                    except OSError as error:
                        raise ReferenceError(
                            "Local I/O error while preparing fixed method source cache "
                            f"{identifier}: {error}"
                        ) from None

                    def publish(
                        staged: Path,
                        observed_sha256: str,
                        _download: dict[str, object],
                        *,
                        target: Path = cached,
                        selected_identifier: str = identifier,
                        selected_overwrite: bool = overwrite,
                    ) -> None:
                        if target.is_symlink():
                            raise ReferenceError(
                                "Fixed method source cache must not be a symlink: "
                                f"{selected_identifier}"
                            )
                        if target.exists() and not selected_overwrite:
                            try:
                                existing = _sha256(target)
                            except OSError as error:
                                raise ReferenceError(
                                    f"Local I/O error while verifying fixed method source cache "
                                    f"{selected_identifier}: {error}"
                                ) from None
                            if existing == observed_sha256:
                                return
                            raise ReferenceError(
                                "Fixed method source cache destination differs from its "
                                "pinned checksum: "
                                f"{selected_identifier}"
                            )
                        temporary = target.with_name(
                            f".{target.name}.install-{os.getpid()}-{time.time_ns()}"
                        )
                        try:
                            _install_staged_source(staged, temporary, observed_sha256)
                            if target.is_symlink():
                                raise ReferenceError(
                                    f"Fixed method source cache must not be a symlink: "
                                    f"{selected_identifier}"
                                )
                            temporary.replace(target)
                            with suppress(OSError):
                                staged.unlink(missing_ok=True)
                                staged.with_name(f"{staged.name}.json").unlink(missing_ok=True)
                        except ReferenceError:
                            raise
                        except OSError as error:
                            raise ReferenceError(
                                f"Local I/O error while publishing fixed method source "
                                f"{selected_identifier}: {error}"
                            ) from None
                        finally:
                            with suppress(OSError):
                                temporary.unlink(missing_ok=True)

                    identity = hashlib.sha256(
                        "\0".join((identifier, relative, source_url, expected)).encode("utf-8")
                    ).hexdigest()
                    report = download_resumable(
                        client,
                        url=source_url,
                        cache_directory=cached.parent,
                        source_id=identifier,
                        filename=cached.name,
                        identity_sha256=identity,
                        expected_sha256=expected,
                        redacted_url=_redact_url(source_url),
                        sanitize=_redact_url_text,
                        publish=publish,
                        policy=DOWNLOAD_POLICY,
                        sleep=_download_sleep,
                        restart=overwrite,
                        allow_network=allow_network,
                    )
                    observed = str(report["observed_sha256"])
                    selected = cached
                    status = str(report["status"])
            try:
                size = selected.stat().st_size
            except OSError as error:
                raise ReferenceError(
                    f"Local I/O error while reading fixed method source {identifier}: {error}"
                ) from None
            record: dict[str, object] = {
                "id": identifier,
                "path": str(selected),
                "cache_path": str(cached),
                "sha256": observed,
                "bytes": size,
                "status": status,
                "url": _redact_url(source_url),
            }
            if report is not None:
                record["download"] = report
            records[identifier] = record
        return records

    def _download_rnacentral_pages(
        self,
        client: httpx.Client,
        item: SourcePlanItem,
        output_dir: Path,
        species: str,
        overwrite: bool,
        allow_network: bool,
    ) -> list[Path]:
        if len(item.urls) != 1:
            raise ReferenceError("RNAcentral pagination requires exactly one query URL")
        directory = output_dir / "source"
        split = urlsplit(item.urls[0])
        query = dict(parse_qsl(split.query, keep_blank_values=True))
        try:
            size = int(query.get("size", "1000"))
        except ValueError as error:
            raise ReferenceError("RNAcentral query size must be an integer") from error
        if not 1 <= size <= 1000:
            raise ReferenceError("RNAcentral query size must be between 1 and 1000")
        query.update(size=str(size), start="0")

        def page_url(offset: int) -> str:
            return urlunsplit(
                (
                    split.scheme,
                    split.netloc,
                    split.path,
                    urlencode(dict(query, start=str(offset))),
                    "",
                )
            )

        key = hashlib.sha256(page_url(0).encode("utf-8")).hexdigest()
        pointer = directory / f"rnacentral-pages-{key}.json"
        if pointer.is_file() and not overwrite:
            return self._cached_rnacentral_pages(pointer, key, item)
        if not allow_network and not item.archive_url:
            raise ReferenceError("RNAcentral metadata has no complete cache for this query")
        directory.mkdir(parents=True, exist_ok=True)

        generation = Path(tempfile.mkdtemp(prefix="rnacentral-pages-", dir=directory))
        result: list[dict[str, str]] = []
        total = None
        canonical_pages: list[str] = []
        try:
            if item.archive_url:
                expected_bytes = cast(int, item.archive_bytes)
                archive_filename = f"{re_slug(item.source_id)}-snapshot.json.gz"
                archive_cache = _download_cache_directory(
                    item,
                    archive_filename,
                    item.archive_url,
                    item.archive_sha256,
                    None,
                )
                archive_path = archive_cache / f"{archive_filename}.verified"

                def publish_archive(
                    staged: Path,
                    observed: str,
                    _report: dict[str, object],
                ) -> None:
                    if archive_path.is_symlink():
                        raise ReferenceError(
                            "Immutable RNAcentral snapshot cache must not be a symlink"
                        )
                    with suppress(FileNotFoundError):
                        archive_path.unlink()
                    _install_staged_source(staged, archive_path, observed)

                try:
                    try:
                        download_resumable(
                            client,
                            url=item.archive_url,
                            cache_directory=archive_cache,
                            source_id=item.source_id,
                            filename=archive_filename,
                            identity_sha256=_source_identity(item),
                            expected_sha256=item.archive_sha256,
                            redacted_url=_redact_url(item.archive_url),
                            sanitize=_redact_url_text,
                            publish=publish_archive,
                            policy=DOWNLOAD_POLICY,
                            sleep=_download_sleep,
                            restart=overwrite,
                            allow_network=allow_network,
                        )
                    except ReferenceError as error:
                        if str(error).startswith("SHA-256 mismatch for"):
                            raise ReferenceError(
                                f"{item.source_id}: immutable snapshot archive SHA-256 "
                                "differs from the source lock; restore "
                                f"{item.snapshot!r} and retry with overwrite"
                            ) from None
                        raise
                    try:
                        archive_bytes = archive_path.read_bytes()
                    except OSError as error:
                        raise ReferenceError(
                            f"Local I/O error while reading immutable RNAcentral snapshot: {error}"
                        ) from None
                finally:
                    with suppress(OSError):
                        archive_path.unlink(missing_ok=True)
                if len(archive_bytes) != expected_bytes:
                    raise ReferenceError(
                        f"{item.source_id}: immutable snapshot archive size differs from "
                        f"the source lock; restore {item.snapshot!r} and retry with overwrite"
                    )
                observed_archive_sha = hashlib.sha256(archive_bytes).hexdigest()
                if observed_archive_sha != item.archive_sha256.casefold():
                    raise ReferenceError(
                        f"{item.source_id}: immutable snapshot archive SHA-256 differs from "
                        f"the source lock; restore {item.snapshot!r} and retry with overwrite"
                    )
                try:
                    payload = json.loads(gzip.decompress(archive_bytes))
                except (OSError, EOFError, ValueError) as error:
                    raise ReferenceError(
                        f"{item.source_id}: immutable snapshot archive for "
                        f"{item.snapshot!r} could not be decoded: "
                        f"{public_native_label(str(error))}; restore the locked archive "
                        "and retry with overwrite"
                    ) from None
                page_rows, total, canonical_pages = _validate_rnacentral_snapshot_archive(
                    payload,
                    item,
                    species,
                    size=size,
                )
                source_method = "immutable-archive"
            else:
                page_rows = []
                offset = 0
                while total is None or offset < total:
                    try:
                        page = client.get(page_url(offset)).raise_for_status().json()
                    except (httpx.HTTPError, ValueError) as error:
                        raise ReferenceError(
                            f"RNAcentral page at offset {offset} could not be read"
                        ) from error
                    page_rows.append(page)
                    if not isinstance(page, dict):
                        raise ReferenceError(
                            f"RNAcentral page at offset {offset} is not a JSON object"
                        )
                    hits = page.get("hitCount")
                    if type(hits) is not int or hits < 1:
                        raise ReferenceError(
                            f"RNAcentral page at offset {offset} has an invalid hit count"
                        )
                    if total is None:
                        total = hits
                    elif hits != total:
                        raise ReferenceError(
                            "RNAcentral metadata membership changed during pagination"
                        )
                    if item.expected_records is not None and total != item.expected_records:
                        raise ReferenceError(
                            f"RNAcentral returned {total} records; the pinned snapshot "
                            f"requires {item.expected_records}"
                        )
                    if not isinstance(page.get("entries"), list):
                        raise ReferenceError(f"RNAcentral page at offset {offset} is invalid")
                    if len(page["entries"]) != min(size, total - offset):
                        raise ReferenceError(f"RNAcentral page at offset {offset} is incomplete")
                    offset += size
                source_method = "live-pagination"

            if source_method == "immutable-archive":
                canonical_pages_for_write = canonical_pages
            else:
                validated_page_rows: list[dict[str, Any]] = []
                for page in page_rows:
                    if not isinstance(page, dict):
                        raise ReferenceError("RNAcentral metadata page is not a JSON object")
                    validated_page_rows.append(page)
                page_rows = validated_page_rows
                total, canonical_pages_for_write = _validate_rnacentral_snapshot_pages(
                    page_rows,
                    item,
                    expected_records=total,
                    size=size,
                )

            for page_index, page in enumerate(page_rows):
                canonical_sha = canonical_pages_for_write[page_index]
                target = generation / f"RNAcentral-response-pages-{len(result):04d}.json"
                raw = (json.dumps(page, ensure_ascii=False) + "\n").encode("utf-8")
                target.write_bytes(raw)
                result.append(
                    {
                        "file": target.name,
                        "sha256": hashlib.sha256(raw).hexdigest(),
                        "canonical_sha256": canonical_sha,
                    }
                )
            if total is None or not result or len(page_rows) != len(result):
                raise ReferenceError("RNAcentral metadata pagination is incomplete")
            receipt = {
                "query_sha256": key,
                "directory": generation.name,
                "records": total,
                "page_count": len(result),
                "snapshot": item.snapshot,
                "source_method": source_method,
                "archive_sha256": item.archive_sha256 or None,
                "pages": result,
            }
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as handle:
                pending = Path(handle.name)
                handle.write((json.dumps(receipt, indent=2) + "\n").encode("utf-8"))
            try:
                pending.replace(pointer)
            finally:
                pending.unlink(missing_ok=True)
        except Exception:
            shutil.rmtree(generation)
            raise
        return [generation / entry["file"] for entry in result]

    @staticmethod
    def _cached_rnacentral_pages(
        pointer: Path,
        key: str,
        item: SourcePlanItem,
    ) -> list[Path]:
        try:
            cache = json.loads(pointer.read_text(encoding="utf-8"))
            if cache["query_sha256"] != key:
                raise ValueError("query key differs")
            if item.snapshot and cache.get("source_method") != "immutable-archive":
                raise ValueError("locked snapshot cache did not use the immutable archive")
            if item.archive_sha256 and cache.get("archive_sha256") != item.archive_sha256:
                raise ValueError("archive identity differs")
            if item.snapshot and cache.get("snapshot") != item.snapshot:
                raise ValueError("snapshot identity differs")
            if cache.get("page_count") != len(cache["pages"]):
                raise ValueError("cached page count differs")
            folder = pointer.parent / _source_filename(cache["directory"])
            paths: list[Path] = []
            page_rows: list[dict[str, Any]] = []
            for _page_index, record in enumerate(cache["pages"]):
                path = folder / _source_filename(record["file"])
                raw = path.read_bytes()
                if hashlib.sha256(raw).hexdigest() != record["sha256"]:
                    raise ValueError(f"page checksum differs: {path.name}")
                page = json.loads(raw)
                if not isinstance(page, dict):
                    raise ValueError(f"cached page is not a JSON object: {path.name}")
                page_rows.append(page)
                paths.append(path)
            if not paths:
                raise ValueError("cached page list is empty")
            query = dict(parse_qsl(urlsplit(item.urls[0]).query, keep_blank_values=True))
            _validate_rnacentral_snapshot_pages(
                page_rows,
                item,
                expected_records=cache["records"],
                size=int(query.get("size", "1000")),
            )
            return paths
        except (OSError, ValueError, KeyError, TypeError, ReferenceError) as error:
            message = public_native_label(_redact_url_text(str(error)))
            raise ReferenceError(
                f"Invalid RNAcentral metadata cache; re-download with overwrite: {message}"
            ) from None

    def build(
        self,
        plan: AutoBuildPlan,
        *,
        overwrite: bool = False,
        allow_network: bool = True,
    ) -> Path:
        """Download original sources and compile a task-ready native reference ZIP."""
        ensure_supported_platform()
        from glycornascout.prepared_roles import REQUIRED_ROLES, PreparedRoleBuilder

        builder = str(plan.source_metadata.get("builder") or "").casefold()
        provider = str(plan.source_metadata.get("provider") or "").casefold()
        role_set = {item.role.removeprefix("source__") for item in plan.sources}
        prepared_roles = role_set == set(REQUIRED_ROLES[plan.workflow])
        inferred_roles = (
            prepared_roles
            and not plan.species.core
            and provider not in {"ensembl", "prepared-role"}
            and builder != "ensembl"
        )
        if provider == "prepared-role" or builder == "prepared-role" or inferred_roles:
            sources = self.download_plan(
                plan,
                overwrite=overwrite,
                allow_network=allow_network,
            )
            result = PreparedRoleBuilder().build(plan, sources)
            self._record_build_identity(plan, result, native=None)
            return result
        if not plan.species.core:
            from glycornascout.ensembl_autobuild import (
                ENSEMBL_ONLY_WORKFLOWS,
                EnsemblOnlyBuilder,
            )

            if plan.workflow in ENSEMBL_ONLY_WORKFLOWS:
                sources = self.download_plan(
                    plan,
                    overwrite=overwrite,
                    allow_network=allow_network,
                )
                result = EnsemblOnlyBuilder(self.runtime).build(plan, sources)
                self._record_build_identity(plan, result, native=None)
                return result
            raise ReferenceError(
                f"{workflow_by_id(plan.workflow).name} requires cross-database sources "
                "for a non-core species. "
                "Supply an explicit auto-build YAML with complete provider links."
            )
        with activated_runtime(self.runtime):
            from glycoserver.source_compiler import source_contract

            expected = source_contract.species_spec(plan.species.canonical)["assembly"]
            roles = {
                row["role"]
                for row in call_native_workflow(
                    _native_source_workflow(plan.workflow),
                    source_contract.requirements,
                    plan.species.canonical,
                )
            }
        if plan.assembly != expected:
            raise ReferenceError(
                f"Original database sources for {plan.species.canonical} require {expected}, "
                f"not {plan.assembly!r}"
            )
        actual = {item.role for item in plan.sources}
        if actual != roles:
            raise ReferenceError(
                f"Missing original files: {', '.join(sorted(roles - actual))}; "
                f"unexpected files: {', '.join(sorted(actual - roles))}"
            )
        sources = self.download_plan(
            plan,
            overwrite=overwrite,
            allow_network=allow_network,
        )
        return self._compile_core_sources(plan, sources, allow_network=allow_network)

    def _record_build_identity(
        self,
        plan: AutoBuildPlan,
        public_bundle: Path,
        *,
        native: Path | None,
    ) -> Path:
        source_receipt = plan.output_dir / "source-download.json"
        receipt = plan.output_dir / "reference-build.json"
        payload = {
            "schema_version": 1,
            "workflow": plan.workflow,
            "species": plan.species.as_dict(),
            "assembly": plan.assembly,
            "source_download_sha256": (
                _sha256(source_receipt) if source_receipt.is_file() else None
            ),
            "native_bundle": (
                {"path": str(native), "sha256": _sha256(native)} if native is not None else None
            ),
            "public_bundle": {
                "path": str(public_bundle),
                "sha256": _sha256(public_bundle),
            },
        }
        return write_text_atomic(
            receipt,
            json.dumps(payload, indent=2, sort_keys=True) + "\n",
            error_type=ReferenceError,
            context="reference build receipt",
        )

    def _compile_core_sources(
        self,
        plan: AutoBuildPlan,
        sources: dict[str, Path | list[Path]],
        *,
        allow_network: bool = False,
    ) -> Path:
        try:
            with activated_runtime(self.runtime):
                from glycoserver.raw_references import normalize_direct
                from glycoserver.source_compiler.source_contract import MINIMAL_SCHEMA
        except (ImportError, OSError, RuntimeError, ValueError) as error:
            message = public_native_label(_redact_url_text(str(error)))
            raise ReferenceError(f"Could not load the reference compiler: {message}") from None

        with activated_runtime(self.runtime):
            design = _core_source_design(
                plan.workflow,
                plan.species.canonical,
                plan.assembly,
                reference_input_schema=MINIMAL_SCHEMA,
            )
            combined = _combined_inputs(sources)
            try:
                if not combined:
                    resolved = normalize_direct(
                        plan.output_dir / "native-build",
                        design,
                        sources,
                        allow_network=allow_network,
                        method_cache_root=_method_source_cache_root(),
                    )
                    native = Path(resolved["reference_bundle"])
                    public = plan.output_dir / "public-reference.zip"
                    with OutputDirectoryTransaction(
                        public.parent,
                        error_type=ReferenceError,
                    ):
                        published = public_reference_bundle(
                            native,
                            _native_source_workflow(plan.workflow),
                            destination=public,
                        )
                    self._record_build_identity(plan, published, native=native)
                    return published
                from glycoserver import rfam_sources, rnacentral_sources

                destination = plan.output_dir / "combined-native-build"
                with (
                    OutputDirectoryTransaction(destination, error_type=ReferenceError),
                    tempfile.TemporaryDirectory(prefix="compile-", dir=destination) as work,
                ):
                    folder = Path(work)
                    expanded = dict(sources)
                    for role, path in combined.items():
                        if role == "source__rfam-family-fastas":
                            families = [
                                row["filename"]
                                for row in call_native_workflow(
                                    _native_source_workflow(plan.workflow),
                                    rfam_sources.family_details,
                                    plan.species.canonical,
                                )
                            ]
                            expanded[role] = rfam_sources.split_families(
                                path, folder / "rfam", families
                            )
                        else:
                            expanded[role] = rnacentral_sources.expand(
                                path,
                                folder / "rnacentral",
                            )
                    try:
                        compiled = normalize_direct(
                            folder,
                            design,
                            expanded,
                            allow_network=allow_network,
                            method_cache_root=_method_source_cache_root(),
                        )
                        native = Path(compiled["reference_bundle"]).replace(
                            destination / "native-reference.zip"
                        )
                        published = public_reference_bundle(
                            native,
                            _native_source_workflow(plan.workflow),
                            destination=destination / "public-reference.zip",
                        )
                        self._record_build_identity(plan, published, native=native)
                        return published
                    finally:
                        log = folder / "original-file-conversion/compiled/compile.log"
                        if log.is_file():
                            shutil.copyfile(log, destination / "compile.log")
            except (ImportError, KeyError, OSError, RuntimeError, TypeError, ValueError) as error:
                message = public_native_label(_redact_url_text(str(error)))
                raise ReferenceError(f"Reference source compilation failed: {message}") from None


def _combined_inputs(sources: dict[str, Path | list[Path]]) -> dict[str, Path]:
    selected = {}
    for role, filename in COMBINED_SOURCES.items():
        value = sources.get(role)
        paths = value if isinstance(value, list) else [value] if value else []
        combined = [path for path in paths if path.name.casefold() == filename]
        if combined:
            if len(paths) != 1:
                raise ReferenceError(f"Supply either {filename} or separate originals for {role}")
            selected[role] = combined[0]
    return selected


def _explicit_source_metadata(payload: dict[str, object]) -> dict[str, object]:
    """Preserve compiler identity fields from an explicit auto-build specification."""
    metadata: dict[str, object] = {}
    nested = payload.get("source_metadata")
    if nested is not None:
        if not isinstance(nested, dict):
            raise ConfigurationError("auto-build source_metadata must be an object")
        metadata.update(nested)
    for key in (
        "builder",
        "ensembl_slug",
        "scientific_name",
        "assembly_accession",
        "release",
        "taxonomy_id",
        "provider",
        "integrity_policy",
    ):
        if key in payload:
            metadata[key] = payload[key]
    provider = str(metadata.get("provider") or "").casefold()
    metadata.setdefault(
        "builder",
        "prepared-role" if provider == "prepared-role" else "explicit",
    )
    return metadata


def _restore_explicit_species(
    species: SpeciesResolution,
    declared_species: str | None,
    metadata: dict[str, object],
) -> SpeciesResolution:
    """Restore provider-resolved identity without trusting contradictory fields."""
    provider = str(metadata.get("provider") or "").casefold()
    if provider != "ensembl" or species.core:
        return species
    scientific_value = metadata.get("scientific_name", declared_species or species.scientific_name)
    slug_value = metadata.get("ensembl_slug", scientific_value)
    if not isinstance(scientific_value, str) or not scientific_value.strip():
        raise ConfigurationError("Auto-build Ensembl scientific_name must be a non-empty string")
    if not isinstance(slug_value, str) or not slug_value.strip():
        raise ConfigurationError("Auto-build Ensembl ensembl_slug must be a non-empty string")
    scientific = " ".join(scientific_value.strip().split())
    slug = slug_value.strip()
    canonical = _species_lock_id(re_slug(slug))
    scientific_canonical = _species_lock_id(re_slug(scientific))
    if canonical != scientific_canonical:
        raise ConfigurationError(
            "Auto-build Ensembl scientific_name and ensembl_slug identify different species"
        )
    if _species_lock_id(species.canonical) != canonical:
        raise ConfigurationError("Auto-build Ensembl identity differs from the analysis species")
    aliases = tuple(
        dict.fromkeys(
            alias
            for alias in (
                *species.aliases,
                declared_species or "",
                scientific,
                slug,
                canonical,
            )
            if alias
        )
    )
    return SpeciesResolution(
        requested=species.requested,
        canonical=canonical,
        scientific_name=scientific,
        aliases=aliases,
        core=False,
    )
