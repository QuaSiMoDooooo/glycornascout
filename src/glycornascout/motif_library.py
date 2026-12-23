"""Prepare and validate locally installed CISBP-RNA motif libraries."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import stat
import tempfile
import zipfile
from collections import defaultdict
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path, PurePosixPath

from glycornascout.errors import ToolError

LIBRARY_NAME = "CISBP-RNA"
LIBRARY_RELEASE = "2.00"
SOURCE_URL = "https://cisbp-rna.ccbr.utoronto.ca/"
EVIDENCE_LABEL = "Direct (D) and inferred (I) RBP associations"
MOTIF_SPECIES = {
    "human": "Homo_sapiens",
    "mouse": "Mus_musculus",
    "rat": "Rattus_norvegicus",
    "zebrafish": "Danio_rerio",
    "fruit-fly": "Drosophila_melanogaster",
    "yeast": "Saccharomyces_cerevisiae",
    "arabidopsis": "Arabidopsis_thaliana",
}
_SPECIES_KEYS = {value: key for key, value in MOTIF_SPECIES.items()}
_REQUIRED_COLUMNS = ("Motif_ID", "RBP_Status", "RBP_Species", "RBP_Name", "MSource_Type")
_MAX_SOURCE_TABLE_BYTES = 64 * 1024 * 1024
_MAX_PWM_BYTES = 4 * 1024 * 1024
_MAX_ARCHIVE_MEMBERS = 100_000
_SCHEMA_VERSION = 1


def _sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _cache_root(cache_root: Path | None = None) -> Path:
    if cache_root is not None:
        base = cache_root.expanduser().resolve()
    else:
        configured = os.environ.get("GLYCORNASCOUT_HOME")
        if configured:
            base = Path(configured).expanduser().resolve()
        elif xdg := os.environ.get("XDG_CACHE_HOME"):
            base = Path(xdg).expanduser().resolve() / "glycornascout"
        else:
            base = Path.home() / ".cache" / "glycornascout"
    return base / "motif-libraries" / LIBRARY_NAME / LIBRARY_RELEASE


def resolve_motif_species(value: str) -> tuple[str, str]:
    """Resolve a public species alias or canonical CISBP-RNA species key."""
    text = value.strip()
    key = text.casefold()
    if key in MOTIF_SPECIES:
        return key, MOTIF_SPECIES[key]
    canonical = text.replace(" ", "_")
    if canonical in _SPECIES_KEYS:
        return _SPECIES_KEYS[canonical], canonical
    supported = ", ".join(sorted(MOTIF_SPECIES))
    raise ToolError(f"Unsupported Motif species {value!r}; choose one of: {supported}")


def _pwm_member(motif_id: str) -> str:
    if (
        not motif_id
        or motif_id == "."
        or "/" in motif_id
        or "\\" in motif_id
        or "\x00" in motif_id
        or motif_id in {".", ".."}
    ):
        raise ToolError(f"Invalid CISBP-RNA motif identifier: {motif_id!r}")
    return f"pwms/{motif_id}.txt"


class _Source:
    """Read the official table and selected PWM files without extracting archives."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.kind = "directory"
        self._archive: zipfile.ZipFile | None = None
        self._members: dict[str, zipfile.ZipInfo] = {}
        self._prefix = ""
        try:
            if path.is_dir():
                if path.is_symlink():
                    raise ToolError("CISBP-RNA source directory must not be a symbolic link")
                table = path / "RBP_Information.txt"
                if table.is_symlink() or not table.is_file():
                    raise ToolError(
                        f"CISBP-RNA source directory is missing RBP_Information.txt: {path}"
                    )
                if not (path / "pwms").is_dir() or (path / "pwms").is_symlink():
                    raise ToolError(f"CISBP-RNA source directory is missing pwms/: {path}")
                self._table_path = table
                return
            if path.is_file():
                self.kind = "zip"
                self._archive = zipfile.ZipFile(path)
                names: dict[str, zipfile.ZipInfo] = {}
                members = self._archive.infolist()
                if len(members) > _MAX_ARCHIVE_MEMBERS:
                    raise ToolError("CISBP-RNA ZIP contains too many members")
                for info in members:
                    if info.is_dir():
                        continue
                    if stat.S_ISLNK(info.external_attr >> 16):
                        raise ToolError(
                            f"CISBP-RNA ZIP contains a symbolic link: {info.filename!r}"
                        )
                    relative = PurePosixPath(info.filename)
                    if (
                        relative.is_absolute()
                        or not relative.parts
                        or any(part in {"", ".", ".."} for part in relative.parts)
                        or "\\" in info.filename
                        or "\x00" in info.filename
                    ):
                        raise ToolError(
                            f"CISBP-RNA ZIP contains an unsafe member: {info.filename!r}"
                        )
                    names[relative.as_posix()] = info
                candidates = [
                    name
                    for name in names
                    if name == "RBP_Information.txt" or name.endswith("/RBP_Information.txt")
                ]
                if len(candidates) != 1:
                    raise ToolError(
                        "CISBP-RNA ZIP must contain exactly one RBP_Information.txt table"
                    )
                table_name = candidates[0]
                self._prefix = table_name[: -len("RBP_Information.txt")]
                if not any(name.startswith(f"{self._prefix}pwms/") for name in names):
                    raise ToolError("CISBP-RNA ZIP is missing pwms/ files")
                self._members = names
                return
            raise ToolError(f"CISBP-RNA source does not exist: {path}")
        except ToolError:
            self.close()
            raise
        except (OSError, RuntimeError, ValueError, zipfile.BadZipFile) as error:
            self.close()
            raise ToolError(f"Could not open CISBP-RNA source {path}: {error}") from None

    def close(self) -> None:
        if self._archive is not None:
            self._archive.close()
            self._archive = None

    def __enter__(self) -> _Source:
        return self

    def __exit__(self, *args: object) -> None:
        self.close()

    @property
    def table_sha256(self) -> str:
        return _sha256_bytes(self.table_bytes())

    @property
    def artifact_sha256(self) -> str:
        if self.kind == "zip":
            try:
                return _sha256_file(self.path)
            except OSError as error:
                raise ToolError(f"Could not read CISBP-RNA ZIP {self.path}: {error}") from None
        digest = hashlib.sha256()
        digest.update(b"RBP_Information.txt\0")
        digest.update(self.table_bytes())
        return digest.hexdigest()

    def table_bytes(self) -> bytes:
        if self.kind == "directory":
            try:
                size = self._table_path.stat().st_size
                if size > _MAX_SOURCE_TABLE_BYTES:
                    raise ToolError("CISBP-RNA RBP_Information.txt exceeds the 64 MiB limit")
                return self._table_path.read_bytes()
            except OSError as error:
                raise ToolError(f"Could not read CISBP-RNA RBP_Information.txt: {error}") from None
        assert self._archive is not None
        entry = self._prefix + "RBP_Information.txt"
        info = self._members[entry]
        if info.file_size > _MAX_SOURCE_TABLE_BYTES:
            raise ToolError("CISBP-RNA RBP_Information.txt exceeds the 64 MiB limit")
        try:
            with self._archive.open(info) as stream:
                payload = stream.read(_MAX_SOURCE_TABLE_BYTES + 1)
        except (OSError, RuntimeError, zipfile.BadZipFile, ValueError) as error:
            raise ToolError(f"Could not read CISBP-RNA RBP_Information.txt: {error}") from None
        if len(payload) > _MAX_SOURCE_TABLE_BYTES:
            raise ToolError("CISBP-RNA RBP_Information.txt exceeds the 64 MiB limit")
        return payload

    def pwm_exists(self, motif_id: str) -> bool:
        member = _pwm_member(motif_id)
        if self.kind == "directory":
            path = self.path / member
            return path.is_file() and not path.is_symlink()
        return self._prefix + member in self._members

    def pwm_bytes(self, motif_id: str) -> bytes:
        member = _pwm_member(motif_id)
        if self.kind == "directory":
            path = self.path / member
            if path.is_symlink() or not path.is_file():
                raise ToolError(f"CISBP-RNA PWM is missing or not a regular file: {member}")
            try:
                if path.stat().st_size > _MAX_PWM_BYTES:
                    raise ToolError(f"CISBP-RNA PWM exceeds the 4 MiB limit: {member}")
                return path.read_bytes()
            except OSError as error:
                raise ToolError(f"Could not read CISBP-RNA PWM {member}: {error}") from None
        assert self._archive is not None
        info = self._members[self._prefix + member]
        if info.file_size > _MAX_PWM_BYTES:
            raise ToolError(f"CISBP-RNA PWM exceeds the 4 MiB limit: {member}")
        try:
            with self._archive.open(info) as stream:
                payload = stream.read(_MAX_PWM_BYTES + 1)
        except (OSError, RuntimeError, zipfile.BadZipFile, ValueError) as error:
            raise ToolError(f"Could not read CISBP-RNA PWM {member}: {error}") from None
        if len(payload) > _MAX_PWM_BYTES:
            raise ToolError(f"CISBP-RNA PWM exceeds the 4 MiB limit: {member}")
        return payload


def _parse_table(
    payload: bytes,
    *,
    species_name: str,
) -> tuple[dict[str, list[dict[str, str]]], set[str]]:
    try:
        text = payload.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise ToolError(f"CISBP-RNA RBP_Information.txt is not valid UTF-8: {error}") from None
    reader = csv.reader(io.StringIO(text), delimiter="\t")
    try:
        header = next(reader)
    except StopIteration:
        raise ToolError("CISBP-RNA RBP_Information.txt is empty") from None
    counts = {name: header.count(name) for name in _REQUIRED_COLUMNS}
    invalid = [name for name, count in counts.items() if count != 1]
    if invalid:
        raise ToolError(
            "CISBP-RNA RBP_Information.txt needs one column for each of " + ", ".join(invalid)
        )
    indices = {name: header.index(name) for name in _REQUIRED_COLUMNS}
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    metadata_ids: set[str] = set()
    for line_number, row in enumerate(reader, 2):
        if not row or all(not value for value in row):
            continue
        if len(row) != len(header):
            raise ToolError(
                f"CISBP-RNA RBP_Information.txt row {line_number} has "
                f"{len(row)} fields; expected {len(header)}"
            )
        if row[indices["RBP_Species"]] != species_name:
            continue
        if row[indices["RBP_Status"]] not in {"D", "I"}:
            continue
        motif_id = row[indices["Motif_ID"]]
        _pwm_member(motif_id)
        if not motif_id.endswith(f"_{LIBRARY_RELEASE}"):
            raise ToolError(
                f"CISBP-RNA table row {line_number} is not Build {LIBRARY_RELEASE}: {motif_id!r}"
            )
        metadata_ids.add(motif_id)
        grouped[motif_id].append(
            {
                "RBP_Name": row[indices["RBP_Name"]],
                "RBP_Status": row[indices["RBP_Status"]],
                "MSource_Type": row[indices["MSource_Type"]],
            }
        )
    if not grouped:
        raise ToolError(f"CISBP-RNA RBP_Information.txt has no D/I motifs for {species_name}")
    return grouped, metadata_ids


def _parse_matrix(motif_id: str, payload: bytes) -> list[list[float]]:
    try:
        text = payload.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        raise ToolError(f"CISBP-RNA PWM {motif_id} is not valid UTF-8: {error}") from None
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise ToolError(f"CISBP-RNA PWM {motif_id} is empty")
    header = [part.strip() for part in lines[0].split("\t")]
    if header != ["Pos", "A", "C", "G", "U"]:
        raise ToolError(
            f"CISBP-RNA PWM {motif_id} header must be Pos, A, C, G, U separated by tabs"
        )
    matrix: list[list[float]] = []
    for row_number, line in enumerate(lines[1:], 2):
        fields = [part.strip() for part in line.split("\t")]
        if len(fields) != 5:
            raise ToolError(f"CISBP-RNA PWM {motif_id} row {row_number} needs five columns")
        try:
            int(fields[0])
            values = [float(value) for value in fields[1:]]
        except ValueError:
            raise ToolError(
                f"CISBP-RNA PWM {motif_id} row {row_number} has a nonnumeric value"
            ) from None
        if (
            any(not math.isfinite(value) or value < 0 for value in values)
            or abs(sum(values) - 1.0) > 0.02
        ):
            raise ToolError(
                f"CISBP-RNA PWM {motif_id} row {row_number} is not a probability distribution"
            )
        matrix.append(values)
    if not matrix:
        raise ToolError(f"CISBP-RNA PWM {motif_id} has no matrix rows")
    return matrix


def _meme_text(motifs: dict[str, dict[str, object]]) -> bytes:
    lines = [
        "MEME version 5",
        "",
        "ALPHABET= ACGT",
        "",
        "strands: + -",
        "",
        "Background letter frequencies",
        "A 0.25 C 0.25 G 0.25 T 0.25",
    ]
    for tool_id in sorted(motifs):
        matrix = motifs[tool_id]["matrix"]
        assert isinstance(matrix, list)
        lines.append("")
        lines.append(f"MOTIF {tool_id}")
        lines.append(f"letter-probability matrix: alength= 4 w= {len(matrix)}")
        lines.extend(" ".join(f"{float(value):.8g}" for value in row) for row in matrix)
    return ("\n".join(lines) + "\n").encode("utf-8")


def _build_library(
    source: _Source,
    *,
    short_species: str,
    species_name: str,
) -> tuple[dict[str, bytes], dict[str, object]]:
    table = source.table_bytes()
    grouped, metadata_ids = _parse_table(table, species_name=species_name)
    empty_ids: list[str] = []
    selected: dict[str, list[dict[str, str]]] = {}
    matrices: dict[str, list[list[float]]] = {}
    pwm_payloads: dict[str, bytes] = {}
    for motif_id in sorted(grouped):
        if not source.pwm_exists(motif_id):
            raise ToolError(f"CISBP-RNA PWM file is missing for {motif_id}")
        payload = source.pwm_bytes(motif_id)
        pwm_payloads[motif_id] = payload
        if not payload:
            empty_ids.append(motif_id)
            continue
        selected[motif_id] = grouped[motif_id]
        matrices[motif_id] = _parse_matrix(motif_id, payload)
    if not selected:
        raise ToolError(f"CISBP-RNA has no nonempty D/I motifs for {species_name}")

    motifs: dict[str, dict[str, object]] = {}
    for motif_id in sorted(selected):
        tool_id = motif_id.replace(".", "_")
        if tool_id in motifs:
            raise ToolError(f"CISBP-RNA motif identifier collision: {motif_id}")
        rows = selected[motif_id]
        motifs[tool_id] = {
            "source_id": motif_id,
            "rbp": " | ".join(sorted({row["RBP_Name"] for row in rows})),
            "evidence": sorted({row["RBP_Status"] for row in rows}),
            "source_types": sorted({row["MSource_Type"] for row in rows}),
            "matrix": matrices[motif_id],
        }
    direct_count = sum(any(row["RBP_Status"] == "D" for row in rows) for rows in selected.values())
    inferred_count = len(selected) - direct_count
    species_entry = {
        "value": species_name,
        "label": species_name.replace("_", " "),
        "motif_count": len(motifs),
        "direct_motif_count": direct_count,
        "inferred_motif_count": inferred_count,
    }
    catalog = {
        "schema_version": _SCHEMA_VERSION,
        "library": LIBRARY_NAME,
        "release": LIBRARY_RELEASE,
        "source_url": SOURCE_URL,
        "source_table": "RBP_Information.txt",
        "source_sha256": _sha256_bytes(table),
        "species": [species_entry],
    }
    files = {
        "catalog.json": (
            json.dumps(catalog, ensure_ascii=True, indent=2, sort_keys=True) + "\n"
        ).encode("utf-8"),
        f"libraries/{species_name}.json": (
            json.dumps(motifs, ensure_ascii=True, sort_keys=True, separators=(",", ":")) + "\n"
        ).encode("utf-8"),
        f"libraries/{species_name}.meme": _meme_text(motifs),
    }
    file_hashes = {name: _sha256_bytes(payload) for name, payload in sorted(files.items())}
    content_sha256 = _content_sha256(file_hashes)
    directory_hasher = hashlib.sha256()
    directory_hasher.update(b"RBP_Information.txt\0")
    directory_hasher.update(table)
    for motif_id in sorted(selected):
        directory_hasher.update(f"\0PWMS\0{motif_id}\0".encode("ascii"))
        directory_hasher.update(pwm_payloads[motif_id])
    source_identity = (
        source.artifact_sha256 if source.kind == "zip" else directory_hasher.hexdigest()
    )
    manifest: dict[str, object] = {
        "schema_version": _SCHEMA_VERSION,
        "library": LIBRARY_NAME,
        "release": LIBRARY_RELEASE,
        "species": species_name,
        "species_public": short_species,
        "metadata_motif_count": len(metadata_ids),
        "motif_count": len(motifs),
        "direct_motif_count": direct_count,
        "inferred_motif_count": inferred_count,
        "empty_pwm_motif_count": len(empty_ids),
        "empty_pwm_motif_ids": empty_ids,
        "evidence": EVIDENCE_LABEL,
        "source": {
            "kind": source.kind,
            "name": source.path.name,
            "artifact_sha256": source_identity,
            "table_sha256": _sha256_bytes(table),
        },
        "files": file_hashes,
        "content_sha256": content_sha256,
    }
    return files, manifest


def _content_sha256(file_hashes: dict[str, str]) -> str:
    digest = hashlib.sha256()
    for name in sorted(file_hashes):
        digest.update(f"{name}\0{file_hashes[name]}\n".encode())
    return digest.hexdigest()


@contextmanager
def _cache_lock(path: Path) -> Iterator[None]:
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        handle = path.open("a+b")
    except OSError as error:
        raise ToolError(f"Could not open Motif cache lock {path}: {error}") from None
    with handle:
        if os.name == "posix":
            import fcntl

            fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            if os.name == "posix":
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _validate_manifest(
    resource: Path,
    *,
    expected_species: str | None = None,
) -> dict[str, object]:
    manifest_path = resource / "manifest.json"
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ToolError(f"Motif library manifest is unreadable: {error}") from None
    if not isinstance(manifest, dict) or manifest.get("schema_version") != _SCHEMA_VERSION:
        raise ToolError("Motif library manifest has an unsupported schema_version")
    if manifest.get("library") != LIBRARY_NAME or manifest.get("release") != LIBRARY_RELEASE:
        raise ToolError(f"Motif library must be {LIBRARY_NAME} {LIBRARY_RELEASE}")
    species = manifest.get("species")
    if not isinstance(species, str) or species not in _SPECIES_KEYS:
        raise ToolError("Motif library manifest has an invalid species")
    if expected_species is not None and species != expected_species:
        raise ToolError(
            f"Motif library contains {species}, not requested species {expected_species}"
        )
    files = manifest.get("files")
    if not isinstance(files, dict) or not files:
        raise ToolError("Motif library manifest has no file digest inventory")
    required = {
        "catalog.json",
        f"libraries/{species}.json",
        f"libraries/{species}.meme",
    }
    if set(files) != required:
        raise ToolError("Motif library manifest has an unexpected file inventory")
    for relative, expected in sorted(files.items()):
        if not isinstance(relative, str) or not isinstance(expected, str):
            raise ToolError("Motif library manifest contains an invalid file record")
        path = resource / relative
        if path.is_symlink() or not path.is_file():
            raise ToolError(f"Motif library file is missing: {relative}")
        try:
            digest = _sha256_file(path)
        except OSError as error:
            raise ToolError(f"Motif library file is unreadable: {relative}: {error}") from None
        if digest != expected:
            raise ToolError(f"Motif library file digest changed: {relative}")
    content = _content_sha256({str(k): str(v) for k, v in files.items()})
    if manifest.get("content_sha256") != content:
        raise ToolError("Motif library content digest differs from its manifest")
    declared_count = manifest.get("motif_count")
    library_path = resource / f"libraries/{species}.json"
    try:
        library = json.loads(library_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ToolError(f"Motif library JSON is unreadable: {error}") from None
    if not isinstance(library, dict) or not library:
        raise ToolError("Motif library JSON is empty or malformed")
    if not isinstance(declared_count, int) or declared_count != len(library):
        raise ToolError("Motif library motif_count differs from its JSON library")
    try:
        meme = (resource / f"libraries/{species}.meme").read_text(encoding="utf-8")
    except (OSError, UnicodeError) as error:
        raise ToolError(f"Motif library MEME file is unreadable: {error}") from None
    if not meme.startswith("MEME version") or "MOTIF " not in meme:
        raise ToolError("Motif library MEME file is malformed")
    meme_ids = re.findall(r"^MOTIF\s+(\S+)\s*$", meme, re.MULTILINE)
    if len(meme_ids) != len(set(meme_ids)) or set(meme_ids) != set(library):
        raise ToolError("Motif library MEME identifiers differ from its JSON library")
    return manifest


def _validate_directory(
    resource: Path,
    *,
    expected_species: str | None = None,
) -> dict[str, object]:
    if resource.is_symlink() or not resource.is_dir():
        raise ToolError(f"Motif library directory does not exist: {resource}")
    return _validate_manifest(resource, expected_species=expected_species)


def _atomic_json(path: Path, payload: dict[str, object]) -> None:
    encoded = (json.dumps(payload, ensure_ascii=True, indent=2, sort_keys=True) + "\n").encode(
        "utf-8"
    )
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        dir=path.parent,
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as stream:
            stream.write(encoded)
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


def prepare_motif_library(
    species: str,
    source: str | Path,
    *,
    cache_root: Path | None = None,
) -> dict[str, object]:
    """Build or reuse one content-addressed CISBP-RNA species library."""
    short_species, species_name = resolve_motif_species(species)
    candidate = Path(source).expanduser()
    if candidate.is_symlink():
        raise ToolError("CISBP-RNA source path must not be a symbolic link")
    source_path = candidate.resolve()
    root = _cache_root(cache_root) / species_name
    with _Source(source_path) as reader:
        files, manifest = _build_library(
            reader,
            short_species=short_species,
            species_name=species_name,
        )
    content_sha256 = str(manifest["content_sha256"])
    destination = root / content_sha256
    lock = root / ".lock"
    with _cache_lock(lock):
        reusable = destination.is_dir() and not destination.is_symlink()
        if reusable:
            try:
                existing = _validate_directory(destination, expected_species=species_name)
            except ToolError:
                reusable = False
            else:
                manifest = existing
        if not reusable:
            temporary = Path(tempfile.mkdtemp(prefix=f".{content_sha256}.", dir=root))
            try:
                for relative, payload in files.items():
                    target = temporary / relative
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(payload)
                (temporary / "manifest.json").write_text(
                    json.dumps(manifest, ensure_ascii=True, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8",
                )
                _validate_directory(temporary, expected_species=species_name)
                if destination.is_symlink() or destination.is_file():
                    destination.unlink()
                elif destination.exists():
                    shutil.rmtree(destination)
                temporary.replace(destination)
            except BaseException:
                shutil.rmtree(temporary, ignore_errors=True)
                raise
        manifest_path = destination / "manifest.json"
        manifest_sha256 = _sha256_file(manifest_path)
        pointer = {
            "schema_version": _SCHEMA_VERSION,
            "library": LIBRARY_NAME,
            "release": LIBRARY_RELEASE,
            "species": species_name,
            "species_public": short_species,
            "content_sha256": content_sha256,
            "path": content_sha256,
            "manifest_sha256": manifest_sha256,
        }
        _atomic_json(root / "current.json", pointer)
    return {
        "status": "prepared",
        "reused": reusable,
        "library": LIBRARY_NAME,
        "release": LIBRARY_RELEASE,
        "species": species_name,
        "species_public": short_species,
        "metadata_motif_count": manifest["metadata_motif_count"],
        "motif_count": manifest["motif_count"],
        "empty_pwm_motif_count": manifest["empty_pwm_motif_count"],
        "source": manifest["source"],
        "content_sha256": content_sha256,
        "manifest_sha256": manifest_sha256,
        "path": str(destination),
        "cache_root": str(root.parent),
    }


def prepared_motif_library(
    species: str,
    *,
    cache_root: Path | None = None,
) -> Path | None:
    """Return the current verified local library for one species, if prepared."""
    _, species_name = resolve_motif_species(species)
    root = _cache_root(cache_root) / species_name
    pointer_path = root / "current.json"
    if not pointer_path.exists():
        return None
    try:
        pointer = json.loads(pointer_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ToolError(f"Prepared Motif library pointer is unreadable: {error}") from None
    if not isinstance(pointer, dict) or pointer.get("schema_version") != _SCHEMA_VERSION:
        raise ToolError("Prepared Motif library pointer has an unsupported schema_version")
    content = pointer.get("content_sha256")
    target = pointer.get("path")
    if (
        pointer.get("library") != LIBRARY_NAME
        or pointer.get("release") != LIBRARY_RELEASE
        or pointer.get("species") != species_name
        or not isinstance(content, str)
        or re.fullmatch(r"[0-9a-f]{64}", content) is None
        or target != content
    ):
        raise ToolError("Prepared Motif library pointer does not match this species or release")
    resource = root / content
    manifest = _validate_directory(resource, expected_species=species_name)
    manifest_path = resource / "manifest.json"
    try:
        manifest_sha256 = _sha256_file(manifest_path)
    except OSError as error:
        raise ToolError(f"Prepared Motif library manifest is unreadable: {error}") from None
    if pointer.get("manifest_sha256") != manifest_sha256:
        raise ToolError("Prepared Motif library manifest digest differs from its pointer")
    if manifest.get("content_sha256") != content:
        raise ToolError("Prepared Motif library content digest differs from its pointer")
    return resource


def inspect_motif_library_resource(
    resource: Path,
    species: str,
) -> dict[str, object]:
    """Validate a prepared or legacy explicit resource and return library identity."""
    _, species_name = resolve_motif_species(species)
    if resource.is_symlink():
        raise ToolError("Motif library directory must not be a symbolic link")
    manifest_path = resource / "manifest.json"
    if manifest_path.is_symlink():
        raise ToolError("Motif library manifest must not be a symbolic link")
    if manifest_path.is_file():
        manifest = _validate_directory(resource, expected_species=species_name)
        source = manifest.get("source")
        source_metadata = source if isinstance(source, dict) else {}
        return {
            "name": manifest["library"],
            "release": manifest["release"],
            "species": manifest["species"],
            "motif_count": manifest["motif_count"],
            "evidence": manifest["evidence"],
            "empty_pwm_motif_count": manifest["empty_pwm_motif_count"],
            "source_sha256": source_metadata.get("artifact_sha256"),
            "source_table_sha256": source_metadata.get("table_sha256"),
            "content_sha256": manifest["content_sha256"],
            "manifest_sha256": _sha256_file(manifest_path),
        }
    json_path = resource / "libraries" / f"{species_name}.json"
    meme_path = resource / "libraries" / f"{species_name}.meme"
    for path in (json_path, meme_path):
        if path.is_symlink() or not path.is_file():
            raise ToolError(
                f"Motif library is missing {species_name} files: {path}. "
                f"Prepare CISBP-RNA {LIBRARY_RELEASE} for this species."
            )
    try:
        motifs = json.loads(json_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ToolError(f"Motif library JSON is unreadable: {error}") from None
    if not isinstance(motifs, dict) or not motifs:
        raise ToolError(f"Motif library JSON is empty or malformed: {json_path}")
    for tool_id, motif in motifs.items():
        if not isinstance(tool_id, str) or not isinstance(motif, dict):
            raise ToolError(f"Motif library JSON contains an invalid motif record: {json_path}")
        source_id = motif.get("source_id")
        matrix = motif.get("matrix")
        evidence = motif.get("evidence")
        if (
            not isinstance(source_id, str)
            or source_id.replace(".", "_") != tool_id
            or not source_id.endswith(f"_{LIBRARY_RELEASE}")
        ):
            raise ToolError(f"Motif library motif identity is invalid: {tool_id}")
        if (
            not isinstance(evidence, list)
            or not evidence
            or any(value not in {"D", "I"} for value in evidence)
        ):
            raise ToolError(f"Motif library evidence is invalid: {tool_id}")
        if not isinstance(matrix, list) or not matrix:
            raise ToolError(f"Motif library matrix is missing: {tool_id}")
        for row in matrix:
            if (
                not isinstance(row, list)
                or len(row) != 4
                or any(
                    not isinstance(value, (int, float))
                    or isinstance(value, bool)
                    or not math.isfinite(float(value))
                    or value < 0
                    for value in row
                )
                or abs(sum(float(value) for value in row) - 1.0) > 0.02
            ):
                raise ToolError(f"Motif library matrix is invalid: {tool_id}")
    try:
        meme = meme_path.read_text(encoding="utf-8", errors="strict")
    except (OSError, UnicodeError) as error:
        raise ToolError(f"Motif library MEME file is unreadable: {error}") from None
    if not meme.startswith("MEME version") or "MOTIF " not in meme:
        raise ToolError(f"Motif library MEME file is malformed: {meme_path}")
    meme_ids = re.findall(r"^MOTIF\s+(\S+)\s*$", meme, re.MULTILINE)
    if len(meme_ids) != len(set(meme_ids)) or set(meme_ids) != set(motifs):
        raise ToolError("Motif library MEME identifiers differ from its JSON library")
    library_name = LIBRARY_NAME
    release = LIBRARY_RELEASE
    source_sha256: object = None
    catalog_path = resource / "catalog.json"
    if catalog_path.is_symlink():
        raise ToolError("Motif library catalog must not be a symbolic link")
    if catalog_path.is_file():
        try:
            catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise ToolError(f"Motif library catalog is unreadable: {error}") from None
        if isinstance(catalog, dict):
            if isinstance(catalog.get("library"), str):
                library_name = catalog["library"]
            if isinstance(catalog.get("release"), str):
                release = catalog["release"]
            if library_name != LIBRARY_NAME or release != LIBRARY_RELEASE:
                raise ToolError(
                    f"Motif library catalog must identify {LIBRARY_NAME} {LIBRARY_RELEASE}"
                )
            source_sha256 = catalog.get("source_sha256")
    return {
        "name": library_name,
        "release": release,
        "species": species_name,
        "motif_count": len(motifs),
        "evidence": EVIDENCE_LABEL,
        "source_sha256": source_sha256,
    }


def diagnose_motif_libraries(cache_root: Path | None = None) -> dict[str, object]:
    """Summarize prepared cache state for the optional doctor check."""
    base = _cache_root(cache_root)
    available: list[str] = []
    invalid: dict[str, str] = {}
    unprepared: list[str] = []
    for short_species in sorted(MOTIF_SPECIES):
        pointer = base / MOTIF_SPECIES[short_species] / "current.json"
        if not pointer.exists():
            unprepared.append(short_species)
            continue
        try:
            prepared_motif_library(short_species, cache_root=cache_root)
        except ToolError as error:
            invalid[short_species] = str(error)
        else:
            available.append(short_species)
    return {
        "root": str(base),
        "available_species": available,
        "unprepared_species": unprepared,
        "invalid_species": invalid,
    }


def library_availability_error(short_species: str) -> str:
    """Return the public preparation command for one missing species."""
    canonical = MOTIF_SPECIES.get(short_species, short_species)
    key = _SPECIES_KEYS.get(canonical, short_species)
    return (
        f"Motif library is unavailable for {canonical}. Prepare CISBP-RNA "
        f"{LIBRARY_RELEASE} locally with `glycornascout motif-library prepare "
        f"--species {key} --source-dir /path/to/CISBP-RNA_entire_RBPinfo_PWMs.zip`, "
        "or pass --motif-resource-dir."
    )
