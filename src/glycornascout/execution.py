"""Shared file I/O and output lifecycle safeguards for execution boundaries."""

from __future__ import annotations

import errno
import os
import shutil
import stat
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager, suppress
from pathlib import Path
from types import TracebackType
from typing import BinaryIO, Literal, NoReturn, TextIO, TypeVar

from glycornascout.errors import GlycoRNAScoutError

_Error = TypeVar("_Error", bound=GlycoRNAScoutError)

_TEXT_SOURCE_FORMATS = (
    "bed",
    "csv",
    "fasta",
    "fastq",
    "gff",
    "gtf",
    "json",
    "sam",
    "tsv",
    "txt",
    "vcf",
    "yaml",
    "yml",
)


def _public_error(error: BaseException) -> str:
    from glycornascout.runtime import public_native_label

    return public_native_label(str(error))


def raise_domain_error(
    error_type: type[GlycoRNAScoutError],
    context: str,
    error: BaseException,
) -> NoReturn:
    """Translate a low-level filesystem or decoding failure at the public boundary."""
    raise error_type(f"{context}: {_public_error(error)}") from None


def require_regular_file(path: Path, *, error_type: type[_Error], context: str) -> Path:
    """Require a regular, non-symlink input without opening it."""
    try:
        invalid = path.is_symlink() or not path.is_file()
    except (OSError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not inspect {context}", error)
    if invalid:
        raise error_type(f"{context} must be an existing regular file: {path}")
    return path


def require_directory(path: Path, *, error_type: type[_Error], context: str) -> Path:
    """Require an existing directory without opening its contents."""
    try:
        valid = path.is_dir()
    except (OSError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not inspect {context}", error)
    if not valid:
        raise error_type(f"{context} must be an existing directory: {path}")
    return path


def normalize_absolute_path(
    value: str | Path,
    *,
    error_type: type[_Error],
    context: str,
) -> Path:
    """Resolve one execution path and translate filesystem failures."""
    try:
        path = Path(value).expanduser()
        _reject_symlink_cycles(path)
        return path.resolve()
    except (OSError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not normalize {context}", error)


def _reject_symlink_cycles(path: Path) -> None:
    """Use lstat/stat probing so cycles fail consistently across Python versions."""
    current = path.expanduser().absolute()
    while True:
        try:
            path_stat = os.lstat(current)
        except FileNotFoundError:
            pass
        else:
            if stat.S_ISLNK(path_stat.st_mode):
                with suppress(FileNotFoundError):
                    current.stat()
        parent = current.parent
        if parent == current:
            return
        current = parent


def read_utf8_text(
    path: Path,
    *,
    error_type: type[_Error],
    context: str,
) -> str:
    """Read one UTF-8 text input and expose only a domain exception."""
    require_regular_file(path, error_type=error_type, context=context)
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not read {context}", error)


def read_fasta_or_inline(
    value: str | Path,
    *,
    error_type: type[_Error],
    context: str,
) -> str:
    """Read an existing FASTA file or preserve an explicit inline FASTA string."""
    if isinstance(value, str) and ("\n" in value or value.lstrip().startswith(">")):
        return value
    try:
        path = Path(value).expanduser()
    except (OSError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not normalize {context}", error)
    return read_utf8_text(path, error_type=error_type, context=context)


def validate_fasta_text(
    text: str,
    *,
    error_type: type[_Error],
    context: str,
) -> None:
    """Validate the minimum FASTA contract before an output directory is created."""
    lines = text.splitlines()
    first = next((line.strip() for line in lines if line.strip()), "")
    if not first.startswith(">") or not first[1:].strip():
        raise error_type(f"{context} must contain a non-empty FASTA header")
    if "\x00" in text:
        raise error_type(f"{context} contains a NUL byte and is not valid text FASTA")
    if not any(line and not line.startswith(">") for line in lines):
        raise error_type(f"{context} does not contain a FASTA sequence")


def validate_tsv_text(
    text: str,
    *,
    error_type: type[_Error],
    context: str,
) -> None:
    """Validate a tab-delimited header before an output directory is created."""
    first = next((line.rstrip("\r\n") for line in text.splitlines() if line.strip()), "")
    if not first or "\t" not in first:
        raise error_type(f"{context} must contain a tab-delimited header")
    if any(not column.strip() for column in first.split("\t")):
        raise error_type(f"{context} contains an empty header field")
    if "\x00" in text:
        raise error_type(f"{context} contains a NUL byte and is not valid text TSV")


@contextmanager
def open_utf8_text(
    path: Path,
    *,
    error_type: type[_Error],
    context: str,
    gzip_input: bool = False,
    newline: str | None = None,
) -> Iterator[TextIO]:
    """Open UTF-8 input and translate decoding or operating-system failures."""
    import gzip

    require_regular_file(path, error_type=error_type, context=context)
    opener = gzip.open if gzip_input else open
    try:
        stream = opener(path, "rt", encoding="utf-8", newline=newline)
    except (OSError, UnicodeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not open {context}", error)
    try:
        yield stream
    except (OSError, UnicodeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not read {context}", error)
    finally:
        try:
            stream.close()
        except (OSError, UnicodeError, ValueError) as error:
            raise_domain_error(error_type, f"Could not close {context}", error)


def validate_utf8_source(
    path: Path,
    *,
    source_format: str,
    error_type: type[_Error],
    context: str,
) -> None:
    """Decode and lightly validate a local source before creating build outputs."""
    selected_format = source_format.strip().casefold()
    if not selected_format.startswith(_TEXT_SOURCE_FORMATS):
        return
    gzip_input = path.suffix.casefold() == ".gz"
    first_data = ""
    with open_utf8_text(
        path,
        error_type=error_type,
        context=context,
        gzip_input=gzip_input,
    ) as stream:
        for line in stream:
            if "\x00" in line:
                raise error_type(f"{context} contains a NUL byte")
            if line.strip() and not line.startswith("#") and not first_data:
                first_data = line
    if selected_format.startswith("FASTA") and (
        not first_data.startswith(">") or not first_data[1:].strip()
    ):
        raise error_type(f"{context} must contain a FASTA header")
    if selected_format.startswith(("GTF", "GFF")) and (
        not first_data or len(first_data.rstrip("\r\n").split("\t")) != 9
    ):
        raise error_type(f"{context} must contain a 9-column GTF/GFF record")
    if selected_format in {"TSV", "CSV"}:
        delimiter = "\t" if selected_format == "TSV" else ","
        if not first_data or delimiter not in first_data:
            raise error_type(f"{context} must contain a delimited header")


def _missing_parents(
    path: Path,
    *,
    error_type: type[_Error],
    context: str,
) -> list[Path]:
    missing: list[Path] = []
    selected = path
    try:
        while not selected.exists() and not selected.is_symlink():
            missing.append(selected)
            parent = selected.parent
            if parent == selected:
                break
            selected = parent
    except (OSError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not inspect {context}", error)
    return missing


def _remove_empty_directories(
    paths: list[Path],
    *,
    error_type: type[_Error],
    context: str,
) -> None:
    for path in paths:
        try:
            path.rmdir()
        except FileNotFoundError:
            continue
        except OSError as error:
            if error.errno in {errno.EEXIST, errno.ENOTEMPTY}:
                break
            raise_domain_error(error_type, f"Could not clean {context}", error)


class OutputDirectoryTransaction:
    """Create an execution output only after preflight and roll back failed materialization."""

    def __init__(self, path: Path, *, error_type: type[_Error]) -> None:
        self.path = path
        self.error_type = error_type
        self._entered = False
        self._existed = False
        self._before: set[str] = set()
        self._missing_parents: list[Path] = []

    def __enter__(self) -> Path:
        try:
            if self.path.is_symlink():
                raise self.error_type(f"Output directory must not be a symlink: {self.path}")
            exists = self.path.exists()
            if exists and not self.path.is_dir():
                raise self.error_type(f"Output path must be a directory: {self.path}")
        except (OSError, RuntimeError, ValueError) as error:
            raise_domain_error(
                self.error_type,
                f"Could not inspect output directory {self.path}",
                error,
            )
        self._existed = exists
        if self._existed:
            try:
                self._before = {child.name for child in self.path.iterdir()}
            except (OSError, RuntimeError, ValueError) as error:
                raise_domain_error(
                    self.error_type,
                    f"Could not inspect output directory {self.path}",
                    error,
                )
        self._missing_parents = _missing_parents(
            self.path,
            error_type=self.error_type,
            context=f"output directory {self.path}",
        )
        try:
            self.path.mkdir(parents=True, exist_ok=True)
        except (OSError, RuntimeError, ValueError) as error:
            try:
                _remove_empty_directories(
                    self._missing_parents,
                    error_type=self.error_type,
                    context=f"output directory {self.path}",
                )
            except GlycoRNAScoutError:
                raise
            raise_domain_error(
                self.error_type,
                f"Could not create output directory {self.path}",
                error,
            )
        self._entered = True
        return self.path

    def rollback(self) -> None:
        """Remove files created by this transaction without deleting pre-existing outputs."""
        if not self._entered:
            return
        try:
            try:
                if self._existed and self.path.is_dir():
                    for child in self.path.iterdir():
                        if child.name in self._before:
                            continue
                        if child.is_dir() and not child.is_symlink():
                            shutil.rmtree(child)
                        else:
                            child.unlink(missing_ok=True)
                    _remove_empty_directories(
                        self._missing_parents,
                        error_type=self.error_type,
                        context=f"output directory {self.path}",
                    )
                elif self.path.is_dir():
                    shutil.rmtree(self.path)
                    _remove_empty_directories(
                        self._missing_parents[1:],
                        error_type=self.error_type,
                        context=f"output directory {self.path}",
                    )
            except (OSError, RuntimeError, ValueError) as error:
                raise_domain_error(
                    self.error_type,
                    f"Could not roll back output directory {self.path}",
                    error,
                )
        finally:
            self._entered = False

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> Literal[False]:
        if exc_type is not None:
            self.rollback()
        else:
            self._entered = False
        return False


class OutputDirectoryLock:
    """Hold an exclusive, non-blocking lifecycle lock for one output directory."""

    def __init__(
        self,
        path: Path,
        *,
        error_type: type[_Error],
        context: str,
    ) -> None:
        self.path = path
        self.error_type = error_type
        self.context = context
        self._stream: BinaryIO | None = None

    def __enter__(self) -> OutputDirectoryLock:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            stream = self.path.open("a+b")
            self._stream = stream
            stream.seek(0)
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(  # type: ignore[attr-defined]
                    stream.fileno(),
                    msvcrt.LK_NBLCK,  # type: ignore[attr-defined]
                    1,
                )
            else:
                import fcntl

                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            stream.seek(0)
            stream.truncate()
            stream.write(f"pid={os.getpid()}\n".encode("ascii"))
            stream.flush()
            return self
        except OSError as error:
            stream_to_close = self._stream
            self._stream = None
            if stream_to_close is not None:
                stream_to_close.close()
            if error.errno in {errno.EACCES, errno.EAGAIN, errno.EDEADLK}:
                raise self.error_type(
                    f"{self.context} is already locked by another GlycoRNAScout process: "
                    f"{self.path.parent}"
                ) from None
            raise_domain_error(
                self.error_type,
                f"Could not lock {self.context}",
                error,
            )
        except (RuntimeError, ValueError) as error:
            stream_to_close = self._stream
            self._stream = None
            if stream_to_close is not None:
                stream_to_close.close()
            raise_domain_error(
                self.error_type,
                f"Could not lock {self.context}",
                error,
            )

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> Literal[False]:
        stream = self._stream
        self._stream = None
        if stream is None:
            return False
        try:
            stream.seek(0)
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(  # type: ignore[attr-defined]
                    stream.fileno(),
                    msvcrt.LK_UNLCK,  # type: ignore[attr-defined]
                    1,
                )
            else:
                import fcntl

                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
        except OSError as error:
            if exc_type is None:
                raise_domain_error(
                    self.error_type,
                    f"Could not unlock {self.context}",
                    error,
                )
        finally:
            try:
                stream.close()
            except OSError as error:
                if exc_type is None:
                    raise_domain_error(
                        self.error_type,
                        f"Could not close {self.context}",
                        error,
                    )
        return False


def write_text_atomic(
    path: Path,
    text: str,
    *,
    error_type: type[_Error],
    context: str,
    overwrite: bool = True,
) -> Path:
    """Atomically publish text after all content has been generated in memory."""
    temporary: Path | None = None
    missing: list[Path] = []
    try:
        if path.is_symlink():
            raise error_type(f"{context} destination must not be a symlink: {path}")
        missing = _missing_parents(
            path.parent,
            error_type=error_type,
            context=f"{context} destination",
        )
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".part",
            delete=False,
        ) as stream:
            temporary = Path(stream.name)
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        if overwrite:
            temporary.replace(path)
        else:
            os.link(temporary, path)
            temporary.unlink()
        temporary = None
        return path
    except FileExistsError:
        raise error_type(f"{context} destination already exists: {path}") from None
    except (OSError, UnicodeError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not write {context}", error)
    finally:
        try:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
            if not path.exists():
                _remove_empty_directories(
                    missing,
                    error_type=error_type,
                    context=f"{context} destination",
                )
        except (OSError, RuntimeError, ValueError) as error:
            raise_domain_error(error_type, f"Could not clean {context}", error)


def publish_stream_atomic(
    source: BinaryIO,
    destination: Path,
    *,
    error_type: type[_Error],
    context: str,
    overwrite: bool = False,
) -> Path:
    """Atomically publish a fully staged binary stream."""
    temporary: Path | None = None
    missing: list[Path] = []
    try:
        if destination.is_symlink():
            raise error_type(f"{context} destination must not be a symlink: {destination}")
        missing = _missing_parents(
            destination.parent,
            error_type=error_type,
            context=f"{context} destination",
        )
        destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="w+b",
            dir=destination.parent,
            prefix=f".{destination.name}.",
            suffix=".part",
            delete=False,
        ) as target:
            temporary = Path(target.name)
            shutil.copyfileobj(source, target, 8 * 1024 * 1024)
            target.flush()
            os.fsync(target.fileno())
        if overwrite:
            temporary.replace(destination)
        else:
            os.link(temporary, destination)
            temporary.unlink()
        temporary = None
        return destination
    except FileExistsError:
        raise error_type(f"{context} destination already exists: {destination}") from None
    except (OSError, UnicodeError, RuntimeError, ValueError) as error:
        raise_domain_error(error_type, f"Could not write {context}", error)
    finally:
        try:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
            if not destination.exists():
                _remove_empty_directories(
                    missing,
                    error_type=error_type,
                    context=f"{context} destination",
                )
        except (OSError, RuntimeError, ValueError) as error:
            raise_domain_error(error_type, f"Could not clean {context}", error)
