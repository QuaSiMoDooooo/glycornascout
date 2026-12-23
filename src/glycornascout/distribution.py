"""Distribution-level integrity checks for packaged native runtime files."""

from __future__ import annotations

import hashlib
import json
import platform
import re
import struct
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any

_PACKAGE_ROOT = "glycornascout"
_RUNTIME_ROOT = f"{_PACKAGE_ROOT}/resources/native-runtime"
_REQUIRED_RESOURCES = (
    f"{_PACKAGE_ROOT}/py.typed",
    f"{_PACKAGE_ROOT}/resources/adapter-contract.json",
    f"{_PACKAGE_ROOT}/resources/source-lock.json",
    f"{_PACKAGE_ROOT}/resources/result-contract.json",
    f"{_PACKAGE_ROOT}/resources/native-tools/manifest.json",
    f"{_PACKAGE_ROOT}/resources/workflow-contract.json",
    f"{_PACKAGE_ROOT}/resources/web-contract-snapshot.json",
    f"{_PACKAGE_ROOT}/resources/examples/wga-pmn-real-subset/README.md",
    (
        f"{_PACKAGE_ROOT}/resources/examples/wga-pmn-real-subset/"
        "analysis/result/candidate-annotations.json"
    ),
    f"{_PACKAGE_ROOT}/resources/examples/wga-pmn-real-subset/analysis/result/candidates.tsv",
    f"{_PACKAGE_ROOT}/resources/examples/wga-pmn-real-subset/analysis/result/evidence.tsv",
)


class DistributionError(ValueError):
    """Raised when a built wheel cannot reproduce the packaged runtime contract."""


class UnsupportedPlatformError(DistributionError):
    """Raised before execution when the host cannot run bundled native tools."""


SUPPORTED_SYSTEM = "linux"
SUPPORTED_MACHINE = "x86_64"
MINIMUM_GLIBC = (2, 39)


def _glibc_version() -> tuple[int, ...]:
    name, value = platform.libc_ver()
    if name.casefold() == "glibc":
        return tuple(int(part) for part in re.findall(r"\d+", value))
    return ()


def ensure_supported_platform(
    *,
    system: str | None = None,
    machine: str | None = None,
    glibc: tuple[int, ...] | None = None,
) -> None:
    """Reject hosts that the packaged native-tool distribution cannot execute."""
    current_system = (system or sys.platform).casefold()
    current_machine = (machine or platform.machine()).casefold()
    current_glibc = glibc if glibc is not None else _glibc_version()
    if current_system != SUPPORTED_SYSTEM or current_machine not in {"x86_64", "amd64"}:
        raise UnsupportedPlatformError(
            "GlycoRNAScout native execution currently supports Linux x86-64 only"
        )
    if current_glibc[:2] < MINIMUM_GLIBC:
        found = ".".join(str(part) for part in current_glibc) or "unknown"
        raise UnsupportedPlatformError(
            f"GlycoRNAScout requires glibc {MINIMUM_GLIBC[0]}.{MINIMUM_GLIBC[1]} "
            f"or newer; found {found}"
        )


@dataclass(frozen=True)
class DistributionVerification:
    """Summary of one verified wheel."""

    wheel: Path
    runtime_files: int
    manifest_sha256: str
    native_environments: int
    wheel_tag: str
    root_is_purelib: bool
    elf_files: int
    max_glibc: str


def _safe_runtime_relative(value: str) -> PurePosixPath:
    path = PurePosixPath(value)
    if (
        not value
        or path.is_absolute()
        or "\\" in value
        or any(part in {"", ".", ".."} for part in path.parts)
    ):
        raise DistributionError(f"Unsafe bundled runtime path in manifest: {value!r}")
    return path


def _is_bytecode_runtime_path(value: str) -> bool:
    """Return whether a runtime inventory path is interpreter cache output."""
    path = PurePosixPath(value)
    return "__pycache__" in path.parts or path.suffix.casefold() in {".pyc", ".pyo"}


def _manifest_files(payload: object) -> dict[str, str]:
    if not isinstance(payload, dict):
        raise DistributionError("Bundled runtime manifest must contain a JSON object")
    raw_files = payload.get("files")
    if not isinstance(raw_files, dict) or not raw_files:
        raise DistributionError("Bundled runtime manifest has no file inventory")
    files: dict[str, str] = {}
    for relative, checksum in raw_files.items():
        if not isinstance(relative, str) or not isinstance(checksum, str):
            raise DistributionError("Bundled runtime manifest inventory is malformed")
        _safe_runtime_relative(relative)
        if _is_bytecode_runtime_path(relative):
            raise DistributionError(
                f"Bundled runtime manifest must not contain bytecode: {relative}"
            )
        if len(checksum) != 64 or any(
            character not in "0123456789abcdef" for character in checksum
        ):
            raise DistributionError(f"Bundled runtime checksum is invalid: {relative}")
        files[relative] = checksum
    return files


def _member_bytes(archive: zipfile.ZipFile, members: list[str], name: str) -> bytes:
    matches = [member for member in members if member == name]
    if not matches:
        raise DistributionError(f"Wheel is missing a required file: {name}")
    if len(matches) != 1:
        raise DistributionError(f"Wheel contains duplicate entries for: {name}")
    try:
        return archive.read(name)
    except (KeyError, OSError, RuntimeError, zipfile.BadZipFile) as error:
        raise DistributionError(f"Cannot read wheel member {name}: {error}") from None


def _verify_native_tool_manifest(
    archive: zipfile.ZipFile,
    members: list[str],
) -> int:
    manifest_name = f"{_PACKAGE_ROOT}/resources/native-tools/manifest.json"
    data = _member_bytes(archive, members, manifest_name)
    try:
        payload: Any = json.loads(data)
    except (UnicodeError, json.JSONDecodeError) as error:
        raise DistributionError(f"Native-tool manifest is invalid JSON: {error}") from None
    if not isinstance(payload, dict) or payload.get("schema_version") != 2:
        raise DistributionError("Native-tool manifest schema_version must be 2")
    environments = payload.get("environments")
    package_tools = payload.get("package_tools")
    external_tools = payload.get("external_tools")
    if not isinstance(environments, dict) or not environments:
        raise DistributionError("Native-tool manifest has no environment inventory")
    if not isinstance(package_tools, dict) or not package_tools:
        raise DistributionError("Native-tool manifest has no packaged-tool inventory")
    if not isinstance(external_tools, dict) or not external_tools:
        raise DistributionError("Native-tool manifest has no external-tool inventory")
    for name, raw_record in environments.items():
        if not isinstance(name, str) or not isinstance(raw_record, dict):
            raise DistributionError("Native-tool environment inventory is malformed")
        recipe = raw_record.get("recipe")
        if not isinstance(recipe, str):
            raise DistributionError(f"Native-tool environment recipe is invalid: {name}")
        recipe_path = _safe_runtime_relative(recipe)
        _member_bytes(
            archive,
            members,
            f"{_PACKAGE_ROOT}/resources/bootstrap/{recipe_path.as_posix()}",
        )
    primary_lock = f"{_PACKAGE_ROOT}/resources/bootstrap/environment-linux-64.lock"
    try:
        lock_text = _member_bytes(archive, members, primary_lock).decode("utf-8")
    except UnicodeError as error:
        raise DistributionError(f"Bootstrap lock is not UTF-8: {error}") from None
    lock_lines = [line.strip() for line in lock_text.splitlines() if line.strip()]
    if "@EXPLICIT" not in lock_lines:
        raise DistributionError("Bootstrap lock must declare @EXPLICIT")
    if "# platform: linux-64" not in lock_lines:
        raise DistributionError("Bootstrap lock must target linux-64")
    for name, raw_record in external_tools.items():
        if not isinstance(name, str) or not isinstance(raw_record, dict):
            raise DistributionError("Native-tool executable inventory is malformed")
        environment = raw_record.get("environment")
        if not isinstance(environment, str) or environment not in environments:
            raise DistributionError(f"Native-tool executable has an unknown environment: {name}")
    for name, raw_record in package_tools.items():
        if not isinstance(name, str) or not isinstance(raw_record, dict):
            raise DistributionError("Native-tool packaged inventory is malformed")
        if raw_record.get("mode") != "package":
            raise DistributionError(f"Packaged native tool mode is invalid: {name}")
        executable = raw_record.get("executable")
        if not isinstance(executable, str) or not executable:
            raise DistributionError(f"Packaged native tool executable is invalid: {name}")
        resource = raw_record.get("resource")
        checksum = raw_record.get("sha256")
        if not isinstance(resource, str):
            raise DistributionError(f"Packaged native tool resource is invalid: {name}")
        if not isinstance(checksum, str) or re.fullmatch(r"[0-9a-f]{64}", checksum) is None:
            raise DistributionError(f"Packaged native tool checksum is invalid: {name}")
        resource_path = _safe_runtime_relative(resource)
        member = f"{_PACKAGE_ROOT}/resources/{resource_path.as_posix()}"
        payload_bytes = _member_bytes(archive, members, member)
        if hashlib.sha256(payload_bytes).hexdigest() != checksum:
            raise DistributionError(f"Packaged native tool checksum differs: {resource}")
        runtime_path = raw_record.get("runtime_path")
        if runtime_path is not None:
            if not isinstance(runtime_path, str):
                raise DistributionError(f"Packaged native tool runtime path is invalid: {name}")
            _safe_runtime_relative(runtime_path)
    return len(environments)


def _verify_platform_wheel(
    archive: zipfile.ZipFile,
    members: list[str],
    path: Path,
) -> tuple[str, bool]:
    expected_tag = "py3-none-manylinux_2_39_x86_64"
    if not path.name.endswith(f"-{expected_tag}.whl"):
        raise DistributionError(
            f"Wheel filename must end with -{expected_tag}.whl, found {path.name}"
        )
    metadata_members = [member for member in members if member.endswith(".dist-info/WHEEL")]
    if len(metadata_members) != 1:
        raise DistributionError("Wheel must contain exactly one .dist-info/WHEEL file")
    try:
        lines = archive.read(metadata_members[0]).decode("utf-8").splitlines()
    except (KeyError, OSError, UnicodeError, RuntimeError) as error:
        raise DistributionError(f"Cannot read wheel metadata: {error}") from None
    fields: dict[str, list[str]] = {}
    for line in lines:
        key, separator, value = line.partition(":")
        if separator:
            fields.setdefault(key.strip(), []).append(value.strip())
    if fields.get("Root-Is-Purelib") != ["false"]:
        raise DistributionError("Platform wheel must declare Root-Is-Purelib: false")
    if fields.get("Tag") != [expected_tag]:
        raise DistributionError(
            f"Wheel metadata must declare exactly one platform tag: {expected_tag}"
        )
    return expected_tag, False


def _verify_linux_elf_members(
    archive: zipfile.ZipFile,
    members: list[str],
) -> tuple[int, str]:
    """Verify bundled ELF binaries match the wheel's x86-64/glibc contract."""
    elf_files = 0
    maximum = (0, 0)
    for member in members:
        try:
            with archive.open(member) as stream:
                magic = stream.read(4)
                if magic != b"\x7fELF":
                    continue
                payload = magic + stream.read()
        except (KeyError, OSError, RuntimeError, zipfile.BadZipFile) as error:
            raise DistributionError(f"Cannot inspect wheel member {member}: {error}") from None
        elf_files += 1
        if len(payload) < 20 or payload[4] != 2 or payload[5] != 1:
            raise DistributionError(f"Bundled ELF must be little-endian 64-bit: {member}")
        machine = struct.unpack_from("<H", payload, 18)[0]
        if machine != 62:
            raise DistributionError(f"Bundled ELF is not x86-64: {member}")
        versions = [
            (int(major), int(minor)) for major, minor in re.findall(rb"GLIBC_(\d+)\.(\d+)", payload)
        ]
        if not versions:
            raise DistributionError(f"Bundled ELF has no GLIBC symbol version: {member}")
        member_maximum = max(versions)
        if member_maximum > MINIMUM_GLIBC:
            found = ".".join(str(part) for part in member_maximum)
            raise DistributionError(
                f"Bundled ELF {member} requires GLIBC {found}, newer than "
                f"{MINIMUM_GLIBC[0]}.{MINIMUM_GLIBC[1]}"
            )
        maximum = max(maximum, member_maximum)
    if not elf_files:
        raise DistributionError("Platform wheel contains no native ELF executable")
    return elf_files, ".".join(str(part) for part in maximum)


def verify_wheel_runtime(wheel: str | Path) -> DistributionVerification:
    """Verify every bundled-runtime manifest entry is present byte-for-byte in a wheel."""
    path = Path(wheel).expanduser().resolve()
    if not path.is_file():
        raise DistributionError(f"Wheel does not exist: {path}")
    try:
        with zipfile.ZipFile(path) as archive:
            members = archive.namelist()
            wheel_tag, root_is_purelib = _verify_platform_wheel(archive, members, path)
            runtime_prefix = f"{_RUNTIME_ROOT}/"
            bytecode_members = [
                member
                for member in members
                if member.startswith(runtime_prefix)
                and _is_bytecode_runtime_path(member.removeprefix(runtime_prefix))
            ]
            if bytecode_members:
                raise DistributionError(
                    "Wheel contains interpreter bytecode under native-runtime: "
                    + bytecode_members[0]
                )
            elf_files, max_glibc = _verify_linux_elf_members(archive, members)
            manifest_name = f"{_RUNTIME_ROOT}/manifest.json"
            manifest_bytes = _member_bytes(archive, members, manifest_name)
            try:
                manifest_payload: Any = json.loads(manifest_bytes)
            except (UnicodeError, json.JSONDecodeError) as error:
                raise DistributionError(
                    f"Bundled runtime manifest is invalid JSON: {error}"
                ) from None
            expected = _manifest_files(manifest_payload)
            for required in _REQUIRED_RESOURCES:
                _member_bytes(archive, members, required)
            native_environments = _verify_native_tool_manifest(archive, members)
            for relative, checksum in expected.items():
                member = f"{_RUNTIME_ROOT}/{relative}"
                data = _member_bytes(archive, members, member)
                actual = hashlib.sha256(data).hexdigest()
                if actual != checksum:
                    raise DistributionError(
                        f"Bundled runtime file differs from its manifest: {relative}"
                    )
    except (OSError, zipfile.BadZipFile) as error:
        raise DistributionError(f"Cannot inspect wheel {path}: {error}") from None
    return DistributionVerification(
        wheel=path,
        runtime_files=len(expected),
        manifest_sha256=hashlib.sha256(manifest_bytes).hexdigest(),
        native_environments=native_environments,
        wheel_tag=wheel_tag,
        root_is_purelib=root_is_purelib,
        elf_files=elf_files,
        max_glibc=max_glibc,
    )
