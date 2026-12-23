"""Typed YAML configuration for analysis and reference auto-build."""

from __future__ import annotations

import json
import re
import stat
import zipfile
from collections.abc import Mapping
from pathlib import Path, PurePosixPath
from typing import Literal, TypeAlias

import yaml
from pydantic import (
    AliasChoices,
    BaseModel,
    ConfigDict,
    Field,
    ValidationError,
    field_validator,
    model_validator,
)
from pydantic import (
    Field as PydanticField,
)

from glycornascout.autobuild import normalize_name, resolve_species
from glycornascout.catalog import GENERAL_PIPELINE, get_workflow
from glycornascout.contract import validate_scoops_groups, workflow_contract
from glycornascout.errors import ConfigurationError
from glycornascout.general_config import (
    GeneralPreprocessingConfig,
    infer_read_layout,
    validate_general_config,
)
from glycornascout.general_runtime import (
    CURRENT_EXECUTION_VERSION,
    GENERAL_SPECIES,
    validate_execution_version,
)
from glycornascout.motif_library import MOTIF_SPECIES
from glycornascout.paths import lexical_paths_overlap, normalize_lexical_path

_SAFE_ID = re.compile(r"[A-Za-z0-9._-]{1,100}\Z")
_SAFE_ASSEMBLY = re.compile(r"[A-Za-z0-9._ -]{1,120}\Z")
DEFAULT_MOTIF_METHODS: tuple[Literal["ame", "fimo", "streme"], ...] = (
    "ame",
    "fimo",
    "streme",
)
DEFAULT_MOTIF_FLANK = 25
MIN_MOTIF_FLANK = 13
MAX_MOTIF_FLANK = 100
DEFAULT_MOTIF_MAX_PER_LABEL = 10_000
MAX_REFERENCE_MANIFEST_BYTES = 65_536
CUSTOM_REFERENCE_GUIDANCE = (
    "Custom references require exactly one of `bundle`/`zip` (an existing readable "
    "reference or source ZIP) or `root` (an existing ready directory containing "
    "web-reference.json and no symlinks)."
)


def _reference_root_error(message: str, path: Path) -> ValueError:
    return ValueError(f"{message}: {path}. {CUSTOM_REFERENCE_GUIDANCE}")


_POLLUTED_REFERENCE_DIRECTORIES = frozenset({"built", "__pycache__", ".cache", "tmp"})
_POLLUTED_REFERENCE_FILES = frozenset(
    {
        "auto-build.lock.yml",
        "reference-build.json",
        "source-download.json",
        "validated-reference.json",
        "web-assets.json",
    }
)
_POLLUTED_REFERENCE_SUFFIXES = (
    ".bt2",
    ".bt2l",
    ".bwt",
    ".ebwt",
    ".fai",
    ".ht2",
    ".ht2l",
    ".idx",
    ".lock",
    ".mmi",
    ".part",
    ".part.json",
    ".sa",
    ".sai",
    ".tmp",
)


def _reference_payload_inventory(payload: Mapping[str, object]) -> set[str] | None:
    """Return the exact manifest-declared source inventory when it is explicit."""
    rows = payload.get("files")
    if not isinstance(rows, list) or not rows:
        return None
    prefix = payload.get("reference_root")
    prefix_path = ""
    if isinstance(prefix, str) and prefix not in {"", "."}:
        normalized_prefix = prefix.replace("\\", "/").rstrip("/")
        if not _safe_archive_member(normalized_prefix):
            return None
        prefix_path = normalized_prefix
    expected = {"web-reference.json"}
    declared = 0
    for row in rows:
        if not isinstance(row, Mapping):
            continue
        value = row.get("path")
        if not isinstance(value, str) or not value:
            continue
        normalized = value.replace("\\", "/")
        while normalized.startswith("./"):
            normalized = normalized[2:]
        combined = f"{prefix_path}/{normalized}" if prefix_path else normalized
        combined = combined.rstrip("/")
        if not _safe_archive_member(combined):
            continue
        expected.add(combined)
        declared += 1
    return expected if declared else None


def _reference_artifact_error(name: str, *, label: str, source: Path) -> ValueError | None:
    normalized = name.replace("\\", "/").rstrip("/")
    path = PurePosixPath(normalized)
    lowered = normalized.casefold()
    if any(part.casefold() in _POLLUTED_REFERENCE_DIRECTORIES for part in path.parts):
        return ValueError(
            f"Custom reference {label} contains a build or intermediate directory "
            f"{normalized!r}: {source}. Pass a source-only root or the generated "
            "public-reference.zip instead."
        )
    if path.name.casefold() in _POLLUTED_REFERENCE_FILES or lowered.endswith(
        _POLLUTED_REFERENCE_SUFFIXES
    ):
        return ValueError(
            f"Custom reference {label} contains a build or intermediate artifact "
            f"{normalized!r}: {source}. Pass a source-only root or the generated "
            "public-reference.zip instead."
        )
    return None


def _normalize_species_label(value: str) -> str:
    """Resolve one safe species name without accepting an assembly alias."""
    label = value.strip()
    if not re.fullmatch(r"[A-Za-z0-9._ -]{1,100}", label) or label in {".", ".."}:
        raise ValueError("species must be a safe identifier or scientific name")
    resolved = resolve_species(label)
    if resolved.core:
        accepted = {
            normalize_name(resolved.canonical),
            normalize_name(resolved.scientific_name),
        }
        if normalize_name(label) not in accepted:
            raise ValueError(
                "use the species name and specify any assembly under reference.assembly"
            )
        return resolved.canonical
    return label if _SAFE_ID.fullmatch(label) else resolved.canonical


def public_species(value: str) -> str:
    """Return the public species contract value, collapsing non-core species to custom."""
    resolved = resolve_species(value)
    return resolved.canonical if resolved.core else "custom"


def validate_custom_reference_root(path: Path) -> None:
    """Validate a ready reference directory without modifying or unpacking it."""
    source = path.expanduser()
    if source.is_symlink() or not source.is_dir():
        raise _reference_root_error(
            "Custom reference root must be an existing directory and not a symlink",
            source,
        )
    manifest = source / "web-reference.json"
    if manifest.is_symlink() or not manifest.is_file():
        raise _reference_root_error(
            "Custom reference root must contain a regular web-reference.json file",
            source,
        )
    try:
        if manifest.stat().st_size > MAX_REFERENCE_MANIFEST_BYTES:
            raise ValueError(
                f"Custom reference web-reference.json exceeds "
                f"{MAX_REFERENCE_MANIFEST_BYTES} bytes: {manifest}"
            )
        payload = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise _reference_root_error(
            f"Custom reference web-reference.json cannot be read ({error})",
            manifest,
        ) from error
    if not isinstance(payload, dict):
        raise _reference_root_error(
            "Custom reference web-reference.json must contain a JSON object",
            manifest,
        )
    expected = _reference_payload_inventory(payload)
    payload_files = 0
    try:
        for candidate in source.rglob("*"):
            relative = candidate.relative_to(source)
            if candidate.is_symlink():
                raise _reference_root_error(
                    f"Custom reference root contains a symlink ({relative})",
                    source,
                )
            artifact_error = _reference_artifact_error(
                relative.as_posix(), label="root", source=source
            )
            if artifact_error is not None:
                raise artifact_error
            if expected is not None and candidate.is_file() and relative.as_posix() not in expected:
                raise _reference_root_error(
                    f"Custom reference root contains undeclared file ({relative})",
                    source,
                )
            if candidate.is_dir():
                continue
            if not candidate.is_file():
                raise _reference_root_error(
                    f"Custom reference root contains a non-regular entry ({relative})",
                    source,
                )
            if candidate != manifest:
                payload_files += 1
    except OSError as error:
        raise _reference_root_error(
            f"Custom reference root cannot be traversed ({error})",
            source,
        ) from error
    if expected is not None:
        missing = sorted(
            expected
            - {
                candidate.relative_to(source).as_posix()
                for candidate in source.rglob("*")
                if candidate.is_file()
            }
        )
        if missing:
            raise _reference_root_error(
                f"Custom reference root omits manifest-declared files ({', '.join(missing)})",
                source,
            )
    if payload_files == 0:
        raise _reference_root_error(
            "Custom reference root must contain at least one payload file besides "
            "web-reference.json",
            source,
        )


def _safe_archive_member(name: str) -> bool:
    normalized = name.replace("\\", "/")
    if not normalized or normalized.startswith("/"):
        return False
    path = PurePosixPath(normalized)
    if path.is_absolute():
        return False
    if path.parts and re.fullmatch(r"[A-Za-z]:", path.parts[0]):
        return False
    return all(part not in {"", ".", ".."} for part in path.parts)


def _validate_reference_archive(path: Path) -> None:
    """Validate archive readability and extraction safety without writing files."""
    source = path.expanduser()
    if source.is_symlink() or not source.is_file():
        raise ValueError(
            f"Custom reference ZIP must be an existing regular file: {source}. "
            f"{CUSTOM_REFERENCE_GUIDANCE}"
        )
    try:
        with zipfile.ZipFile(source) as archive:
            infos = archive.infolist()
            if not infos:
                raise ValueError(f"Custom reference ZIP is empty: {source}")
            names: set[str] = set()
            payload_files = 0
            manifest_payload: dict[str, object] | None = None
            for info in infos:
                name = info.filename
                normalized = name.replace("\\", "/")
                if not _safe_archive_member(name):
                    raise ValueError(
                        f"Custom reference ZIP contains an unsafe member {name!r}: {source}"
                    )
                canonical = normalized.rstrip("/")
                if canonical in names:
                    raise ValueError(
                        f"Custom reference ZIP contains a duplicate member {name!r}: {source}"
                    )
                names.add(canonical)
                artifact_error = _reference_artifact_error(canonical, label="ZIP", source=source)
                if artifact_error is not None:
                    raise artifact_error
                if info.flag_bits & 0x1:
                    raise ValueError(
                        f"Custom reference ZIP contains an encrypted member {name!r}: {source}"
                    )
                mode = (info.external_attr >> 16) & 0xFFFF
                if stat.S_ISLNK(mode):
                    raise ValueError(
                        f"Custom reference ZIP contains a symlink member {name!r}: {source}"
                    )
                if not info.is_dir():
                    payload_files += 1
            if payload_files == 0:
                raise ValueError(f"Custom reference ZIP contains no files: {source}")
            manifest = next(
                (
                    info
                    for info in infos
                    if info.filename.replace("\\", "/") == "web-reference.json"
                ),
                None,
            )
            if manifest is not None:
                if manifest.file_size > MAX_REFERENCE_MANIFEST_BYTES:
                    raise ValueError(
                        f"Custom reference web-reference.json exceeds "
                        f"{MAX_REFERENCE_MANIFEST_BYTES} bytes: {source}"
                    )
                try:
                    payload = json.loads(archive.read(manifest).decode("utf-8"))
                except (UnicodeError, json.JSONDecodeError) as error:
                    raise ValueError(
                        f"Custom reference web-reference.json cannot be parsed: {source}"
                    ) from error
                if not isinstance(payload, dict):
                    raise ValueError(
                        f"Custom reference web-reference.json must contain a JSON object: {source}"
                    )
                manifest_payload = payload
            expected = (
                _reference_payload_inventory(manifest_payload)
                if manifest_payload is not None
                else None
            )
            if expected is not None:
                actual = {name.rstrip("/") for name in names if not name.endswith("/")}
                extra = sorted(actual - expected)
                missing = sorted(expected - actual)
                if extra:
                    raise ValueError(
                        f"Custom reference ZIP contains undeclared member {extra[0]!r}: {source}"
                    )
                if missing:
                    raise ValueError(
                        "Custom reference ZIP omits manifest-declared member "
                        f"{missing[0]!r}: {source}"
                    )
    except (OSError, RuntimeError, zipfile.BadZipFile) as error:
        raise ValueError(
            f"Custom reference ZIP cannot be read: {source}. {CUSTOM_REFERENCE_GUIDANCE}"
        ) from error


class SampleConfig(BaseModel):
    """One sequencing library in a native workflow design."""

    model_config = ConfigDict(extra="forbid")

    sample_id: str
    condition: str | None = None
    group: str = Field(default="default", validation_alias=AliasChoices("group", "cohort"))
    replicate: str | None = None
    assay: str | None = None
    library_structure: Literal["linker", "illumina"] | None = None
    template_role: str | None = None
    fastq1: Path | list[Path]
    fastq2: Path | list[Path] | None = None
    metadata: dict[str, object] = Field(default_factory=dict)

    @property
    def cohort(self) -> str:
        """Return the Group under the legacy Python attribute name."""
        return self.group

    @field_validator(
        "sample_id",
        "condition",
        "group",
        "replicate",
        "template_role",
        "assay",
    )
    @classmethod
    def _safe_identifier(cls, value: str | None) -> str | None:
        if value is None:
            return None
        if not _SAFE_ID.fullmatch(value) or value in {".", ".."}:
            raise ValueError("must contain 1-100 letters, digits, periods, underscores or hyphens")
        return value

    @field_validator("metadata")
    @classmethod
    def _reject_unconsumed_metadata(cls, value: dict[str, object]) -> dict[str, object]:
        if value:
            raise ValueError(
                "sample metadata is not consumed by the native workflow design; "
                "remove it or use analysis_name, group, condition and replicate"
            )
        return value

    @field_validator("fastq1", "fastq2")
    @classmethod
    def _nonempty_files(cls, value: Path | list[Path] | None) -> Path | list[Path] | None:
        if isinstance(value, list) and not value:
            raise ValueError("provide at least one FASTQ file or omit the field")
        return value

    @model_validator(mode="after")
    def _check_mates(self) -> SampleConfig:
        if self.fastq2_files and len(self.fastq1_files) != len(self.fastq2_files):
            raise ValueError("R1 and R2 file counts must match for each library")
        if self.template_role is None:
            if self.assay is not None:
                raise ValueError(
                    "sample.assay requires template_role because the native design "
                    "only consumes assay through a selected template role"
                )
            if self.library_structure is not None:
                raise ValueError(
                    "sample.library_structure requires template_role because the native "
                    "design only consumes it through a selected template role"
                )
        return self

    @property
    def fastq1_files(self) -> list[Path]:
        """Return R1 files as a list."""
        return self.fastq1 if isinstance(self.fastq1, list) else [self.fastq1]

    @property
    def fastq2_files(self) -> list[Path]:
        """Return R2 files as a list."""
        if self.fastq2 is None:
            return []
        return self.fastq2 if isinstance(self.fastq2, list) else [self.fastq2]


class AutoBuildOptions(BaseModel):
    """Controls source resolution, download and native reference compilation."""

    model_config = ConfigDict(extra="forbid")

    output_dir: Path
    spec_file: Path | None = None
    allow_network: bool = True
    execute: bool = False
    overwrite: bool = False

    @model_validator(mode="after")
    def _check_paths(self) -> AutoBuildOptions:
        if self.spec_file is not None:
            spec = self.spec_file.expanduser()
            if spec.is_symlink() or not spec.is_file():
                raise ValueError(f"auto_build.spec_file must be an existing regular file: {spec}")
        output = self.output_dir.expanduser()
        if output.is_symlink() or (output.exists() and not output.is_dir()):
            raise ValueError(
                f"auto_build.output_dir must be a directory path and not a symlink: {output}"
            )
        return self


class MotifConfig(BaseModel):
    """Optional one-stop motif analysis after a site-level identification."""

    model_config = ConfigDict(extra="forbid")

    methods: list[Literal["ame", "fimo", "streme"]] = Field(
        default_factory=lambda: list(DEFAULT_MOTIF_METHODS)
    )
    cohort: str | None = None
    flank: int = Field(default=DEFAULT_MOTIF_FLANK, ge=MIN_MOTIF_FLANK, le=MAX_MOTIF_FLANK)
    max_per_label: int = Field(
        default=DEFAULT_MOTIF_MAX_PER_LABEL, ge=5, le=DEFAULT_MOTIF_MAX_PER_LABEL
    )
    reference_cache: Path | None = None
    resource_directory: Path | None = None

    @field_validator("methods")
    @classmethod
    def _unique_methods(
        cls,
        value: list[Literal["ame", "fimo", "streme"]],
    ) -> list[Literal["ame", "fimo", "streme"]]:
        if not value:
            raise ValueError("select at least one motif method")
        if len(value) != len(set(value)):
            raise ValueError("motif methods must be unique")
        return value

    @model_validator(mode="after")
    def _check_paths(self) -> MotifConfig:
        if self.reference_cache is not None:
            cache = self.reference_cache.expanduser()
            if cache.is_symlink() or not cache.is_file():
                raise ValueError(f"motif.reference_cache must be an existing file: {cache}")
        if self.resource_directory is not None:
            resources = self.resource_directory.expanduser()
            if resources.is_symlink() or not resources.is_dir():
                raise ValueError(
                    f"motif.resource_directory must be an existing directory: {resources}"
                )
        return self


class ReferenceConfig(BaseModel):
    """Reference source selected for one analysis."""

    model_config = ConfigDict(extra="forbid")

    mode: Literal["prepared", "custom", "auto-build"]
    bundle: Path | None = Field(
        default=None,
        validation_alias=AliasChoices("bundle", "zip"),
    )
    root: Path | None = None
    assembly: str | None = None
    auto_build: AutoBuildOptions | None = None

    @model_validator(mode="before")
    @classmethod
    def _one_archive_spelling(cls, value: object) -> object:
        if isinstance(value, Mapping) and "bundle" in value and "zip" in value:
            raise ValueError("provide only one of bundle or zip")
        return value

    @field_validator("assembly")
    @classmethod
    def _safe_assembly(cls, value: str | None) -> str | None:
        if value is None:
            return None
        label = value.strip()
        if not _SAFE_ASSEMBLY.fullmatch(label) or label in {".", ".."}:
            raise ValueError(
                "assembly must contain 1-120 letters, digits, periods, spaces, underscores "
                "or hyphens"
            )
        return label

    @model_validator(mode="after")
    def _required_fields(self) -> ReferenceConfig:
        if self.mode == "custom" and (self.bundle is None) == (self.root is None):
            raise ValueError(
                "custom references require exactly one of bundle or root "
                "(zip is an alias for bundle)"
            )
        if self.mode == "auto-build" and self.auto_build is None:
            raise ValueError("auto-build references require an auto_build section")
        if self.mode != "custom" and (self.bundle is not None or self.root is not None):
            raise ValueError("bundle and root are only used with custom references")
        if self.mode != "auto-build" and self.auto_build is not None:
            raise ValueError("auto_build is only used with auto-build references")
        validate_custom_reference_source(self)
        return self


def validate_custom_reference_source(reference: ReferenceConfig) -> None:
    """Apply the same custom-reference contract in planning and execution."""
    if reference.mode != "custom":
        return
    if (reference.bundle is None) == (reference.root is None):
        raise ValueError(
            "custom references require exactly one of bundle or root (zip is an alias for bundle)"
        )
    if reference.bundle is not None:
        _validate_reference_archive(reference.bundle)
    if reference.root is not None:
        validate_custom_reference_root(reference.root)


class RuntimeConfig(BaseModel):
    """Explicit native runtime paths, when environment discovery is not sufficient."""

    model_config = ConfigDict(extra="forbid")

    project_root: Path | None = None
    pipeline_root: Path | None = None
    unified_root: Path | None = None
    registry_directory: Path | None = None
    python_executable: Path | None = None


class AnalysisConfig(BaseModel):
    """Complete input schema for ``glycornascout identify`` and the Python API."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[1] = 1
    workflow: str
    mode: Literal["site", "rna"] | None = None
    species: str
    analysis_name: str = Field(default="", max_length=120)
    reference: ReferenceConfig
    samples: list[SampleConfig]
    parameters: dict[str, float | int | str] = Field(default_factory=dict)
    quantification_mode: Literal["enrichment_comparison", "abundance_detection"] | None = (
        PydanticField(
            default=None,
            exclude_if=lambda value: value is None,
        )
    )
    read_layout: Literal["single_end", "paired_end"] | None = PydanticField(
        default=None,
        exclude_if=lambda value: value is None,
    )
    execution_version: str | None = PydanticField(
        default=None,
        exclude_if=lambda value: value is None,
    )
    preprocessing_preset: Literal["none", "rpal-compatible", "custom"] | None = PydanticField(
        default=None,
        exclude_if=lambda value: value is None,
    )
    preprocessing: GeneralPreprocessingConfig | None = PydanticField(
        default=None,
        exclude_if=lambda value: value is None,
    )
    target_rna_types: list[str] | None = Field(default=None, min_length=1)
    motif: MotifConfig | None = None
    output_dir: Path
    threads: int = Field(default=32, ge=1, le=128)
    runtime: RuntimeConfig | None = None
    keep_intermediates: bool = False
    generate_report: bool = True
    validate_fastq: bool = True
    execute: bool = True

    @field_validator("species")
    @classmethod
    def _safe_species(cls, value: str) -> str:
        return _normalize_species_label(value)

    @property
    def workflow_id(self) -> str:
        """Stable public workflow identifier."""
        return get_workflow(self.workflow).public_id

    @model_validator(mode="after")
    def _workflow_contract(self) -> AnalysisConfig:
        workflow = get_workflow(self.workflow)
        self.workflow = workflow.public_id
        if self.mode is not None and self.mode != workflow.route:
            raise ValueError(f"{workflow.name} uses route {workflow.route!r}, not {self.mode!r}")
        self.mode = workflow.route
        self.output_dir = normalize_lexical_path(self.output_dir)
        if self.reference.root is not None:
            self.reference.root = normalize_lexical_path(self.reference.root)
        if self.reference.bundle is not None:
            self.reference.bundle = normalize_lexical_path(self.reference.bundle)
        if self.reference.auto_build is not None:
            self.reference.auto_build.output_dir = normalize_lexical_path(
                self.reference.auto_build.output_dir
            )
            if self.reference.auto_build.spec_file is not None:
                self.reference.auto_build.spec_file = normalize_lexical_path(
                    self.reference.auto_build.spec_file
                )
        if not self.samples:
            raise ValueError("at least one sample library is required")
        seen: set[str] = set()
        for sample in self.samples:
            folded = sample.sample_id.casefold()
            if folded in seen:
                raise ValueError(f"duplicate sample_id: {sample.sample_id}")
            seen.add(folded)
        if self.reference.root is not None and lexical_paths_overlap(
            self.reference.root, self.output_dir
        ):
            raise ValueError(
                "output_dir must be outside custom reference root so task files "
                "cannot be archived into the reference bundle"
            )

        if workflow.public_id == GENERAL_PIPELINE:
            if self.quantification_mode is None:
                self.quantification_mode = "enrichment_comparison"
            if self.execution_version is None:
                self.execution_version = CURRENT_EXECUTION_VERSION
            if self.preprocessing_preset is None:
                self.preprocessing_preset = "none"
            if any(
                sample.template_role is not None
                or sample.assay is not None
                or sample.library_structure is not None
                for sample in self.samples
            ):
                raise ValueError(
                    "General Pipeline samples do not accept native template_role, assay "
                    "or library_structure"
                )
            if any(sample.condition is None for sample in self.samples):
                raise ValueError("General Pipeline requires an input or enriched condition")
            self.execution_version = validate_execution_version(self.execution_version)
            inferred_layout = infer_read_layout(self.samples)
            if self.read_layout is not None and self.read_layout != inferred_layout:
                raise ValueError(
                    f"read_layout is {self.read_layout!r} but supplied FASTQ files use "
                    f"{inferred_layout!r}"
                )
            self.read_layout = inferred_layout
            preprocessing_payload = (
                self.preprocessing.payload() if self.preprocessing is not None else None
            )
            resolved_parameters, _, preprocessing = validate_general_config(
                species=self.species,
                mode=self.quantification_mode,
                layout=self.read_layout,
                parameters=self.parameters,
                samples=self.samples,
                preprocessing_value=preprocessing_payload,
                preprocessing_preset=self.preprocessing_preset,
                target_rna_types=self.target_rna_types,
            )
            self.parameters = resolved_parameters
            self.preprocessing = GeneralPreprocessingConfig.model_validate(preprocessing)
            if self.reference.mode == "prepared" and self.species not in GENERAL_SPECIES:
                raise ValueError(
                    "prepared General references are limited to the seven registered species"
                )
        else:
            if any(
                value is not None
                for value in (
                    self.quantification_mode,
                    self.read_layout,
                    self.execution_version,
                    self.preprocessing_preset,
                    self.preprocessing,
                )
            ):
                raise ValueError(
                    "General Pipeline options only apply to the General Pipeline workflow"
                )
            contract = workflow_contract(workflow.id)
            if self.reference.mode == "prepared" and self.species not in contract.species:
                raise ValueError(
                    "prepared references are limited to the seven registered species; "
                    "select custom or auto-build"
                )
            if self.target_rna_types is not None:
                if self.species not in contract.species:
                    raise ValueError("target_rna_types requires a registered species")
                if any(not value.strip() for value in self.target_rna_types) or len(
                    set(self.target_rna_types)
                ) != len(self.target_rna_types):
                    raise ValueError("target_rna_types must contain distinct, nonempty RNA types")
            for sample in self.samples:
                if sample.condition is None and workflow.id not in {
                    "AMOUR",
                    "SPCgRNA-N-glycoRNA",
                    "TnORNA-Tn-type-O-glycoRNA",
                }:
                    raise ValueError(f"{sample.sample_id}: condition is required")
            contract.check_sample_roles(self.samples)
            if workflow.public_id == "SCOOPS-seq":
                validate_scoops_groups(self.samples)
            self.parameters = contract.effective_parameters(self.parameters)

        if self.motif is not None and workflow.route != "site":
            raise ValueError("one-stop motif analysis requires a site-level workflow")
        if (
            self.execute
            and self.reference.mode == "auto-build"
            and self.reference.auto_build is not None
            and not self.reference.auto_build.execute
        ):
            raise ValueError(
                "execute: true with reference.auto_build.execute: false is ambiguous. "
                "Set execute: false for a pure plan or enable both execution switches"
            )
        return self


class ExportConfig(BaseModel):
    """Validated public-result export operation."""

    model_config = ConfigDict(extra="forbid")

    result: Path
    kind: Literal[
        "candidates",
        "evidence",
        "samples",
        "alignment",
        "annotations",
        "distribution",
        "reproduction",
        "native",
    ]
    output: Path
    plan_dir: Path | None = None
    execute: bool = True

    @model_validator(mode="after")
    def _check_paths(self) -> ExportConfig:
        result = self.result.expanduser()
        if result.is_symlink() or not result.is_dir():
            raise ValueError(f"export.result must be an existing result directory: {result}")
        output = self.output.expanduser()
        if output.is_symlink() or output.is_dir():
            raise ValueError(f"export.output must be a file path: {output}")
        plan_dir = (
            self.plan_dir.expanduser()
            if self.plan_dir is not None
            else output.parent / f"{output.name}.plan"
        )
        if plan_dir.is_symlink() or (plan_dir.exists() and not plan_dir.is_dir()):
            raise ValueError(f"export.plan_dir must be a directory path: {plan_dir}")
        self.result = result
        self.output = output
        self.plan_dir = plan_dir
        return self


class ToolConfig(BaseModel):
    """Validated downstream-tool operation shared by the CLI and Python API."""

    model_config = ConfigDict(extra="forbid")

    output_dir: Path
    plan_dir: Path | None = None
    mode: Literal["blast", "secondary-structure", "motif"]
    motif_mode: Literal["site", "rna"] | None = None
    execute: bool = True
    result_dir: Path | None = None
    site_result: Path | None = None
    rna_id: str | None = None
    rna_name: str | None = None
    interval: str | None = None
    sequence_scope: Literal["candidate", "reference"] = "candidate"
    query: str | Path | None = None
    target_fasta: str | Path | None = None
    sites: Path | None = None
    sequences: Path | None = None
    positive_fasta: Path | None = None
    control_fasta: Path | None = None
    motif_annotations: Path | None = None
    workflow: str | None = None
    species: str | None = None
    cohort: str | None = None
    flank: int = Field(default=DEFAULT_MOTIF_FLANK, ge=MIN_MOTIF_FLANK, le=MAX_MOTIF_FLANK)
    max_per_label: int = Field(
        default=DEFAULT_MOTIF_MAX_PER_LABEL,
        ge=5,
        le=DEFAULT_MOTIF_MAX_PER_LABEL,
    )
    reference_cache: Path | None = None
    methods: list[Literal["ame", "fimo", "streme"]] = Field(
        default_factory=lambda: list(DEFAULT_MOTIF_METHODS)
    )
    motif_resource_directory: Path | None = None
    blast_task: Literal["blastn-short", "blastn"] = "blastn-short"
    evalue: float = Field(default=10.0, ge=1e-20, le=100)

    @field_validator("methods")
    @classmethod
    def _unique_methods(
        cls,
        value: list[Literal["ame", "fimo", "streme"]],
    ) -> list[Literal["ame", "fimo", "streme"]]:
        if not value:
            raise ValueError("select at least one motif method")
        if len(value) != len(set(value)):
            raise ValueError("motif methods must be unique")
        return value

    @model_validator(mode="after")
    def _check_operation(self) -> ToolConfig:
        output = self.output_dir.expanduser()
        if output.is_symlink() or (output.exists() and not output.is_dir()):
            raise ValueError(f"tool.output_dir must be a directory path: {output}")
        plan_dir = self.plan_dir.expanduser() if self.plan_dir is not None else output / ".plan"
        if plan_dir.is_symlink() or (plan_dir.exists() and not plan_dir.is_dir()):
            raise ValueError(f"tool.plan_dir must be a directory path: {plan_dir}")
        _check_existing_directory(self.result_dir, "tool.result_dir")
        _check_existing_directory(self.site_result, "tool.site_result")
        _check_file_or_inline(self.query, "tool.query")
        _check_file_or_inline(self.target_fasta, "tool.target_fasta")
        _check_existing_file(self.sites, "tool.sites")
        _check_existing_file(self.sequences, "tool.sequences")
        if self.mode == "motif" and self.motif_mode == "rna":
            _check_existing_file(self.positive_fasta, "tool.positive_fasta")
            _check_existing_file(self.control_fasta, "tool.control_fasta")
            _check_existing_file(self.motif_annotations, "tool.motif_annotations")
        _check_existing_file(self.reference_cache, "tool.reference_cache")
        _check_existing_directory(
            self.motif_resource_directory,
            "tool.motif_resource_directory",
        )
        if self.mode == "motif":
            if self.motif_mode is None:
                self.motif_mode = "site"
            if self.result_dir is not None and self.site_result is not None:
                raise ValueError("choose either tool.result_dir or tool.site_result")
            uses_result = self.result_dir is not None or self.site_result is not None
            if self.motif_mode == "rna" and uses_result:
                raise ValueError(
                    "RNA-level motif accepts positive_fasta and control_fasta, "
                    "not result_dir or site_result"
                )
            forbidden: dict[str, object]
            if self.motif_mode == "site":
                if uses_result:
                    forbidden = {
                        "query": self.query,
                        "target_fasta": self.target_fasta,
                        "sites": self.sites,
                        "sequences": self.sequences,
                        "positive_fasta": self.positive_fasta,
                        "control_fasta": self.control_fasta,
                        "motif_annotations": self.motif_annotations,
                        "workflow": self.workflow,
                        "species": self.species,
                        "rna_id": self.rna_id,
                        "rna_name": self.rna_name,
                        "interval": self.interval,
                        "sequence_scope": (
                            self.sequence_scope if self.sequence_scope != "candidate" else None
                        ),
                    }
                else:
                    forbidden = {
                        "query": self.query,
                        "target_fasta": self.target_fasta,
                        "positive_fasta": self.positive_fasta,
                        "control_fasta": self.control_fasta,
                        "motif_annotations": self.motif_annotations,
                        "cohort": self.cohort,
                        "reference_cache": self.reference_cache,
                        "rna_id": self.rna_id,
                        "rna_name": self.rna_name,
                        "interval": self.interval,
                        "sequence_scope": (
                            self.sequence_scope if self.sequence_scope != "candidate" else None
                        ),
                        "flank": (self.flank if self.flank != DEFAULT_MOTIF_FLANK else None),
                        "max_per_label": (
                            self.max_per_label
                            if self.max_per_label != DEFAULT_MOTIF_MAX_PER_LABEL
                            else None
                        ),
                    }
                    if not all((self.workflow, self.species, self.sites, self.sequences)):
                        raise ValueError(
                            "site-level motif requires result_dir/site_result or "
                            "workflow, species, sites and sequences"
                        )
            else:
                forbidden = {
                    "result_dir": self.result_dir,
                    "site_result": self.site_result,
                    "query": self.query,
                    "target_fasta": self.target_fasta,
                    "workflow": self.workflow,
                    "sites": self.sites,
                    "sequences": self.sequences,
                    "cohort": self.cohort,
                    "reference_cache": self.reference_cache,
                    "rna_id": self.rna_id,
                    "rna_name": self.rna_name,
                    "interval": self.interval,
                    "sequence_scope": (
                        self.sequence_scope if self.sequence_scope != "candidate" else None
                    ),
                    "flank": (self.flank if self.flank != DEFAULT_MOTIF_FLANK else None),
                    "max_per_label": (
                        self.max_per_label
                        if self.max_per_label != DEFAULT_MOTIF_MAX_PER_LABEL
                        else None
                    ),
                }
                if not all((self.species, self.positive_fasta, self.control_fasta)):
                    raise ValueError(
                        "RNA-level motif requires species, positive_fasta and control_fasta"
                    )
            supplied = [name for name, value in forbidden.items() if value is not None]
            if supplied:
                raise ValueError(
                    "options do not apply to the selected motif input form: " + ", ".join(supplied)
                )
            if self.motif_mode == "site" and self.workflow is not None:
                workflow = get_workflow(self.workflow)
                if workflow.route != "site":
                    raise ValueError("site-level motif requires a site-level workflow")
                self.workflow = workflow.public_id
            if self.species is not None and self.species not in MOTIF_SPECIES:
                raise ValueError(
                    "motif species must be one of: " + ", ".join(sorted(MOTIF_SPECIES))
                )
        else:
            if self.motif_mode is not None or any(
                (
                    self.site_result,
                    self.sites,
                    self.sequences,
                    self.positive_fasta,
                    self.control_fasta,
                    self.motif_annotations,
                    self.workflow,
                    self.species,
                )
            ):
                raise ValueError("motif inputs do not apply to BLAST or secondary structure")
            if (
                self.methods != list(DEFAULT_MOTIF_METHODS)
                or self.motif_resource_directory is not None
            ):
                raise ValueError(
                    "motif methods and resources do not apply to BLAST or secondary structure"
                )
            if (
                self.flank != DEFAULT_MOTIF_FLANK
                or self.max_per_label != DEFAULT_MOTIF_MAX_PER_LABEL
                or self.reference_cache is not None
            ):
                raise ValueError(
                    "motif extraction options do not apply to BLAST or secondary structure"
                )
            if self.mode == "secondary-structure" and (
                self.blast_task != "blastn-short" or self.evalue != 10.0
            ):
                raise ValueError("BLAST options do not apply to secondary structure")
            if self.result_dir is not None:
                if self.target_fasta is not None:
                    raise ValueError("choose either result_dir or target_fasta")
                if not (self.rna_id or self.rna_name):
                    raise ValueError("result_dir requires rna_id or rna_name")
            elif self.target_fasta is None:
                raise ValueError("provide target_fasta or result_dir")
            if self.result_dir is None and (self.rna_id or self.rna_name):
                raise ValueError("rna_id and rna_name require result_dir")
            if self.query is None:
                raise ValueError("BLAST and secondary structure require query")
            if self.result_dir is None and self.interval is not None:
                raise ValueError("interval requires result_dir")
            if self.result_dir is None and self.sequence_scope != "candidate":
                raise ValueError("sequence_scope requires result_dir")
            if self.result_dir is None and self.cohort is not None:
                raise ValueError("cohort requires result_dir")
        self.output_dir = output
        self.plan_dir = plan_dir
        return self


class ReferenceBuildConfig(BaseModel):
    """Validated reference planning or materialization request."""

    model_config = ConfigDict(extra="forbid")

    workflow: str
    species: str
    output_dir: Path
    plan_dir: Path | None = None
    action: Literal["plan", "download", "build"] = "plan"
    execute: bool = False
    allow_network: bool = True
    spec_file: Path | None = None
    write_template: Path | None = None

    @field_validator("species")
    @classmethod
    def _safe_species(cls, value: str) -> str:
        return _normalize_species_label(value)

    @model_validator(mode="after")
    def _check_paths(self) -> ReferenceBuildConfig:
        self.workflow = get_workflow(self.workflow).public_id
        _check_existing_file(self.spec_file, "reference.spec_file")
        _check_output_file(self.write_template, "reference.write_template")
        output = self.output_dir.expanduser()
        if output.is_symlink() or (output.exists() and not output.is_dir()):
            raise ValueError(f"reference.output_dir must be a directory path: {output}")
        plan_dir = self.plan_dir.expanduser() if self.plan_dir is not None else output / "plan"
        if plan_dir.is_symlink() or (plan_dir.exists() and not plan_dir.is_dir()):
            raise ValueError(f"reference.plan_dir must be a directory path: {plan_dir}")
        if self.action != "plan" and not self.execute:
            raise ValueError("reference.execute must be true for download or build actions")
        self.output_dir = output
        self.plan_dir = plan_dir
        return self


IdentifyConfig: TypeAlias = AnalysisConfig


def _check_existing_file(path: Path | None, field: str) -> None:
    if path is None:
        return
    selected = path.expanduser()
    if selected.is_symlink() or not selected.is_file():
        raise ValueError(f"{field} must be an existing regular file: {selected}")


def _check_file_or_inline(value: str | Path | None, field: str) -> None:
    """Accept a regular input file or an explicit inline FASTA string."""
    if value is None:
        return
    if isinstance(value, str) and ("\n" in value or value.lstrip().startswith(">")):
        return
    selected = Path(value).expanduser()
    if selected.is_symlink() or not selected.is_file():
        raise ValueError(f"{field} must be an existing regular file or inline FASTA")


def _check_existing_directory(path: Path | None, field: str) -> None:
    if path is None:
        return
    selected = path.expanduser()
    if selected.is_symlink() or not selected.is_dir():
        raise ValueError(f"{field} must be an existing directory: {selected}")


def _check_output_file(path: Path | None, field: str) -> None:
    """Reject output paths that cannot represent a regular file."""
    if path is None:
        return
    selected = path.expanduser()
    if selected.is_symlink() or (selected.exists() and not selected.is_file()):
        raise ValueError(f"{field} must be a file path and not a symlink: {selected}")


def load_analysis_config(path: str | Path) -> AnalysisConfig:
    """Load and validate an analysis YAML or JSON file."""
    source = Path(path)
    if not source.is_file():
        raise ConfigurationError(f"Analysis configuration does not exist: {source}")
    try:
        text = source.read_text(encoding="utf-8")
        payload = json.loads(text) if source.suffix.lower() == ".json" else yaml.safe_load(text)
        return AnalysisConfig.model_validate(payload)
    except ValidationError as error:
        details = "; ".join(
            f"{'.'.join(map(str, item['loc'])) or 'analysis'}: {item['msg']}"
            for item in error.errors(include_input=False, include_url=False)
        )
        raise ConfigurationError(f"Invalid analysis configuration {source}: {details}") from None
    except yaml.YAMLError as error:
        mark = getattr(error, "problem_mark", None)
        location = f" at line {mark.line + 1}" if mark else ""
        raise ConfigurationError(f"Invalid analysis YAML {source}{location}") from None
    except (OSError, UnicodeError, json.JSONDecodeError, ValueError) as error:
        raise ConfigurationError(f"Invalid analysis configuration {source}: {error}") from error


def dump_analysis_config(config: AnalysisConfig, path: str | Path) -> Path:
    """Write a normalized analysis configuration without losing absolute paths."""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        yaml.safe_dump(config.model_dump(mode="json"), sort_keys=False), encoding="utf-8"
    )
    return destination
