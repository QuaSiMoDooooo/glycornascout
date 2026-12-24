from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml
from pydantic import ValidationError

from glycornascout.catalog import GENERAL_PIPELINE
from glycornascout.config import (
    AnalysisConfig,
    AutoBuildOptions,
    ReferenceConfig,
    SampleConfig,
)
from glycornascout.engine import WebserverEngine, _write_general_binding
from glycornascout.errors import (
    MissingReferenceRolesError,
    ReferenceAssemblyConflictError,
    ReferenceError,
    SpeciesResolutionError,
    WorkflowError,
)
from glycornascout.general_runtime import (
    CURRENT_EXECUTION_VERSION,
    bundled_general_module,
    extract_general_bundle,
    selection_from_root,
)
from glycornascout.task_plan import TaskPlan
from glycornascout.template_adapter import bound_reference_source_record, verify_bound_task


def _sample(
    sample_id: str,
    condition: str,
    *,
    paired: bool = False,
    **overrides: object,
) -> SampleConfig:
    payload: dict[str, object] = {
        "sample_id": sample_id,
        "condition": condition,
        "group": "culture",
        "replicate": "1",
        "fastq1": Path(f"/data/{sample_id}_R1.fastq.gz"),
        "fastq2": Path(f"/data/{sample_id}_R2.fastq.gz") if paired else None,
    }
    payload.update(overrides)
    return SampleConfig.model_validate(payload)


def _config(samples: list[SampleConfig], **overrides: object) -> AnalysisConfig:
    payload: dict[str, object] = {
        "workflow": GENERAL_PIPELINE,
        "species": "mouse",
        "reference": ReferenceConfig(mode="prepared"),
        "samples": samples,
        "output_dir": Path("/tmp/general-pipeline-config"),
        "validate_fastq": False,
        "execute": False,
    }
    payload.update(overrides)
    return AnalysisConfig.model_validate(payload)


def test_general_config_defaults_are_no_umi_no_trimming() -> None:
    config = _config([_sample("input-1", "input"), _sample("enriched-1", "enriched")])
    assert config.quantification_mode == "enrichment_comparison"
    assert config.read_layout == "single_end"
    assert config.execution_version == CURRENT_EXECUTION_VERSION == "cutadapt-em-v2"
    assert config.preprocessing_preset == "none"
    assert config.preprocessing is not None
    assert config.preprocessing.cutadapt.umi.source == "none"
    assert config.preprocessing.cutadapt.passes == []
    assert config.parameters["em_max_iterations"] == 30
    assert config.parameters["em_tolerance"] == 0.001
    assert "minimum_rpm" not in config.parameters
    assert "minimum_tpm" not in config.parameters


def test_general_abundance_uses_input_only_and_exposes_abundance_thresholds() -> None:
    config = _config([_sample("input-1", "input")], quantification_mode="abundance_detection")
    assert config.parameters["minimum_rpm"] == 0.0
    assert config.parameters["minimum_tpm"] == 0.0
    assert config.parameters["minimum_replicates"] == 1
    with pytest.raises(ValidationError, match="condition must be input"):
        _config(
            [_sample("input-1", "input"), _sample("enriched-1", "enriched")],
            quantification_mode="abundance_detection",
        )


def test_general_enrichment_requires_both_conditions_in_each_group() -> None:
    with pytest.raises(ValidationError, match="requires both input and enriched"):
        _config([_sample("input-1", "input")])
    with pytest.raises(ValidationError, match="requires both input and enriched"):
        _config([_sample("enriched-1", "enriched")])


@pytest.mark.parametrize("tolerance", [0, 0.0, 1, 1.0, -0.1, 1.1])
def test_general_em_tolerance_is_strictly_between_zero_and_one(tolerance: float) -> None:
    with pytest.raises(ValidationError, match="em_tolerance"):
        _config(
            [_sample("input-1", "input"), _sample("enriched-1", "enriched")],
            parameters={"em_tolerance": tolerance},
        )


def test_general_rejects_legacy_filter_parameters_and_execution_versions() -> None:
    samples = [_sample("input-1", "input"), _sample("enriched-1", "enriched")]
    with pytest.raises(ValidationError, match="legacy filtering"):
        _config(samples, parameters={"minimum_length": 20})
    with pytest.raises(ValidationError, match="cutadapt-em-v1"):
        _config(samples, execution_version="cutadapt-em-v1")
    with pytest.raises(ValidationError, match="unknown value"):
        _config(samples, execution_version="future-em-v9")


def test_general_rpal_compatible_preset_is_explicit_and_custom_requires_preprocessing() -> None:
    samples = [_sample("input-1", "input"), _sample("enriched-1", "enriched")]
    config = _config(samples, preprocessing_preset="rpal-compatible")
    assert config.preprocessing is not None
    assert config.preprocessing.cutadapt.umi.source == "r1_5prime"
    assert config.preprocessing.cutadapt.umi.read1_length == 12
    assert len(config.preprocessing.cutadapt.passes) == 2
    with pytest.raises(ValidationError, match="custom requires preprocessing"):
        _config(samples, preprocessing_preset="custom")


def test_general_infers_read_layout_and_rejects_conflicting_explicit_layout() -> None:
    samples = [
        _sample("input-1", "input", paired=True),
        _sample("enriched-1", "enriched", paired=True),
    ]
    config = _config(samples)
    assert config.read_layout == "paired_end"
    with pytest.raises(ValidationError, match="supplied FASTQ files use 'paired_end'"):
        _config(samples, read_layout="single_end")
    mixed = [_sample("input-1", "input"), _sample("enriched-1", "enriched", paired=True)]
    with pytest.raises(ValidationError, match="same single-end or paired-end layout"):
        _config(mixed)


def test_general_rejects_native_template_fields_and_duplicate_target_types() -> None:
    samples = [_sample("input-1", "input"), _sample("enriched-1", "enriched")]
    with pytest.raises(ValidationError, match="do not accept native template_role"):
        _config(
            [samples[0], _sample("enriched-1", "enriched", template_role="native-role")],
        )
    with pytest.raises(ValidationError, match="distinct RNA types"):
        _config(samples, target_rna_types=["mRNA", "mRNA"])


def test_general_non_core_is_available_only_outside_prepared_mode(tmp_path: Path) -> None:
    samples = [_sample("input-1", "input")]
    config = _config(
        samples,
        species="Gallus gallus",
        quantification_mode="abundance_detection",
        reference={
            "mode": "auto-build",
            "auto_build": {"output_dir": tmp_path / "reference"},
        },
    )
    assert config.species == "gallus_gallus"
    with pytest.raises(ValidationError, match="seven registered species"):
        _config(
            samples,
            species="Gallus gallus",
            quantification_mode="abundance_detection",
        )


def _write_reference(
    root: Path,
    *,
    include_catalog: bool = True,
    manifest_updates: dict[str, object] | None = None,
) -> dict[str, str]:
    source = root / "reference" / "sources"
    source.mkdir(parents=True)
    content = {
        "transcripts": ">TX1\nACGUACGU\n",
        "transcript_family": "rna_id\tfamily\nTX1\tMALAT1\n",
        "rna_metadata": "rna_id\trna_type\nTX1\tlncRNA\n",
        "rna_coordinates": "rna_id\tstart\tend\nTX1\t1\t8\n",
        "rna_catalog": "rna_id\nTX1\n",
    }
    files: list[dict[str, object]] = []
    for role, text in content.items():
        if role == "rna_catalog" and not include_catalog:
            continue
        path = source / f"{role}.txt"
        path.write_text(text, encoding="utf-8")
        files.append(
            {
                "role": role,
                "path": f"sources/{role}.txt",
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
    manifest = {
        "contract_version": 3,
        "pipeline_id": "rpal",
        "species": "mouse",
        "assembly": "GRCm39",
        "reference_snapshot": "unified-2026-11-07-v1",
        "reference_revision": "source-supported-v2",
        "reference_root": "reference",
        "files": files,
    }
    if manifest_updates:
        manifest.update(manifest_updates)
    (root / "web-reference.json").write_text(json.dumps(manifest), encoding="utf-8")
    return {str(role): str(source / f"{role}.txt") for role in content}


def _auto_build_manifest(provider: str = "ensembl") -> dict[str, object]:
    if provider == "ensembl":
        return {
            "pipeline_id": "general",
            "species": "custom",
            "source_species": "gallus_gallus",
            "scientific_name": "Gallus gallus",
            "species_label": "Chicken",
            "provider": "Ensembl",
            "assembly": "bGalGal1.mat.broiler.GRCg7b",
            "assembly_accession": "GCA_016699485.1",
            "release": "116",
            "reference": "auto-build-ensembl",
            "reference_source": "auto-build",
            "reference_snapshot": "auto-build-ensembl-v1",
            "reference_revision": "ensembl-release-116",
        }
    return {
        "pipeline_id": "general",
        "species": "custom",
        "source_species": "gallus_gallus",
        "scientific_name": "Gallus gallus",
        "species_label": "Chicken",
        "provider": "prepared-role",
        "assembly": "bGalGal1.mat.broiler.GRCg7b",
        "reference": "auto-build-prepared-role",
        "reference_source": "auto-build",
        "reference_snapshot": "auto-build-prepared-role-v1",
        "reference_revision": "prepared-role-v1",
    }


def _runtime_selection(root: Path) -> object:
    resolved = selection_from_root(root, species="gallus_gallus")
    reference = bundled_general_module("general_reference")
    return reference.GeneralReferenceSelection(
        species="gallus_gallus",
        files=dict(resolved.files),
        source_files=dict(resolved.source_files),
        assembly=resolved.assembly,
        profile=dict(resolved.manifest),
        state_path=None,
        registry_directory=None,
        registry_sha256=None,
        completion_sha256=None,
        metadata_paths=(str(root / "web-reference.json"),),
        pinned_files={},
        receipt=dict(resolved.manifest),
    )


@pytest.mark.parametrize("provider", ["ensembl", "prepared-role"])
def test_general_auto_built_identity_reaches_template_and_configuration(
    tmp_path: Path, provider: str
) -> None:
    root = tmp_path / "reference"
    _write_reference(root, manifest_updates=_auto_build_manifest(provider))
    selection = _runtime_selection(root)
    reference = bundled_general_module("general_reference")
    pipeline = bundled_general_module("general_pipeline")
    identity = reference.reference_identity("gallus_gallus", selection)
    assert identity["reference"] == _auto_build_manifest(provider)["reference"]
    assert identity["reference_revision"] == _auto_build_manifest(provider)["reference_revision"]
    assert identity["species_label"] == "Chicken"

    design = pipeline.template(
        "gallus_gallus",
        quantification_mode="abundance_detection",
        selection=selection,
    )
    assert design["reference"] == identity["reference"]
    assert design["reference_source"] == "auto-build"
    assert design["reference_snapshot"] == identity["reference_snapshot"]
    assert design["reference_revision"] == identity["reference_revision"]
    assert design["species_label"] == "Chicken"
    design["samples"] = [
        {
            "sample_id": "input-1",
            "group_id": "culture",
            "condition": "input",
            "replicate_id": "1",
            "read1_keys": ["input-1-r1"],
        }
    ]
    configured = pipeline.configuration(design, selection=selection)
    assert configured["reference"] == identity["reference"]
    assert configured["reference_source"] == "auto-build"
    assert configured["reference_snapshot"] == identity["reference_snapshot"]
    assert configured["reference_revision"] == identity["reference_revision"]


def test_general_auto_build_rejects_identity_and_assembly_drift(tmp_path: Path) -> None:
    root = tmp_path / "reference"
    updates = _auto_build_manifest()
    updates.pop("reference_revision")
    _write_reference(root, manifest_updates=updates)
    with pytest.raises(ReferenceError, match="revision"):
        selection_from_root(root, species="gallus_gallus")

    other = tmp_path / "assembly"
    _write_reference(other, manifest_updates=_auto_build_manifest())
    with pytest.raises(ReferenceAssemblyConflictError, match="assembly"):
        selection_from_root(other, species="gallus_gallus", assembly="GRCg6a")


def test_general_auto_build_reports_missing_role_with_domain_error(
    tmp_path: Path,
) -> None:
    root = tmp_path / "reference"
    _write_reference(root, include_catalog=False, manifest_updates=_auto_build_manifest())
    with pytest.raises(MissingReferenceRolesError, match="rna_catalog"):
        selection_from_root(root, species="gallus_gallus")


def test_engine_missing_general_roles_writes_template_before_execution(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fail(self, workflow, species, output_dir, **kwargs):
        raise SpeciesResolutionError("Ensembl does not list Gallus gallus")

    monkeypatch.setattr(
        "glycornascout.ensembl_autobuild.EnsemblOnlyBuilder.plan",
        fail,
    )
    config = _config(
        [_sample("input-1", "input")],
        species="Gallus gallus",
        quantification_mode="abundance_detection",
        reference=ReferenceConfig(
            mode="auto-build",
            auto_build=AutoBuildOptions(
                output_dir=tmp_path / "reference",
                execute=True,
            ),
        ),
        output_dir=tmp_path / "job",
        execute=True,
    )
    engine = WebserverEngine(SimpleNamespace())
    reached: list[bool] = []
    monkeypatch.setattr(
        engine,
        "_run_in_runtime",
        lambda *args, **kwargs: reached.append(True),
    )

    with pytest.raises(MissingReferenceRolesError) as error:
        engine.run(config)

    roles = [
        "transcripts",
        "transcript_family",
        "rna_metadata",
        "rna_coordinates",
        "rna_catalog",
    ]
    message = str(error.value)
    assert "General Pipeline" in message
    assert "Gallus gallus" in message
    assert all(role in message for role in roles)
    assert "--spec" in message
    assert reached == []
    template = tmp_path / "reference/auto-build.yml"
    assert template.is_file()
    payload = yaml.safe_load(template.read_text(encoding="utf-8"))
    assert payload["workflow"] == GENERAL_PIPELINE
    assert {item["role"].removeprefix("source__") for item in payload["sources"]} == set(roles)


def test_general_source_bundle_maps_public_runtime_roles(tmp_path: Path) -> None:
    root = tmp_path / "reference"
    _write_reference(root)
    selection = selection_from_root(root, species="mouse")
    assert selection.assembly == "GRCm39"
    assert set(selection.files) == {"rna_fasta", "metadata", "reference_catalog", "rna_coordinates"}
    assert set(selection.source_files) == {
        "transcripts",
        "transcript_family",
        "rna_metadata",
        "rna_coordinates",
        "rna_catalog",
    }
    assert selection.files["rna_fasta"].name == "transcripts.txt"
    assert selection.source_files["transcript_family"].name == "transcript_family.txt"


def test_general_source_bundle_rejects_missing_role_or_changed_digest(tmp_path: Path) -> None:
    missing = tmp_path / "missing"
    _write_reference(missing, include_catalog=False)
    with pytest.raises(ReferenceError, match="missing roles"):
        selection_from_root(missing, species="mouse")
    tampered = tmp_path / "tampered"
    _write_reference(tampered)
    target = tampered / "reference" / "sources" / "transcripts.txt"
    target.write_text(">TX1\nCHANGED\n", encoding="utf-8")
    with pytest.raises(ReferenceError, match="SHA-256 mismatch"):
        selection_from_root(tampered, species="mouse")


def test_general_zip_extraction_is_task_local_and_rejects_escape(tmp_path: Path) -> None:
    root = tmp_path / "source"
    _write_reference(root)
    archive = tmp_path / "general-reference.zip"
    with zipfile.ZipFile(archive, "w") as bundle:
        for path in sorted(root.rglob("*")):
            if path.is_file():
                bundle.write(path, path.relative_to(root).as_posix())
    extracted = extract_general_bundle(archive, tmp_path / "task" / "general-reference")
    assert selection_from_root(extracted, species="mouse").assembly == "GRCm39"
    escaped = tmp_path / "escaped.zip"
    with zipfile.ZipFile(escaped, "w") as bundle:
        bundle.writestr("../outside.txt", "unsafe")
    with pytest.raises(ReferenceError, match="unsafe relative path"):
        extract_general_bundle(escaped, tmp_path / "escaped-target")
    assert not (tmp_path / "escaped-target").exists()


class _ReachedExecution(BaseException):
    pass


def _general_bound_fixture(
    base: Path,
    *,
    bundle_reference: bool = False,
) -> tuple[TaskPlan, Path, dict[str, Path], Path]:
    base.mkdir()
    source_root = base / "source-reference"
    source_files = _write_reference(source_root)
    input_fastq = base / "input.fastq"
    enriched_fastq = base / "enriched.fastq"
    input_fastq.write_text("@in\nACGU\n+\nIIII\n", encoding="utf-8")
    enriched_fastq.write_text("@en\nACGU\n+\nIIII\n", encoding="utf-8")
    reference: ReferenceConfig
    reference_source: Path
    if bundle_reference:
        reference_source = base / "custom-reference.zip"
        with zipfile.ZipFile(reference_source, "w") as archive:
            for path in sorted(source_root.rglob("*")):
                if path.is_file():
                    archive.write(path, path.relative_to(source_root).as_posix())
        reference = ReferenceConfig(mode="custom", bundle=reference_source)
    else:
        reference_source = source_root
        reference = ReferenceConfig(mode="custom", root=source_root)

    output = base / "output"
    config = _config(
        [
            _sample("input-1", "input", fastq1=input_fastq),
            _sample("enriched-1", "enriched", fastq1=enriched_fastq),
        ],
        reference=reference,
        output_dir=output,
        execute=True,
    )
    task = TaskPlan.from_config(config)
    task.materialize()

    extracted = output / "analysis/native/general-reference/reference"
    extracted.mkdir(parents=True)
    role_sources = {
        "rna_fasta": "transcripts",
        "metadata": "rna_metadata",
        "reference_catalog": "rna_catalog",
        "rna_coordinates": "rna_coordinates",
    }
    runtime_files = {role: extracted / f"{role}.txt" for role in role_sources}
    for role, path in runtime_files.items():
        path.write_bytes(Path(source_files[role_sources[role]]).read_bytes())
    input_files = {
        "s1_r1_1": str(input_fastq.resolve()),
        "s2_r1_1": str(enriched_fastq.resolve()),
    }
    snapshot: Path | None = None
    if not bundle_reference:
        snapshot = output / "analysis/reference-source/reference-root.zip"
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(snapshot, "w") as archive:
            for path in sorted(source_root.rglob("*")):
                if path.is_file():
                    archive.write(path, path.relative_to(source_root).as_posix())
    source_input = bound_reference_source_record(
        output,
        reference_source,
        kind="bundle" if bundle_reference else "root",
        snapshot=snapshot,
    )
    config_path = output / "config.yaml"
    config_path.write_text(
        yaml.safe_dump(
            {
                "pipeline_id": "general",
                "web_design": {"pipeline_id": "general", "species": "mouse"},
                "files": input_files,
                "reference_files": {role: str(path) for role, path in runtime_files.items()},
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    _write_general_binding(
        output,
        config=config,
        validated_design={"pipeline_id": "general", "species": "mouse"},
        assembly="GRCm39",
        runtime_files=runtime_files,
        config_path=config_path,
        input_files=input_files,
        source_input=source_input,
    )
    (output / "analysis/native/bound-sentinel.txt").write_text("preserve\n", encoding="utf-8")
    verify_bound_task(output)
    return task, output, runtime_files, reference_source


def _protected_general_files(output: Path) -> dict[str, str]:
    return {
        path.relative_to(output).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(output.rglob("*"))
        if path.is_file() and path.name != ".glycornascout-run.lock"
    }


def _assert_bound_general_rejected(
    task: TaskPlan,
    output: Path,
    monkeypatch: pytest.MonkeyPatch,
    pattern: str,
) -> None:
    before = _protected_general_files(output)
    called: list[bool] = []
    engine = WebserverEngine()

    def stop(config: AnalysisConfig, workflow: object, directory: Path) -> object:
        called.append(True)
        raise _ReachedExecution

    monkeypatch.setattr(engine, "_execute_locked", stop)
    with pytest.raises(WorkflowError, match=pattern):
        engine.execute(task)
    assert called == []
    assert _protected_general_files(output) == before
    assert (output / "analysis/native/bound-sentinel.txt").read_text(encoding="utf-8") == (
        "preserve\n"
    )


def test_bound_general_unchanged_custom_root_can_enter_execution(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    task, output, _runtime_files, _source = _general_bound_fixture(tmp_path / "unchanged")
    called: list[bool] = []
    engine = WebserverEngine()

    def stop(config: AnalysisConfig, workflow: object, directory: Path) -> object:
        called.append(True)
        raise _ReachedExecution

    monkeypatch.setattr(engine, "_execute_locked", stop)
    with pytest.raises(_ReachedExecution):
        engine.execute(task)
    assert called == [True]
    assert output.exists()


def test_bound_general_rejects_changed_source_manifest_before_rewrite(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    task, output, _runtime_files, source = _general_bound_fixture(tmp_path / "manifest")
    manifest_path = source / "web-reference.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["changed"] = True
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    _assert_bound_general_rejected(task, output, monkeypatch, "root reference source changed")


def test_bound_general_rejects_changed_reference_payload_before_rewrite(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    task, output, _runtime_files, source = _general_bound_fixture(tmp_path / "payload")
    (source / "reference/sources/transcripts.txt").write_text(">TX1\nCHANGED\n", encoding="utf-8")
    _assert_bound_general_rejected(task, output, monkeypatch, "root reference source changed")


def test_bound_general_rejects_changed_input_fastq_before_rewrite(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    task, output, _runtime_files, _source = _general_bound_fixture(tmp_path / "fastq")
    fastq = task.config.samples[0].fastq1_files[0]
    fastq.write_text("@in\nAAAA\n+\nIIII\n", encoding="utf-8")
    _assert_bound_general_rejected(task, output, monkeypatch, "input FASTQ changed")


def test_bound_general_rejects_changed_task_reference_before_rewrite(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    task, output, runtime_files, _source = _general_bound_fixture(tmp_path / "task-ref")
    runtime_files["metadata"].write_text("changed\n", encoding="utf-8")
    _assert_bound_general_rejected(task, output, monkeypatch, "reference file changed")


def test_bound_general_rejects_changed_bundle_source_before_rewrite(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    task, output, _runtime_files, source = _general_bound_fixture(
        tmp_path / "bundle",
        bundle_reference=True,
    )
    with zipfile.ZipFile(source, "a") as archive:
        archive.writestr("extra.txt", "changed\n")
    _assert_bound_general_rejected(task, output, monkeypatch, "bundle reference source changed")


def test_bound_general_custom_source_receipt_is_mandatory(tmp_path: Path) -> None:
    _task, output, _runtime_files, _source = _general_bound_fixture(tmp_path / "receipt")
    receipt_path = output / "task-binding.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    receipt.pop("source_input")
    receipt_path.write_text(json.dumps(receipt), encoding="utf-8")
    with pytest.raises(WorkflowError, match="no source input receipt"):
        verify_bound_task(output)
