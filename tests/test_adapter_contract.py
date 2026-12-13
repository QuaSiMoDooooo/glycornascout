"""Validate the declarative boundary used by packaged native adapters."""

from __future__ import annotations

import hashlib
import json
from importlib.resources import files
from pathlib import Path
from types import SimpleNamespace

import pytest

from glycornascout.adapter_contract import (
    AdapterResource,
    _install_resource,
    _load_registry,
    adapter_parameters,
    adapter_registry,
    adapter_spec,
    adapter_spec_for_public_id,
    install_adapter_resources,
)
from glycornascout.errors import TemplateCompatibilityError

PUBLIC_IDS = {
    "cell21": "GlycoRNA-RT-stop-mapping",
    "cell24": "WGA-glycoRNA-profiling",
    "surface": "Surface-FISHseq",
    "merr": "MERR-HRP-seq",
    "ont": "GalNAz-ONT-glycoRNA-profiling",
    "amour": "AMOUR",
    "scoops": "SCOOPS-seq",
    "rpal": "rPAL-seq",
    "ev": "Large-EV-glycoRNA-profiling",
    "vegf": "VEGF-A165-RNA-capture",
    "spcgrna": "SPCgRNA-N-glycoRNA",
    "tnorna": "TnORNA-Tn-type-O-glycoRNA",
}


def _digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def test_registry_declares_all_workflows_and_public_identities() -> None:
    registry = adapter_registry()
    assert registry.schema_version == 1
    assert {key: item.public_id for key, item in registry.workflows.items()} == PUBLIC_IDS
    assert len({item.display_name for item in registry.workflows.values()}) == 12
    assert all(item.replicate_mode for item in registry.workflows.values())
    assert adapter_spec("ont") is registry.workflows["ont"]
    assert adapter_spec_for_public_id(PUBLIC_IDS["ont"]) is registry.workflows["ont"]


def test_adapter_contract_tracks_bundled_template_bindings() -> None:
    native = Path(__file__).parents[1] / "src/glycornascout/resources/native-runtime"
    registry = json.loads((native / "registry/registry.json").read_text(encoding="utf-8"))
    adapters = adapter_registry()
    assert {row["pipeline_id"] for row in registry["workflows"]} == set(adapters.workflows)
    for row in registry["workflows"]:
        engine_key = row["pipeline_id"]
        binding = row["delivery_template"]
        spec = adapters.workflows[engine_key]
        assert spec.template_revision == binding["revision"]
        assert spec.template_provenance_sha256 == binding["provenance_sha256"]
        template = native / "unified" / binding["path"]
        for resource in spec.resources:
            if resource.template_sha256 is None:
                continue
            assert _digest((template / resource.target).read_bytes()) == resource.template_sha256


@pytest.mark.parametrize("name", ["missing", PUBLIC_IDS["ont"] + "-missing"])
def test_unknown_adapter_keys_fail_loudly(name: str) -> None:
    with pytest.raises(TemplateCompatibilityError, match="No package adapter"):
        adapter_spec(name)
    with pytest.raises(TemplateCompatibilityError, match="No package adapter"):
        adapter_spec_for_public_id(name)


def test_all_contract_resources_exist_safely_and_match_their_digests() -> None:
    root = files("glycornascout").joinpath("resources")
    registry = adapter_registry()
    resources = [
        *(("common", item) for item in registry.common_resources),
        *(
            (engine_key, item)
            for engine_key, spec in registry.workflows.items()
            for item in spec.resources
        ),
    ]
    assert len(resources) > 100
    for owner, resource in resources:
        expected_root = "adapters/common" if owner == "common" else f"adapters/{owner}"
        assert resource.source.startswith(f"{expected_root}/")
        assert not resource.source.startswith("/")
        assert "task-binding.json" not in resource.source
        assert resource.target.startswith(("main/src/", "source/"))
        assert not resource.target.startswith("main/config/")
        data = root.joinpath(*resource.source.split("/")).read_bytes()
        assert _digest(data) == resource.sha256
        assert b"/mnt/raid/" not in data


def test_packaged_adapter_tree_contains_no_server_receipts() -> None:
    root = files("glycornascout").joinpath("resources/adapters")
    entries = [path for directory in root.iterdir() for path in directory.rglob("*")]
    assert not [path for path in entries if path.name == "task-binding.json"]


def test_every_adapter_resolves_collapse_tool_from_bound_config() -> None:
    root = Path(__file__).parents[1] / "src/glycornascout/resources/adapters"
    for engine_key in PUBLIC_IDS:
        runtime = (root / engine_key / "workflow-runtime.py").read_text(encoding="utf-8")
        if "collapse" not in runtime:
            continue
        assert "data/collapse-fastq" not in runtime
        assert "cell24_collapse" in runtime
        assert "/mnt/raid/" not in runtime


def test_every_public_adapter_parameter_is_referenced_by_its_workflow_bundle() -> None:
    root = Path(__file__).parents[1] / "src/glycornascout/resources/adapters"
    for engine_key, spec in adapter_registry().workflows.items():
        contents = "\n".join(
            path.read_text(encoding="utf-8")
            for path in (root / engine_key).rglob("*")
            if path.is_file() and path.suffix in {".py", ".R", ".smk", ".json"}
        )
        for field in spec.defaults:
            assert field in contents, f"{engine_key} does not read {field}"


def test_adapter_parameters_merge_defaults_and_reject_non_numeric_values() -> None:
    defaults = adapter_registry().workflows["ont"].defaults
    assert adapter_parameters("ont", {}) == defaults
    assert adapter_parameters("ont", {"min_count": 8, "secondary": 42})["secondary"] == 42
    with pytest.raises(TemplateCompatibilityError, match="must be numeric"):
        adapter_parameters("ont", {"min_count": "8"})


@pytest.mark.parametrize("engine_key", PUBLIC_IDS)
@pytest.mark.parametrize(
    ("value", "message"),
    [
        ("8", "must be numeric"),
        (float("nan"), "must be finite"),
        (float("inf"), "must be finite"),
    ],
)
def test_adapter_parameter_validation_applies_to_every_workflow(
    engine_key: str, value: object, message: str
) -> None:
    field = next(iter(adapter_registry().workflows[engine_key].defaults))
    with pytest.raises(TemplateCompatibilityError, match=message):
        adapter_parameters(engine_key, {field: value})


@pytest.mark.parametrize("engine_key", PUBLIC_IDS)
def test_unknown_adapter_parameter_is_rejected_for_every_workflow(
    engine_key: str,
) -> None:
    with pytest.raises(TemplateCompatibilityError, match="Unknown adapter parameters"):
        adapter_parameters(engine_key, {"retired_web_parameter": 1})


@pytest.mark.parametrize(
    ("mutation", "message"),
    [
        (lambda payload: payload.update(schema_version=2), "schema_version"),
        (lambda payload: payload.pop("contract_version"), "contract_version"),
        (lambda payload: payload.update(common_resources={}), "common_resources"),
        (
            lambda payload: payload["workflows"].pop("ont"),
            "exactly 12 workflows",
        ),
        (
            lambda payload: payload["workflows"]["ont"].update(display_name=""),
            "identity fields",
        ),
        (
            lambda payload: payload["workflows"]["ont"].update(
                public_id=payload["workflows"]["amour"]["public_id"]
            ),
            "Duplicate adapter public_id",
        ),
        (
            lambda payload: payload["workflows"]["ont"].update(defaults={"retired": 1}),
            "defaults differ",
        ),
    ],
)
def test_malformed_adapter_contract_fails_before_task_installation(mutation, message: str) -> None:
    payload = json.loads(
        files("glycornascout")
        .joinpath("resources/adapter-contract.json")
        .read_text(encoding="utf-8")
    )
    mutation(payload)
    with pytest.raises(TemplateCompatibilityError, match=message):
        _load_registry(payload)


def test_install_resource_records_the_exact_pre_write_digest(tmp_path: Path) -> None:
    package = tmp_path / "package/adapters/fake"
    package.mkdir(parents=True)
    payload = b"package-owned replacement\n"
    (package / "native.py").write_bytes(payload)
    target = tmp_path / "task/native-template/main/src/native.py"
    target.parent.mkdir(parents=True)
    original = b"registered template\n"
    target.write_bytes(original)
    resource = AdapterResource(
        source="adapters/fake/native.py",
        target="main/src/native.py",
        sha256=_digest(payload),
        template_sha256=_digest(original),
    )

    before, after = _install_resource(
        tmp_path / "package", tmp_path / "task/native-template", resource
    )

    assert before == _digest(original)
    assert after == _digest(payload)
    assert target.read_bytes() == payload


@pytest.mark.parametrize("failure", ["missing-template", "wrong-template", "wrong-package"])
def test_install_resource_rejects_incompatible_payloads(tmp_path: Path, failure: str) -> None:
    package = tmp_path / "package/adapters/fake"
    package.mkdir(parents=True)
    payload = b"replacement\n"
    (package / "native.py").write_bytes(payload)
    target = tmp_path / "task/native-template/main/src/native.py"
    target.parent.mkdir(parents=True)
    original = b"baseline\n"
    if failure != "missing-template":
        target.write_bytes(b"different\n" if failure == "wrong-template" else original)
    expected_payload = b"different package\n" if failure == "wrong-package" else payload
    resource = AdapterResource(
        source="adapters/fake/native.py",
        target="main/src/native.py",
        sha256=_digest(expected_payload),
        template_sha256=_digest(original),
    )

    with pytest.raises(TemplateCompatibilityError):
        _install_resource(tmp_path / "package", tmp_path / "task/native-template", resource)


def test_contract_contains_no_internal_server_paths() -> None:
    contract = files("glycornascout").joinpath("resources/adapter-contract.json")
    text = contract.read_text(encoding="utf-8")
    assert "/mnt/raid/" not in text
    payload = json.loads(text)
    assert payload["schema_version"] == 1
    assert len(payload["workflows"]) == 12


def test_retired_text_anchor_resources_are_absent() -> None:
    root = files("glycornascout").joinpath("resources")
    retired = {
        "amour-cohort.py.in",
        "amour-runtime.py.in",
        "ont-edger.R",
        "ont-runtime.py.in",
        "rpal-enrichment.R",
        "scoops-cohort.py.in",
    }
    assert not [root.joinpath(name) for name in retired if root.joinpath(name).is_file()]
    source_root = Path(__file__).parents[1] / "src/glycornascout"
    assert not [
        path
        for path in source_root.rglob("*.py")
        if "native-runtime" not in path.parts
        if "patch_parameters" in path.read_text(encoding="utf-8")
    ]


def _install_fixture(tmp_path: Path) -> tuple[Path, Path, list[AdapterResource], str]:
    package = tmp_path / "package"
    package.mkdir()
    snapshot = tmp_path / "job/native-template"
    snapshot.mkdir(parents=True)
    resources = []
    for name, payload in (("first.py", b"first replacement\n"), ("second.py", b"second\n")):
        source = package / "adapters/fake" / name
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_bytes(payload)
        target = snapshot / "main/src" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        original = f"original {name}\n".encode()
        target.write_bytes(original)
        resources.append(
            AdapterResource(
                source=f"adapters/fake/{name}",
                target=f"main/src/{name}",
                sha256=_digest(payload),
                template_sha256=_digest(original),
            )
        )
    return package, snapshot, resources, _digest(b"template provenance")


def _install_contract(monkeypatch, package: Path, resources: list[AdapterResource]):
    spec = SimpleNamespace(
        public_id="Synthetic route",
        template_revision="synthetic-v1",
        template_provenance_sha256=_digest(b"template provenance"),
        replicate_mode="synthetic-mode",
        defaults={"threshold": 1},
        resources=tuple(resources),
    )
    registry = SimpleNamespace(
        schema_version=1,
        contract_version="synthetic-contract",
        common_resources=(),
        workflows={"fake": spec},
    )
    monkeypatch.setattr("glycornascout.adapter_contract._resource_root", lambda: package)
    monkeypatch.setattr("glycornascout.adapter_contract.adapter_spec", lambda key: spec)
    monkeypatch.setattr("glycornascout.adapter_contract.adapter_registry", lambda: registry)
    return spec


def test_install_adapter_resources_is_transactional_on_partial_write_failure(
    tmp_path: Path, monkeypatch
) -> None:
    package, snapshot, resources, provenance_sha = _install_fixture(tmp_path)
    _install_contract(monkeypatch, package, resources)
    cfg = {
        "web_provenance": {
            "template": {
                "revision": "synthetic-v1",
                "provenance_sha256": provenance_sha,
            },
            "task_payload_sha256": {},
            "task_changes": {},
        }
    }
    target = snapshot / "main/src/second.py"
    real_write_bytes = Path.write_bytes
    failed = False

    def flaky_write(path: Path, data: bytes):
        nonlocal failed
        if path == target and not failed:
            failed = True
            raise OSError("synthetic disk failure")
        return real_write_bytes(path, data)

    monkeypatch.setattr(Path, "write_bytes", flaky_write)
    with pytest.raises(TemplateCompatibilityError, match="complete adapter package"):
        install_adapter_resources(
            snapshot.parent,
            cfg,
            engine_key="fake",
            submitted_parameters={"threshold": 3},
        )
    assert (snapshot / "main/src/first.py").read_bytes() == b"original first.py\n"
    assert target.read_bytes() == b"original second.py\n"
    assert "adapter_parameters" not in cfg


def test_install_adapter_resources_rejects_stale_template_receipt(
    tmp_path: Path, monkeypatch
) -> None:
    package, snapshot, resources, _ = _install_fixture(tmp_path)
    _install_contract(monkeypatch, package, resources)
    cfg = {
        "web_provenance": {
            "template": {
                "revision": "retired-v0",
                "provenance_sha256": _digest(b"template provenance"),
            },
            "task_payload_sha256": {},
            "task_changes": {},
        }
    }
    with pytest.raises(TemplateCompatibilityError, match="registered adapter version"):
        install_adapter_resources(
            snapshot.parent,
            cfg,
            engine_key="fake",
            submitted_parameters={},
        )
    assert (snapshot / "main/src/first.py").read_bytes() == b"original first.py\n"
