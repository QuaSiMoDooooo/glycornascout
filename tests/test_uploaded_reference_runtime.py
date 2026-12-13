"""Verify that an uploaded reference never falls back to prepared assets."""

import json
import runpy
import sys
from importlib.resources import files

import pytest

from glycornascout.errors import ReferenceError
from glycornascout.uploaded_task import check_upload_publication_roles


@pytest.fixture
def uploaded_runtime(tmp_path, monkeypatch, request):
    main = tmp_path / "native-template/main"
    source = main / "src"
    source.mkdir(parents=True)
    config = main / "config"
    config.mkdir()
    root = tmp_path / "custom-reference/reference"
    root.mkdir(parents=True)
    native = source / "uploaded-native-runtime.py"
    selection = getattr(request, "param", False)
    source_text = (
        'def resolve_assets(*args): raise AssertionError("prepared fallback")\n'
        'def through_native(root): return resolve_assets("study", root, "custom")\n'
    )
    if selection:
        source_text += (
            "from types import SimpleNamespace\n"
            "web_rna_types = SimpleNamespace(\n"
            '    policy=lambda: {"pipeline_id": "amour"},\n'
            "    filter_assets=lambda pid, assets: dict(assets, selected=pid),\n"
            ")\n"
        )
    native.write_text(source_text, encoding="utf-8")
    wrapper = source / "workflow-runtime.py"
    resource = files("glycornascout").joinpath("resources")
    wrapper.write_bytes(resource.joinpath("uploaded-reference-runtime.py.in").read_bytes())
    (config / "config.json").write_text(
        json.dumps(
            {
                "project_root": str(tmp_path),
                "uploaded_reference": {
                    "schema_version": 1,
                    "workflow": "amour",
                    "species": "custom",
                    "snapshot": "synthetic",
                    "root": str(root),
                },
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.delitem(sys.modules, "glycornascout_uploaded_native_runtime", raising=False)
    try:
        module = runpy.run_path(str(wrapper))
        yield module, root
    finally:
        sys.modules.pop("glycornascout_uploaded_native_runtime", None)


def test_package_resolver_is_used_by_native_runtime(uploaded_runtime):
    module, root = uploaded_runtime
    (root / "web-assets.json").write_text(
        json.dumps(
            {
                "pipeline_id": "amour",
                "species": "custom",
                "reference_snapshot": "synthetic",
                "assets": {"transcripts": "transcripts.fa"},
            }
        ),
        encoding="utf-8",
    )
    assert module["native"].through_native(root) == {"transcripts": str(root / "transcripts.fa")}
    with pytest.raises(ValueError, match="not the configured task upload"):
        module["resolve_assets"]("study", root.parent, "custom")
    with pytest.raises(ValueError, match="not the configured task upload"):
        module["resolve_assets"]("study", root, "human")


@pytest.mark.parametrize(
    ("updates", "message"),
    [
        ({"pipeline_id": "ont"}, "identity"),
        ({"reference_snapshot": "other"}, "identity"),
        ({"assets": {"transcripts": "../outside.fa"}}, "leaves its task reference"),
    ],
)
def test_package_resolver_fails_closed(uploaded_runtime, updates, message):
    module, root = uploaded_runtime
    payload = {
        "pipeline_id": "amour",
        "species": "custom",
        "reference_snapshot": "synthetic",
        "assets": {"transcripts": "transcripts.fa"},
    }
    (root / "web-assets.json").write_text(json.dumps(dict(payload, **updates)), encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        module["native"].through_native(root)


@pytest.mark.parametrize("pid", ["amour", "scoops", "spcgrna", "tnorna"])
def test_required_publication_sidecar_is_checked_before_native_work(pid):
    with pytest.raises(ReferenceError, match="rna_coordinates"):
        check_upload_publication_roles(pid, {"files": [{"role": "transcripts"}]})
    check_upload_publication_roles(pid, {"files": [{"role": "rna_coordinates"}]})


@pytest.mark.parametrize("uploaded_runtime", [True], indirect=True)
def test_selection_filters_the_uploaded_assets(uploaded_runtime):
    module, root = uploaded_runtime
    (root / "web-assets.json").write_text(
        json.dumps(
            {
                "pipeline_id": "amour",
                "species": "custom",
                "reference_snapshot": "synthetic",
                "assets": {"transcripts": "transcripts.fa"},
            }
        ),
        encoding="utf-8",
    )
    assert module["native"].through_native(root) == {
        "transcripts": str(root / "transcripts.fa"),
        "selected": "amour",
    }


def test_staging_symlink_cannot_redirect_uploaded_reference(uploaded_runtime, tmp_path):
    module, root = uploaded_runtime
    redirected = tmp_path / "other-reference"
    root.parent.rename(redirected)
    try:
        root.parent.symlink_to(redirected, target_is_directory=True)
    except OSError as error:
        pytest.skip(f"Directory symlinks are unavailable: {error}")
    with pytest.raises(ValueError, match="not the configured task upload"):
        module["native"].through_native(root)
