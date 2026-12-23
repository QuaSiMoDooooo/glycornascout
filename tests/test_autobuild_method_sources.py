import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import httpx
import pytest

from glycornascout.autobuild import (
    AutoBuildManager,
    AutoBuildPlan,
    SourcePlanItem,
    resolve_species,
)
from glycornascout.errors import ReferenceError


@pytest.fixture(autouse=True)
def _isolated_caches(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("GLYCORNASCOUT_DOWNLOAD_CACHE", str(tmp_path / "download-cache"))
    monkeypatch.setenv("GLYCORNASCOUT_METHOD_SOURCE_CACHE", str(tmp_path / "method-cache"))
    monkeypatch.setattr("glycornascout.autobuild._download_sleep", lambda _: None)


def _runtime(
    tmp_path: Path, entries: list[dict[str, str]], bundled: dict[str, bytes]
) -> SimpleNamespace:
    root = tmp_path / "runtime"
    contract = root / "glycoserver" / "source_compiler" / "config" / "method-reference-sources.json"
    contract.parent.mkdir(parents=True)
    contract.write_text(json.dumps({"sources": entries}), encoding="utf-8")
    installed = root / "runtime" / "method-reference-sources"
    for relative, payload in bundled.items():
        target = installed / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(payload)
    return SimpleNamespace(webserver_root=root)


def _plan(tmp_path: Path, *, species: str = "human") -> AutoBuildPlan:
    local = tmp_path / "genome.fa"
    local.write_text(">genome\nACGT\n", encoding="utf-8")
    source = SourcePlanItem(
        "genome",
        "source__genome",
        "genome.fa",
        "FASTA",
        sha256=hashlib.sha256(local.read_bytes()).hexdigest(),
        destination="source/genome.fa",
        filenames=["genome.fa"],
        provider="local",
        local_source=str(local),
    )
    return AutoBuildPlan(
        "GlycoRNA-RT-stop-mapping",
        resolve_species(species),
        "GRCh38.p14",
        tmp_path / "output",
        [source],
    )


def _patch_transport(monkeypatch: pytest.MonkeyPatch, handler) -> None:
    real_client = httpx.Client
    monkeypatch.setattr(
        "glycornascout.autobuild.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(handler), **kwargs),
    )


def _entry(identifier: str, relative: str, payload: bytes, url: str) -> dict[str, str]:
    return {
        "id": identifier,
        "path": relative,
        "sha256": hashlib.sha256(payload).hexdigest(),
        "source_url": url,
    }


def test_fixed_method_sources_download_once_and_reuse_persistent_cache(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bundled = b">filter\nACGT\n"
    remote = b"dfam-method-source"
    entries = [
        _entry("bundled-filter", "bundled/filter.fa", bundled, "https://example.invalid/filter"),
        _entry(
            "dfam-human-consensus",
            "dfam-human-consensus/Dfam.embl.gz",
            remote,
            "https://example.invalid/Dfam.embl.gz",
        ),
    ]
    runtime = _runtime(tmp_path, entries, {"bundled/filter.fa": bundled})
    requests: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        requests.append(str(request.url))
        return httpx.Response(
            200,
            headers={"Content-Length": str(len(remote)), "ETag": '"dfam-1"'},
            content=remote,
        )

    _patch_transport(monkeypatch, handler)
    first = _plan(tmp_path)
    AutoBuildManager(runtime).download_plan(first)
    receipt = json.loads((first.output_dir / "source-download.json").read_text(encoding="utf-8"))
    assert receipt["method_sources"]["bundled-filter"]["status"] == "bundled"
    method = receipt["method_sources"]["dfam-human-consensus"]
    assert method["status"] == "downloaded"
    assert method["bytes"] == len(remote)
    assert method["sha256"] == hashlib.sha256(remote).hexdigest()
    cache_path = tmp_path / "method-cache" / entries[1]["path"]
    assert Path(method["cache_path"]) == cache_path
    assert cache_path.read_bytes() == remote

    second_output = tmp_path / "second-output"
    second = AutoBuildPlan(
        first.workflow, first.species, first.assembly, second_output, first.sources
    )
    AutoBuildManager(runtime).download_plan(second)
    receipt = json.loads((second.output_dir / "source-download.json").read_text(encoding="utf-8"))
    assert receipt["method_sources"]["dfam-human-consensus"]["status"] == "reused"
    assert requests == ["https://example.invalid/Dfam.embl.gz"]


def test_offline_missing_method_source_fails_before_output_or_network(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    remote = b"dfam-method-source"
    runtime = _runtime(
        tmp_path,
        [
            _entry(
                "dfam-human-consensus",
                "dfam-human-consensus/Dfam.embl.gz",
                remote,
                "https://example.invalid/Dfam.embl.gz",
            )
        ],
        {},
    )
    calls: list[str] = []

    def handler(request: httpx.Request) -> httpx.Response:
        calls.append(str(request.url))
        raise AssertionError("offline reference build attempted network access")

    _patch_transport(monkeypatch, handler)
    plan = _plan(tmp_path)
    with pytest.raises(
        ReferenceError,
        match="Required fixed method source is not cached for offline use: dfam-human-consensus",
    ):
        AutoBuildManager(runtime).download_plan(plan, allow_network=False)
    assert not plan.output_dir.exists()
    assert calls == []


def test_corrupt_method_source_cache_is_not_overwritten_without_overwrite(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    remote = b"dfam-method-source"
    relative = "dfam-human-consensus/Dfam.embl.gz"
    runtime = _runtime(
        tmp_path,
        [_entry("dfam-human-consensus", relative, remote, "https://example.invalid/Dfam")],
        {},
    )
    cache = tmp_path / "method-cache" / relative
    cache.parent.mkdir(parents=True)
    cache.write_bytes(b"corrupt")
    calls: list[str] = []
    _patch_transport(
        monkeypatch,
        lambda request: calls.append(str(request.url)) or httpx.Response(500),
    )
    plan = _plan(tmp_path)
    with pytest.raises(
        ReferenceError,
        match="Fixed method source cache differs from its pinned checksum",
    ):
        AutoBuildManager(runtime).download_plan(plan)
    assert cache.read_bytes() == b"corrupt"
    assert calls == []
    assert not plan.output_dir.exists()


def test_native_compiler_offline_method_source_never_calls_urlopen(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    compiler = (
        Path(__file__).resolve().parents[1]
        / "src/glycornascout/resources/native-runtime/web"
        / "glycoserver/source_compiler/compile_sources.py"
    )
    monkeypatch.syspath_prepend(str(compiler.parent))
    spec = importlib.util.spec_from_file_location("compile_sources_method_test", compiler)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    payload = b"dfam-method-source"
    relative = "dfam-human-consensus/Dfam.embl.gz"
    entry = _entry(
        "dfam-human-consensus",
        relative,
        payload,
        "https://example.invalid/Dfam.embl.gz",
    )
    installed = tmp_path / "installed"
    cache_root = tmp_path / "native-method-cache"

    def fail_urlopen(*args, **kwargs):
        raise AssertionError("offline native compilation attempted network access")

    monkeypatch.setattr(module.urllib.request, "urlopen", fail_urlopen)
    with pytest.raises(
        ValueError,
        match="Fixed method source is unavailable for offline compilation: dfam-human-consensus",
    ):
        module._method_source_file(
            entry,
            installed,
            allow_network=False,
            method_cache_root=cache_root,
        )
    assert not cache_root.exists()

    cached = cache_root / relative
    cached.parent.mkdir(parents=True)
    cached.write_bytes(payload)
    assert (
        module._method_source_file(
            entry,
            installed,
            allow_network=False,
            method_cache_root=cache_root,
        )
        == cached.resolve()
    )
