from __future__ import annotations

import copy
import importlib.util
import io
import json
import os
import subprocess
import sys
import tarfile
import tomllib
import zipfile
from pathlib import Path
from types import ModuleType
from typing import Any, cast

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / ".github/workflows"
WHEEL_NAME = "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"


def _package_version() -> str:
    payload = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    project = payload["project"]
    return str(project["version"])


def _script(name: str) -> ModuleType:
    path = ROOT / "scripts" / name
    module_name = path.stem.replace("-", "_")
    spec = importlib.util.spec_from_file_location(module_name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def _workflow(name: str) -> dict[str, Any]:
    payload = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    assert isinstance(payload, dict)
    return cast(dict[str, Any], payload)


def _commands(job: dict[str, Any]) -> dict[str, str]:
    return {
        str(step["name"]): str(step.get("run", ""))
        for step in job.get("steps", [])
        if isinstance(step, dict) and step.get("name") and step.get("run")
    }


def _python_heredoc(command: str, marker: str = "PY") -> str:
    lines = command.splitlines()
    start = next(
        (index + 1 for index, line in enumerate(lines) if line.rstrip().endswith(f"<<'{marker}'")),
        None,
    )
    assert start is not None, "Python heredoc was not found"
    end = next(
        (index for index in range(start, len(lines)) if lines[index].strip() == marker),
        None,
    )
    assert end is not None, "Python heredoc terminator was not found"
    return "\n".join(lines[start:end])


def _assert_pages_artifact_visibility_gate(job: dict[str, Any]) -> None:
    steps = [step for step in job.get("steps", []) if isinstance(step, dict) and step.get("name")]
    positions = {str(step["name"]): index for index, step in enumerate(steps)}
    assert (
        positions["Upload Pages artifact"]
        < positions["Wait for uploaded Pages artifact visibility"]
        < positions["Deploy GitHub Pages"]
    )
    upload = steps[positions["Upload Pages artifact"]]
    wait = steps[positions["Wait for uploaded Pages artifact visibility"]]
    assert upload.get("uses") == "actions/upload-pages-artifact@v3"
    assert upload.get("id") == "upload-pages"
    assert wait.get("run") == (
        'python scripts/wait-pages-artifact.py --artifact-id "${PAGES_ARTIFACT_ID}"'
    )
    assert wait.get("env") == {
        "GITHUB_TOKEN": "${{ github.token }}",
        "PAGES_ARTIFACT_ID": "${{ steps.upload-pages.outputs.artifact_id }}",
    }


def _write_release_fixture(
    root: Path,
    *,
    project_version: str = "0.1.0",
    metadata_version: str = "0.1.0",
    metadata_requires_python: str = ">=3.11,<3.14",
) -> Path:
    (root / "pyproject.toml").write_text(
        f'[project]\nname = "glycornascout"\nversion = "{project_version}"\n'
        'requires-python = ">=3.11,<3.14"\n',
        encoding="utf-8",
    )
    (root / "CHANGELOG.md").write_text(
        "## [0.1.0] - 2026-12-23\n\n### Added\n\n- Verified release assets.\n",
        encoding="utf-8",
    )
    dist = root / "dist"
    dist.mkdir(exist_ok=True)
    wheel = dist / f"glycornascout-{project_version}-py3-none-manylinux_2_39_x86_64.whl"
    metadata = (
        "Metadata-Version: 2.1\n"
        "Name: glycornascout\n"
        f"Version: {metadata_version}\n"
        f"Requires-Python: {metadata_requires_python}\n"
    ).encode()
    with zipfile.ZipFile(wheel, "w") as archive:
        archive.writestr(f"glycornascout-{project_version}.dist-info/METADATA", metadata)
    sdist = dist / f"glycornascout-{project_version}.tar.gz"
    with tarfile.open(sdist, "w:gz") as archive:
        member = tarfile.TarInfo(f"glycornascout-{project_version}/PKG-INFO")
        member.size = len(metadata)
        archive.addfile(member, io.BytesIO(metadata))
    return dist


def _git(repository: Path, *arguments: str) -> str:
    completed = subprocess.run(
        ("git", *arguments),
        cwd=repository,
        check=True,
        text=True,
        capture_output=True,
    )
    return completed.stdout.strip()


def _init_git_repository(repository: Path) -> str:
    repository.mkdir(parents=True, exist_ok=True)
    _git(repository, "init", "-q")
    _git(repository, "config", "user.name", "release test")
    _git(repository, "config", "user.email", "release-test@localhost")
    (repository / "README.md").write_text("release fixture\n", encoding="utf-8")
    _git(repository, "add", "README.md")
    _git(repository, "commit", "-qm", "release fixture")
    return _git(repository, "rev-parse", "HEAD")


def _release_assets(tmp_path: Path, *, source_commit: str = "a" * 40) -> Path:
    workspace = tmp_path / "workspace"
    workspace.mkdir(exist_ok=True)
    dist = _write_release_fixture(workspace)
    contracts = _script("verify-release-artifacts.py")
    artifacts = cast(list[Any], contracts.verify_artifact_set(dist))
    receipt = tmp_path / "release-receipt.json"
    contracts.write_receipt(receipt, artifacts, source_commit=source_commit)
    preparation = _script("prepare-github-release.py")
    output = tmp_path / "release-assets"
    preparation.prepare_release(
        root=workspace,
        dist=dist,
        receipt=receipt,
        tag="v0.1.0",
        source_commit=source_commit,
        output=output,
    )
    return output


def _tagged_release_assets(tmp_path: Path) -> tuple[Path, Path, str]:
    repository = tmp_path / "repository"
    source_commit = _init_git_repository(repository)
    _git(repository, "tag", "v0.1.0")
    dist = _write_release_fixture(repository)
    contracts = _script("verify-release-artifacts.py")
    artifacts = cast(list[Any], contracts.verify_artifact_set(dist))
    receipt = tmp_path / "release-receipt.json"
    contracts.write_receipt(receipt, artifacts, source_commit=source_commit)
    preparation = _script("prepare-github-release.py")
    assets = tmp_path / "release-assets"
    preparation.prepare_release(
        root=repository,
        dist=dist,
        receipt=receipt,
        tag="v0.1.0",
        source_commit=source_commit,
        output=assets,
    )
    return repository, assets, source_commit


def test_release_artifact_contract_binds_exact_bytes_to_fixed_version(tmp_path: Path) -> None:
    module = _script("verify-release-artifacts.py")
    dist = _write_release_fixture(tmp_path)
    receipt = tmp_path / "release-receipt.json"
    commit = "a" * 40

    artifacts = module.verify_artifact_set(dist)
    payload = module.write_receipt(receipt, artifacts, source_commit=commit)
    module.verify_receipt(receipt, artifacts, source_commit=commit)

    assert module.project_version(tmp_path) == "0.1.0"
    module.validate_tag("v0.1.0", "0.1.0")
    assert payload["package"] == "glycornascout"
    assert payload["version"] == "0.1.0"
    assert payload["python_requires"] == ">=3.11,<3.14"
    assert [item["kind"] for item in payload["artifacts"]] == ["wheel", "sdist"]

    wheel = dist / WHEEL_NAME
    with wheel.open("ab") as stream:
        stream.write(b"changed")
    changed_artifacts = module.verify_artifact_set(dist)
    with pytest.raises(module.ReleaseContractError, match="does not match"):
        module.verify_receipt(receipt, changed_artifacts)


def test_release_contract_accepts_build_normalized_requires_python(tmp_path: Path) -> None:
    module = _script("verify-release-artifacts.py")
    dist = _write_release_fixture(
        tmp_path,
        metadata_requires_python="<3.14,>=3.11",
    )

    artifacts = module.verify_artifact_set(dist)

    assert [item.kind for item in artifacts] == ["wheel", "sdist"]


@pytest.mark.parametrize(
    ("tag", "message"),
    [
        ("0.1.0", "release tag"),
        ("v0.2.0", "release tag"),
        ("v0.1.0rc1", "release tag"),
    ],
)
def test_release_contract_rejects_non_exact_tags(tag: str, message: str) -> None:
    module = _script("verify-release-artifacts.py")
    with pytest.raises(module.ReleaseContractError, match=message):
        module.validate_tag(tag, "0.1.0")


def test_release_contract_reads_project_version_and_rejects_metadata_or_python_drift(
    tmp_path: Path,
) -> None:
    module = _script("verify-release-artifacts.py")
    (tmp_path / "pyproject.toml").write_text(
        '[project]\nname = "glycornascout"\nversion = "0.2.0"\nrequires-python = ">=3.11,<3.14"\n',
        encoding="utf-8",
    )
    assert module.project_version(tmp_path) == "0.2.0"
    module.validate_tag("v0.2.0", "0.2.0")

    dist = _write_release_fixture(
        tmp_path,
        project_version="0.2.0",
        metadata_version="0.2.0",
    )
    artifacts = module.verify_artifact_set(dist)
    assert {artifact.filename for artifact in artifacts} == {
        "glycornascout-0.2.0-py3-none-manylinux_2_39_x86_64.whl",
        "glycornascout-0.2.0.tar.gz",
    }

    _write_release_fixture(
        tmp_path,
        project_version="0.2.0",
        metadata_version="0.2.1",
    )
    with pytest.raises(module.ReleaseContractError, match="metadata must be"):
        module.verify_artifact_set(tmp_path / "dist")

    (tmp_path / "pyproject.toml").write_text(
        '[project]\nname = "glycornascout"\nversion = "0.2.0"\nrequires-python = ">=3.12,<3.14"\n',
        encoding="utf-8",
    )
    with pytest.raises(module.ReleaseContractError, match=r"requires-python"):
        module.project_version(tmp_path)


def test_prepare_github_release_materializes_exact_assets_and_notes(tmp_path: Path) -> None:
    assets = _release_assets(tmp_path)
    expected = {
        WHEEL_NAME,
        "glycornascout-0.1.0.tar.gz",
        "glycornascout-0.1.0-SHA256SUMS",
        "glycornascout-0.1.0-release-receipt.json",
        "RELEASE_NOTES.md",
    }
    assert {path.name for path in assets.iterdir() if path.is_file()} == expected
    sums = (assets / "glycornascout-0.1.0-SHA256SUMS").read_text(encoding="ascii")
    for filename in (WHEEL_NAME, "glycornascout-0.1.0.tar.gz"):
        assert f"  {filename}\n" in sums
    notes = (assets / "RELEASE_NOTES.md").read_text(encoding="utf-8")
    assert "GitHub Releases is the official package distribution channel" in notes
    assert "PyPI, TestPyPI, and Bioconda are not publication targets" in notes
    assert "sha256sum -c glycornascout-0.1.0-SHA256SUMS" in notes
    assert "python -m pip install glycornascout" not in notes
    assert "python -m pip install ./" + WHEEL_NAME in notes

    preparation = _script("prepare-github-release.py")
    with pytest.raises(FileExistsError, match="already exists"):
        preparation.prepare_release(
            root=tmp_path / "workspace",
            dist=tmp_path / "workspace" / "dist",
            receipt=tmp_path / "release-receipt.json",
            tag="v0.1.0",
            source_commit="a" * 40,
            output=assets,
        )


def test_release_asset_validation_rejects_duplicate_checksum_entries(tmp_path: Path) -> None:
    assets = _release_assets(tmp_path)
    publication = _script("publish-github-release.py")
    sums_path = assets / "glycornascout-0.1.0-SHA256SUMS"
    lines = sums_path.read_text(encoding="ascii").splitlines()
    sums_path.write_text("\n".join([*lines, lines[0]]) + "\n", encoding="ascii")
    with pytest.raises(publication.GitHubReleasePublicationError, match="duplicate SHA256SUMS"):
        publication.validate_release_assets(
            assets,
            tag="v0.1.0",
            source_commit="a" * 40,
        )


def test_release_validation_only_checks_exact_assets_without_github_calls(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository, assets, source_commit = _tagged_release_assets(tmp_path)
    module = _script("publish-github-release.py")
    monkeypatch.setattr(module, "_enforce_distribution_contract", lambda root, assets: None)

    def unexpected_gh(*args: object, **kwargs: object) -> str:
        del args, kwargs
        raise AssertionError("--validate-only must not call gh")

    monkeypatch.setattr(module, "_run_gh", unexpected_gh)
    arguments = [
        "--root",
        str(repository),
        "--assets",
        str(assets),
        "--tag",
        "v0.1.0",
        "--source-commit",
        source_commit,
        "--repository",
        "QuaSiMoDooooo/glycornascout",
        "--validate-only",
    ]
    assert module.main(arguments) == 0

    (assets / WHEEL_NAME).write_bytes(b"tampered")
    assert module.main(arguments) == 1


def test_pages_release_dispatch_uses_unique_commit_and_waits_for_terminal_state() -> None:
    module = _script("dispatch-pages-release.py")
    head_sha = "a" * 40
    responses = iter(
        [
            {},
            {
                "workflow_runs": [
                    {
                        "id": 321,
                        "head_sha": head_sha,
                        "event": "workflow_dispatch",
                    }
                ]
            },
            {
                "id": 321,
                "status": "in_progress",
                "conclusion": None,
                "html_url": "https://github.example/run/321",
            },
            {
                "id": 321,
                "status": "completed",
                "conclusion": "success",
                "html_url": "https://github.example/run/321",
            },
        ]
    )
    calls: list[tuple[str, str, dict[str, Any]]] = []

    def request(method: str, url: str, **kwargs: Any) -> dict[str, Any]:
        calls.append((method, url, kwargs))
        return next(responses)

    run = module.dispatch_and_wait(
        repository="QuaSiMoDooooo/glycornascout",
        workflow="docs.yml",
        ref="release/pages",
        release_tag="v0.1.1",
        head_sha=head_sha,
        token="not-a-real-token",
        timeout_seconds=100,
        poll_interval_seconds=1,
        request=request,
        sleep=lambda _: None,
        monotonic=lambda: 0,
    )

    assert run["id"] == 321
    assert calls[0][0] == "POST"
    assert calls[0][1].endswith("/actions/workflows/docs.yml/dispatches")
    assert calls[0][2]["payload"] == {
        "ref": "release/pages",
        "inputs": {"release_tag": "v0.1.1"},
    }
    assert "event=workflow_dispatch" in calls[1][1]
    assert "branch=release%2Fpages" in calls[1][1]

    failed_responses = iter(
        [
            {},
            {
                "workflow_runs": [
                    {
                        "id": 322,
                        "head_sha": head_sha,
                        "event": "workflow_dispatch",
                    }
                ]
            },
            {
                "id": 322,
                "status": "completed",
                "conclusion": "failure",
                "html_url": "https://github.example/run/322",
            },
        ]
    )

    def failed_request(method: str, url: str, **kwargs: Any) -> dict[str, Any]:
        del method, url, kwargs
        return next(failed_responses)

    with pytest.raises(module.PagesWorkflowDispatchError, match="completed with 'failure'"):
        module.dispatch_and_wait(
            repository="QuaSiMoDooooo/glycornascout",
            workflow="docs.yml",
            ref="release/pages",
            release_tag="v0.1.1",
            head_sha=head_sha,
            token="not-a-real-token",
            timeout_seconds=100,
            poll_interval_seconds=1,
            request=failed_request,
            sleep=lambda _: None,
            monotonic=lambda: 0,
        )


def test_public_pages_verification_waits_for_exact_artifact_bytes(tmp_path: Path) -> None:
    module = _script("verify-public-pages.py")
    artifact = tmp_path / "artifact"
    artifact.mkdir()
    (artifact / "index.html").write_text("root", encoding="utf-8")
    (artifact / "versions.json").write_text(
        json.dumps(
            [
                {"version": "dev", "title": "dev", "aliases": []},
                {"version": "0.1.1", "title": "0.1.1", "aliases": ["latest"]},
            ]
        ),
        encoding="utf-8",
    )
    for channel in ("dev", "0.1.1", "latest"):
        for relative in (
            "index.html",
            "zh/index.html",
            "installation/index.html",
            "zh/installation/index.html",
            "reference-auto-build/index.html",
            "zh/reference-auto-build/index.html",
            "workflows/general-pipeline/index.html",
            "zh/workflows/general-pipeline/index.html",
        ):
            path = artifact / channel / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"{channel}/{relative}", encoding="utf-8")

    expected = {
        relative: (artifact / relative).read_bytes()
        for relative in module.verification_paths(artifact)
    }

    def fetch(url: str) -> bytes:
        if "probe=1" in url:
            return b"stale deployment"
        relative = url.split("?", 1)[0].split("/glycornascout/", 1)[1]
        return expected[relative]

    result = module.verify_public_pages(
        artifact=artifact,
        site_url="https://example.test/glycornascout/",
        deployment_id="run-1",
        timeout_seconds=30,
        poll_interval_seconds=1,
        fetch=fetch,
        sleep=lambda _: None,
        monotonic=lambda: 0,
    )
    assert result["probes"] == 2
    assert result["paths"] == len(expected)

    clock = iter([0.0, 0.0, 31.0])
    with pytest.raises(
        module.PublicPagesVerificationError,
        match=r"within 30 seconds: versions\.json",
    ):
        module.verify_public_pages(
            artifact=artifact,
            site_url="https://example.test/glycornascout/",
            deployment_id="run-2",
            timeout_seconds=30,
            poll_interval_seconds=1,
            fetch=lambda _: b"stale deployment",
            sleep=lambda _: None,
            monotonic=lambda: next(clock),
        )


class _FakeGitHubReleaseService:
    def __init__(
        self,
        assets: Path,
        *,
        tag: str,
        draft: bool | None,
        present: set[str] | None = None,
        corrupt: set[str] | None = None,
        extra: dict[str, bytes] | None = None,
    ) -> None:
        self.assets = assets
        self.tag = tag
        self.expected_names = {path.name for path in assets.iterdir() if path.is_file()}
        selected = (
            self.expected_names if present is None and draft is not None else present or set()
        )
        self.remote = {
            name: (assets / name).read_bytes() for name in selected if name in self.expected_names
        }
        for name in corrupt or set():
            self.remote[name] = b"corrupted remote bytes"
        self.remote.update(extra or {})
        self.state: dict[str, Any] | None = None
        if draft is not None:
            self.state = {"tag_name": tag, "draft": draft, "assets": []}
            self._sync_assets()
        self.events: list[str] = []

    def _sync_assets(self) -> None:
        assert self.state is not None
        self.state["assets"] = [
            {"name": name, "url": f"fake://{name}"} for name in sorted(self.remote)
        ]

    def run_gh(self, arguments: list[str], *, cwd: Path | None = None) -> str:
        del cwd
        assert "--clobber" not in arguments
        if arguments[:2] == ["release", "create"]:
            assert "--draft" in arguments
            self.events.append("create-draft")
            self.state = {"tag_name": self.tag, "draft": True, "assets": []}
            self.remote = {}
            self._sync_assets()
            return ""
        if arguments[:2] == ["release", "upload"]:
            assert self.state is not None and self.state["draft"] is True
            assert arguments[2] == self.tag
            repository_flag = arguments.index("--repo")
            uploaded = arguments[3:repository_flag]
            for filename in uploaded:
                name = Path(filename).name
                assert name in self.expected_names
                assert name not in self.remote
                self.remote[name] = Path(filename).read_bytes()
                self.events.append(f"upload:{name}")
            self._sync_assets()
            return ""
        if arguments[:2] == ["release", "edit"]:
            assert "--draft=false" in arguments
            assert self.state is not None and self.state["draft"] is True
            self.events.append("publish")
            self.state["draft"] = False
            return ""
        raise AssertionError(f"unexpected gh call: {arguments}")

    def release_state(self, repository: str, tag: str) -> dict[str, Any] | None:
        del repository
        assert tag == self.tag
        return None if self.state is None else cast(dict[str, Any], copy.deepcopy(self.state))

    def download(self, api_url: str, destination: Path) -> None:
        assert api_url.startswith("fake://")
        name = api_url.removeprefix("fake://")
        assert name in self.remote
        destination.write_bytes(self.remote[name])
        self.events.append(f"verify:{name}")

    def install(self, monkeypatch: pytest.MonkeyPatch, module: ModuleType) -> None:
        monkeypatch.setattr(module, "_enforce_distribution_contract", lambda root, assets: None)
        monkeypatch.setattr(module, "_run_gh", self.run_gh)
        monkeypatch.setattr(module, "_release_state", self.release_state)
        monkeypatch.setattr(module, "_download_asset", self.download)


def test_release_publication_verifies_complete_draft_before_publication(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository, assets, source_commit = _tagged_release_assets(tmp_path)
    expected_names = {path.name for path in assets.iterdir() if path.is_file()}
    module = _script("publish-github-release.py")
    fake = _FakeGitHubReleaseService(assets, tag="v0.1.0", draft=None)
    fake.install(monkeypatch, module)

    result = module.publish_release(
        assets=assets,
        tag="v0.1.0",
        source_commit=source_commit,
        repository="QuaSiMoDooooo/glycornascout",
        root=repository,
    )

    assert result["reused_published"] is False
    assert fake.state is not None and fake.state["draft"] is False
    assert {event.split(":", 1)[1] for event in fake.events if event.startswith("upload:")} == (
        expected_names
    )
    publish_index = fake.events.index("publish")
    verified_before_publish = {
        event.split(":", 1)[1]
        for event in fake.events[:publish_index]
        if event.startswith("verify:")
    }
    assert verified_before_publish == expected_names
    assert "create-draft" in fake.events[:publish_index]
    assert all("clobber" not in event for event in fake.events)


def test_release_publication_reuses_only_identical_published_assets(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository, assets, source_commit = _tagged_release_assets(tmp_path)
    expected_names = {path.name for path in assets.iterdir() if path.is_file()}
    module = _script("publish-github-release.py")
    fake = _FakeGitHubReleaseService(
        assets,
        tag="v0.1.0",
        draft=False,
        present=expected_names,
    )
    fake.install(monkeypatch, module)

    result = module.publish_release(
        assets=assets,
        tag="v0.1.0",
        source_commit=source_commit,
        repository="QuaSiMoDooooo/glycornascout",
        root=repository,
    )

    assert result["reused_published"] is True
    assert not any(event in {"create-draft", "publish"} for event in fake.events)
    assert not any(event.startswith("upload:") for event in fake.events)
    assert {event.split(":", 1)[1] for event in fake.events if event.startswith("verify:")} == (
        expected_names
    )


def test_release_publication_rejects_a_changed_published_asset_without_overwriting(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository, assets, source_commit = _tagged_release_assets(tmp_path)
    expected_names = {path.name for path in assets.iterdir() if path.is_file()}
    module = _script("publish-github-release.py")
    fake = _FakeGitHubReleaseService(
        assets,
        tag="v0.1.0",
        draft=False,
        present=expected_names,
        corrupt={WHEEL_NAME},
    )
    fake.install(monkeypatch, module)

    with pytest.raises(module.GitHubReleasePublicationError, match="remote asset digest differs"):
        module.publish_release(
            assets=assets,
            tag="v0.1.0",
            source_commit=source_commit,
            repository="QuaSiMoDooooo/glycornascout",
            root=repository,
        )

    assert "publish" not in fake.events
    assert not any(event.startswith("upload:") for event in fake.events)
    assert fake.remote[WHEEL_NAME] == b"corrupted remote bytes"


def test_release_publication_resumes_a_partial_draft_without_reuploading_verified_assets(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository, assets, source_commit = _tagged_release_assets(tmp_path)
    expected_names = {path.name for path in assets.iterdir() if path.is_file()}
    present = set(sorted(expected_names)[:3])
    module = _script("publish-github-release.py")
    fake = _FakeGitHubReleaseService(assets, tag="v0.1.0", draft=True, present=present)
    fake.install(monkeypatch, module)

    result = module.publish_release(
        assets=assets,
        tag="v0.1.0",
        source_commit=source_commit,
        repository="QuaSiMoDooooo/glycornascout",
        root=repository,
    )

    assert result["reused_published"] is False
    uploaded = {event.split(":", 1)[1] for event in fake.events if event.startswith("upload:")}
    assert uploaded == expected_names - present
    assert "create-draft" not in fake.events
    assert fake.state is not None and fake.state["draft"] is False


def test_release_publication_blocks_a_draft_with_unexpected_assets(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository, assets, source_commit = _tagged_release_assets(tmp_path)
    module = _script("publish-github-release.py")
    fake = _FakeGitHubReleaseService(
        assets,
        tag="v0.1.0",
        draft=True,
        present={WHEEL_NAME},
        extra={"unexpected.bin": b"extra"},
    )
    fake.install(monkeypatch, module)

    with pytest.raises(module.GitHubReleasePublicationError, match="unexpected assets"):
        module.publish_release(
            assets=assets,
            tag="v0.1.0",
            source_commit=source_commit,
            repository="QuaSiMoDooooo/glycornascout",
            root=repository,
        )
    assert "publish" not in fake.events
    assert not any(event.startswith("upload:") for event in fake.events)


def test_release_publication_requires_git_tag_to_point_to_the_receipt_commit(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    repository = tmp_path / "repository"
    actual_commit = _init_git_repository(repository)
    _git(repository, "tag", "v0.1.0")
    assert actual_commit != "b" * 40
    dist = _write_release_fixture(repository)
    contracts = _script("verify-release-artifacts.py")
    artifacts = cast(list[Any], contracts.verify_artifact_set(dist))
    receipt = tmp_path / "release-receipt.json"
    contracts.write_receipt(receipt, artifacts, source_commit="b" * 40)
    preparation = _script("prepare-github-release.py")
    assets = tmp_path / "release-assets"
    preparation.prepare_release(
        root=repository,
        dist=dist,
        receipt=receipt,
        tag="v0.1.0",
        source_commit="b" * 40,
        output=assets,
    )
    module = _script("publish-github-release.py")
    fake = _FakeGitHubReleaseService(assets, tag="v0.1.0", draft=None)
    fake.install(monkeypatch, module)

    with pytest.raises(module.GitHubReleasePublicationError, match="does not resolve"):
        module.publish_release(
            assets=assets,
            tag="v0.1.0",
            source_commit="b" * 40,
            repository="QuaSiMoDooooo/glycornascout",
            root=repository,
        )
    assert fake.events == []


def _write_pages_export_fixture(repository: Path) -> None:
    repository.mkdir()
    (repository / "index.html").write_text("documentation index", encoding="utf-8")
    (repository / "versions.json").write_text(
        json.dumps(
            [
                {"version": "dev", "title": "dev", "aliases": []},
                {"version": "0.1.0", "title": "0.1.0", "aliases": ["latest"]},
            ]
        ),
        encoding="utf-8",
    )
    for channel in ("dev", "0.1.0", "latest"):
        for relative in (f"{channel}/index.html", f"{channel}/zh/index.html"):
            path = repository / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"{relative} fixture", encoding="utf-8")


def test_pages_export_rejects_traversal_and_materializes_a_clean_tree(tmp_path: Path) -> None:
    module = _script("export-pages-site.py")
    malicious = io.BytesIO()
    with tarfile.open(fileobj=malicious, mode="w") as archive:
        payload = b"escape"
        member = tarfile.TarInfo("../escape")
        member.size = len(payload)
        archive.addfile(member, io.BytesIO(payload))
    with pytest.raises(module.PagesExportError, match="unsafe archive member"):
        module.extract_archive(malicious.getvalue(), tmp_path / "unsafe")

    repository = tmp_path / "repository"
    _write_pages_export_fixture(repository)
    subprocess.run(("git", "init", "-q"), cwd=repository, check=True)
    subprocess.run(("git", "config", "user.name", "release test"), cwd=repository, check=True)
    subprocess.run(
        ("git", "config", "user.email", "release-test@localhost"),
        cwd=repository,
        check=True,
    )
    subprocess.run(("git", "add", "."), cwd=repository, check=True)
    subprocess.run(("git", "commit", "-qm", "pages"), cwd=repository, check=True)

    output = repository / ".pages-artifact"
    module.export_ref("HEAD", output, root=repository)
    assert (output / "index.html").is_file()
    assert (output / "latest/zh/index.html").is_file()
    assert (output / ".nojekyll").is_file()
    assert not (output / ".git").exists()
    with pytest.raises(module.PagesExportError, match="must stay inside"):
        module.export_ref("HEAD", tmp_path / "outside", root=repository)


def test_pages_export_uses_the_exact_published_revision(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("export-pages-site.py")
    repository = tmp_path / "repository"
    _write_pages_export_fixture(repository)
    subprocess.run(("git", "init", "-q"), cwd=repository, check=True)
    subprocess.run(("git", "config", "user.name", "release test"), cwd=repository, check=True)
    subprocess.run(
        ("git", "config", "user.email", "release-test@localhost"),
        cwd=repository,
        check=True,
    )
    subprocess.run(("git", "add", "."), cwd=repository, check=True)
    subprocess.run(("git", "commit", "-qm", "initial pages"), cwd=repository, check=True)

    (repository / "dev/index.html").write_text("exact published revision", encoding="utf-8")
    subprocess.run(("git", "add", "dev/index.html"), cwd=repository, check=True)
    subprocess.run(("git", "commit", "-qm", "new published revision"), cwd=repository, check=True)
    revision = _git(repository, "rev-parse", "HEAD")

    output = repository / ".pages-artifact"
    monkeypatch.setattr(module, "ROOT", repository)

    assert module.main(["--revision", revision, "--output", str(output)]) == 0
    assert (output / "dev/index.html").read_text(encoding="utf-8") == "exact published revision"


def test_publish_workflow_removes_pypi_paths_and_isolates_release_writes() -> None:
    publish = _workflow("publish.yml")
    assert publish["permissions"] == {"contents": "read"}
    jobs = publish["jobs"]
    assert set(jobs) == {"build", "release-gate", "publish-release", "docs-release"}
    assert jobs["build"].get("permissions") is None
    assert jobs["release-gate"].get("permissions") is None
    release_job = jobs["publish-release"]
    assert release_job["permissions"] == {"contents": "write"}
    assert release_job["environment"] == "release"
    assert release_job["needs"] == ["build", "release-gate"]
    release_commands = _commands(release_job)
    assert (
        "scripts/publish-github-release.py" in release_commands["Publish verified GitHub Release"]
    )
    assert "--clobber" not in "\n".join(release_commands.values())
    assert "gh release" not in "\n".join(release_commands.values())
    assert (
        "check-release-distribution.py --mode publish"
        in (release_commands["Enforce third-party distribution decisions"])
    )

    docs_job = jobs["docs-release"]
    assert docs_job["needs"] == ["build", "release-gate", "publish-release"]
    assert docs_job["permissions"] == {
        "actions": "write",
        "contents": "write",
    }
    assert "environment" not in docs_job
    docs_commands = _commands(docs_job)
    assert not any("publish-github-release.py" in value for value in docs_commands.values())
    assert not any("gh release" in value for value in docs_commands.values())
    assert not any("prepare-pages-transaction.py" in value for value in docs_commands.values())
    assert not any(
        str(step.get("uses", "")).startswith("actions/deploy-pages")
        for step in docs_job["steps"]
        if isinstance(step, dict)
    )
    assert (
        "scripts/dispatch-pages-release.py"
        in docs_commands["Dispatch and await stable Documentation workflow"]
    )

    for path in WORKFLOWS.glob("*.yml"):
        text = path.read_text(encoding="utf-8").casefold()
        for forbidden in (
            "gh-action-pypi-publish",
            "twine upload",
            "files.pythonhosted.org",
            "test.pypi.org",
            "bioconda",
            "update-conda-recipe",
        ):
            assert forbidden not in text, (path.name, forbidden)
    assert not (WORKFLOWS / "stable-docs.yml").exists()


def test_public_distribution_excludes_bioconda_and_other_package_channels() -> None:
    assert not (ROOT / "recipes/meta.yaml").exists()
    assert not (ROOT / "scripts/update-conda-recipe.py").exists()
    for relative in ("README.md", "docs/installation.md", "docs/installation.zh.md"):
        text = (ROOT / relative).read_text(encoding="utf-8").casefold()
        assert "bioconda" not in text, relative
        assert "pip install glycornascout" not in text, relative
    for relative in ("docs/release.md", "docs/release.zh.md"):
        text = (ROOT / relative).read_text(encoding="utf-8")
        assert "Bioconda" in text, relative
        assert "pending" not in text.casefold(), relative
        assert "待处理" not in text, relative


def test_ci_and_publish_run_the_root_format_gate() -> None:
    ci = _workflow("ci.yml")
    quality = _commands(ci["jobs"]["quality"])
    assert quality["Ruff lint"] == "ruff check ."
    assert quality["Ruff format"] == "ruff format --check ."
    assert "check-web-authority-contract.py" in quality["Web science contracts"]

    publish = _workflow("publish.yml")
    validation = _commands(publish["jobs"]["build"])
    assert "ruff check ." in validation["Validate"]
    assert "ruff format --check ." in validation["Validate"]
    assert "verify-release-artifacts.py --tag" in validation["Validate exact tag and version"]


def test_shared_wheel_gate_seals_the_only_artifact_set_used_by_publish() -> None:
    gate = _workflow("wheel-gate.yml")
    assert set(gate["jobs"]) == {"verify", "seal"}
    seal_steps = gate["jobs"]["seal"]["steps"]
    names = {step.get("name") for step in seal_steps if isinstance(step, dict)}
    assert "Create receipt from the exact verified bytes" in names
    uploads = [
        step
        for step in seal_steps
        if isinstance(step, dict)
        and str(step.get("uses", "")).startswith("actions/upload-artifact")
    ]
    uploaded_names = {step["with"]["name"] for step in uploads}
    assert uploaded_names == {"verified-dist", "release-receipt"}

    ci = _workflow("ci.yml")
    assert ci["jobs"]["release-gate"]["uses"] == "./.github/workflows/wheel-gate.yml"
    publish = _workflow("publish.yml")
    release_job = publish["jobs"]["publish-release"]
    assert set(release_job["needs"]) == {"build", "release-gate"}
    release_steps = release_job["steps"]
    downloads = {
        step["with"]["name"]
        for step in release_steps
        if isinstance(step, dict)
        and str(step.get("uses", "")).startswith("actions/download-artifact")
    }
    assert downloads == {"verified-dist", "release-receipt"}
    assert not any(
        isinstance(step, dict) and "python -m build" in str(step.get("run", ""))
        for step in release_steps
    )


def test_shared_wheel_gate_builds_docs_before_i18n_verification() -> None:
    gate = _workflow("wheel-gate.yml")
    verify_steps = [
        step
        for step in gate["jobs"]["verify"]["steps"]
        if isinstance(step, dict) and step.get("name")
    ]
    positions = {step["name"]: index for index, step in enumerate(verify_steps)}
    assert (
        positions["Build strict documentation"] < positions["Verify checked-in release contracts"]
    )
    commands = _commands(gate["jobs"]["verify"])
    assert commands["Build strict documentation"] == "python -m mkdocs build --strict"
    contracts = commands["Verify checked-in release contracts"]
    assert "python scripts/verify-docs-i18n.py" in contracts
    assert "python scripts/verify-versioned-docs.py" in contracts
    assert "python -m mkdocs build --strict" not in contracts


def test_wheel_gate_smoke_executes_public_contract_against_installed_catalog(
    tmp_path: Path,
) -> None:
    from glycornascout.catalog import GENERAL_PIPELINE, WORKFLOWS

    gate = _workflow("wheel-gate.yml")
    smoke = _commands(gate["jobs"]["verify"])["Wheel CLI and Python API smoke"]
    assert "/tmp/glycornascout-wheel/bin/glycornascout catalog --json > catalog.json" in smoke
    script = _python_heredoc(smoke)
    assert "len(client.workflows()) == 12" not in script
    assert "len(catalog) == 12" not in script

    catalog_path = tmp_path / "catalog.json"
    catalog = [item.as_dict() for item in WORKFLOWS]
    catalog_path.write_text(json.dumps(catalog), encoding="utf-8")
    environment = os.environ.copy()
    environment["GLYCORNASCOUT_HOME"] = str(tmp_path / "runtime-cache")
    environment["GLYCORNASCOUT_TOOL_PREFIX"] = str(tmp_path / "tool-prefix")
    environment["GLYCORNASCOUT_SMOKE_INSTALL_ROOT"] = str(ROOT / "src")
    environment["PYTHONNOUSERSITE"] = "1"
    environment["PYTHONPATH"] = str(ROOT / "src")

    completed = subprocess.run(
        [sys.executable, "-c", script],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert "workflows=13 native_adapters=12 reference_combinations=84" in completed.stdout

    stale_catalog = [item for item in catalog if item["public_id"] != GENERAL_PIPELINE]
    catalog_path.write_text(json.dumps(stale_catalog), encoding="utf-8")
    stale = subprocess.run(
        [sys.executable, "-c", script],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )
    assert stale.returncode != 0
    assert "installed CLI catalog must expose the 13 public workflows" in stale.stderr


def test_pages_workflows_validate_before_official_artifact_deployment() -> None:
    docs = _workflow("docs.yml")
    assert docs["permissions"] == {
        "actions": "write",
        "contents": "write",
        "pages": "write",
        "id-token": "write",
    }
    assert docs["concurrency"] == {"group": "docs-gh-pages", "cancel-in-progress": False}
    docs_job = docs["jobs"]["docs"]
    docs_steps = [step for step in docs_job["steps"] if isinstance(step, dict) and step.get("name")]
    positions = {step["name"]: index for index, step in enumerate(docs_steps)}
    assert (
        positions["Verify versioned documentation build"]
        < positions["Assemble and publish one verified development Pages transaction"]
    )
    assert (
        positions["Assemble and publish one verified development Pages transaction"]
        < positions["Export Mike data branch as a Pages artifact"]
    )
    assert (
        positions["Export Mike data branch as a Pages artifact"]
        < positions["Prune stale Pages artifacts from earlier attempts"]
    )
    assert (
        positions["Prune stale Pages artifacts from earlier attempts"]
        < positions["Upload Pages artifact"]
    )
    assert (
        positions["Upload Pages artifact"]
        < positions["Wait for uploaded Pages artifact visibility"]
        < positions["Deploy GitHub Pages"]
    )
    assert (
        positions["Deploy GitHub Pages"]
        < positions["Verify deployed Pages site matches exported artifact"]
    )
    _assert_pages_artifact_visibility_gate(docs_job)
    docs_commands = _commands(docs_job)
    stable_context = docs_commands["Verify dispatched stable release context"]
    assert "scripts/publish-github-release.py" in stable_context
    assert 'git merge-base --is-ancestor "${RELEASE_COMMIT}" HEAD' in stable_context
    assert 'git diff --name-only "${RELEASE_COMMIT}" HEAD' in stable_context
    assert "outside the approved docs-only overlay" in stable_context
    assert "git rev-parse HEAD^{tree}" not in stable_context
    for path in (
        ".github/workflows/docs.yml",
        "mkdocs.yml",
        "overrides/sitemap.xml",
        "scripts/verify-docs-i18n.py",
        "scripts/verify-versioned-docs.py",
        "scripts/verify-public-pages.py",
        "docs/index.md",
        "docs/index.zh.md",
        "docs/installation.md",
        "docs/installation.zh.md",
        "docs/python-api.md",
        "docs/python-api.zh.md",
        "docs/tools.md",
        "docs/tools.zh.md",
        "docs/troubleshooting.md",
        "docs/troubleshooting.zh.md",
        "docs/tutorials/glycorna-rt-stop-mapping.md",
        "docs/tutorials/glycorna-rt-stop-mapping.zh.md",
        "docs/tutorials/wga-glycorna-profiling.md",
        "docs/tutorials/wga-glycorna-profiling.zh.md",
    ):
        assert path in stable_context
    assert "--validate-only" in stable_context
    assert (
        positions["Verify dispatched stable release context"]
        < positions["Assemble and publish one verified release Pages transaction"]
    )
    transaction = docs_commands["Assemble and publish one verified development Pages transaction"]
    assert "scripts/prepare-pages-transaction.py" in transaction
    assert "--mode dev" in transaction
    assert "--dist" not in transaction
    stable_transaction = docs_commands[
        "Assemble and publish one verified release Pages transaction"
    ]
    assert "scripts/prepare-pages-transaction.py" in stable_transaction
    assert "--mode stable" in stable_transaction
    assert '--source-commit "${RELEASE_COMMIT}"' in stable_transaction
    uses = {step.get("uses") for step in docs_steps}
    assert {
        "actions/configure-pages@v5",
        "actions/upload-pages-artifact@v3",
        "actions/deploy-pages@v4",
    } <= uses
    prune = next(
        step
        for step in docs_steps
        if step.get("name") == "Prune stale Pages artifacts from earlier attempts"
    )
    assert prune["run"] == "python scripts/prune-pages-artifacts.py"
    assert prune["env"]["GITHUB_TOKEN"] == "${{ github.token }}"

    publish = _workflow("publish.yml")
    release_job = publish["jobs"]["docs-release"]
    assert {"build", "release-gate", "publish-release"} <= set(release_job["needs"])
    release_commands = _commands(release_job)
    dispatch = release_commands["Dispatch and await stable Documentation workflow"]
    assert "scripts/dispatch-pages-release.py" in dispatch
    assert "--ref release/pages" in dispatch
    assert '--release-tag "${RELEASE_TAG}"' in dispatch
    assert '--head-sha "${PAGES_DISPATCH_COMMIT}"' in dispatch
    assert all("mike deploy" not in command for command in release_commands.values())
    assert all(
        "deploy-pages" not in str(step.get("uses", ""))
        for step in release_job["steps"]
        if isinstance(step, dict)
    )
    assert release_job["permissions"] == {"actions": "write", "contents": "write"}


def test_pages_artifact_prune_removes_rerun_duplicates(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("prune-pages-artifacts.py")
    listings = iter(
        [
            [
                {"id": 11, "name": "github-pages"},
                {"id": 12, "name": "github-pages"},
                {"id": 13, "name": "verified-dist"},
            ],
            [{"id": 13, "name": "verified-dist"}],
        ]
    )
    deleted: list[int] = []

    monkeypatch.setattr(module, "list_artifacts", lambda **kwargs: next(listings))
    monkeypatch.setattr(
        module,
        "delete_artifact",
        lambda **kwargs: deleted.append(kwargs["artifact_id"]),
    )
    monkeypatch.setattr(module.time, "sleep", lambda seconds: None)

    assert module.prune_artifact_name(
        repository="owner/repository",
        run_id="123",
        token="token",
    ) == [11, 12]
    assert deleted == [11, 12]


def test_pages_artifact_prune_fails_closed_when_duplicate_persists(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("prune-pages-artifacts.py")
    monkeypatch.setattr(
        module,
        "list_artifacts",
        lambda **kwargs: [{"id": 11, "name": "github-pages"}],
    )
    monkeypatch.setattr(module, "delete_artifact", lambda **kwargs: None)
    monkeypatch.setattr(module.time, "sleep", lambda seconds: None)

    with pytest.raises(module.PagesArtifactPruneError, match="still exists"):
        module.prune_artifact_name(
            repository="owner/repository",
            run_id="123",
            token="token",
            max_attempts=2,
        )


def test_pages_artifact_waits_until_exact_upload_becomes_visible(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("wait-pages-artifact.py")
    listings = iter(
        [
            [],
            [{"id": 21, "name": "verified-dist"}],
            [
                {
                    "id": 31,
                    "name": "github-pages",
                    "expired": False,
                    "workflow_run": {"id": 123},
                }
            ],
        ]
    )
    sleeps: list[float] = []
    monkeypatch.setattr(module, "list_artifacts", lambda **kwargs: next(listings))
    monkeypatch.setattr(module.time, "sleep", sleeps.append)

    artifact = module.wait_for_pages_artifact(
        repository="owner/repository",
        run_id="123",
        artifact_id=31,
        token="token",
        max_attempts=3,
        poll_interval_seconds=0.25,
    )

    assert artifact["id"] == 31
    assert sleeps == [0.25, 0.25]


def test_pages_artifact_visibility_check_times_out_with_id(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("wait-pages-artifact.py")
    monkeypatch.setattr(module, "list_artifacts", lambda **kwargs: [])
    monkeypatch.setattr(module.time, "sleep", lambda seconds: None)

    with pytest.raises(module.PagesArtifactVisibilityError, match="id 31"):
        module.wait_for_pages_artifact(
            repository="owner/repository",
            run_id="123",
            artifact_id=31,
            token="token",
            max_attempts=2,
        )


def test_pages_artifact_visibility_rejects_duplicates(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("wait-pages-artifact.py")
    monkeypatch.setattr(
        module,
        "list_artifacts",
        lambda **kwargs: [
            {
                "id": 31,
                "name": "github-pages",
                "expired": False,
                "workflow_run": {"id": 123},
            },
            {
                "id": 32,
                "name": "github-pages",
                "expired": False,
                "workflow_run": {"id": 123},
            },
        ],
    )

    with pytest.raises(module.PagesArtifactVisibilityError, match="duplicated"):
        module.wait_for_pages_artifact(
            repository="owner/repository",
            run_id="123",
            artifact_id=31,
            token="token",
        )


@pytest.mark.parametrize(
    ("artifact", "message"),
    [
        (
            {
                "id": 32,
                "name": "github-pages",
                "expired": False,
                "workflow_run": {"id": 123},
            },
            "expected 31",
        ),
        (
            {
                "id": 31,
                "name": "github-pages",
                "expired": False,
                "workflow_run": {"id": 456},
            },
            "belongs to run 456",
        ),
        (
            {
                "id": 31,
                "name": "github-pages",
                "expired": True,
                "workflow_run": {"id": 123},
            },
            "expired",
        ),
    ],
)
def test_pages_artifact_visibility_rejects_wrong_artifact_identity(
    monkeypatch: pytest.MonkeyPatch,
    artifact: dict[str, Any],
    message: str,
) -> None:
    module = _script("wait-pages-artifact.py")
    monkeypatch.setattr(module, "list_artifacts", lambda **kwargs: [artifact])

    with pytest.raises(module.PagesArtifactVisibilityError, match=message):
        module.wait_for_pages_artifact(
            repository="owner/repository",
            run_id="123",
            artifact_id=31,
            token="token",
        )


@pytest.mark.parametrize(
    ("mode", "source_commit", "expected_channels"),
    [
        ("dev", None, ("dev",)),
        ("stable", "a" * 40, (_package_version(), "latest")),
    ],
)
def test_pages_transaction_verifies_only_channels_rebuilt_by_transaction(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    mode: str,
    source_commit: str | None,
    expected_channels: tuple[str, ...],
) -> None:
    module = _script("prepare-pages-transaction.py")
    commit = "2" * 40
    base_commit = "1" * 40
    calls: list[list[str]] = []
    verified: list[tuple[str, ...]] = []

    monkeypatch.setattr(module, "ROOT", tmp_path)
    monkeypatch.setattr(module, "_mike_executable", lambda: "mike")
    (tmp_path / "pyproject.toml").write_text(
        f'[project]\nname = "glycornascout"\nversion = "{_package_version()}"\n',
        encoding="utf-8",
    )

    def fake_run(arguments: list[str], *, cwd: Path) -> str:
        del cwd
        calls.append(arguments)
        if arguments[:4] == ["git", "worktree", "add", "--detach"]:
            Path(arguments[4]).mkdir(parents=True)
        elif arguments[:2] == ["mike", "list"]:
            return json.dumps(
                [
                    {"version": "dev", "title": "dev", "aliases": []},
                    {"version": "0.1.0", "title": "0.1.0", "aliases": []},
                    {
                        "version": _package_version(),
                        "title": _package_version(),
                        "aliases": ["latest"],
                    },
                ]
            )
        elif arguments == ["git", "rev-parse", "FETCH_HEAD"]:
            return base_commit
        elif arguments == ["git", "status", "--porcelain=v1", "--untracked-files=all"]:
            return " M index.html"
        elif arguments == ["git", "rev-parse", f"{base_commit}^{{tree}}"]:
            return "base-tree"
        elif arguments == ["git", "write-tree"]:
            return "final-tree"
        elif arguments == ["git", "rev-parse", "HEAD"]:
            return commit
        return ""

    def fake_subprocess_run(
        arguments: list[str], **kwargs: Any
    ) -> subprocess.CompletedProcess[str]:
        del kwargs
        if arguments[:2] == ["git", "show-ref"]:
            return subprocess.CompletedProcess(arguments, 1, "", "")
        if arguments[:3] == ["git", "worktree", "remove"]:
            return subprocess.CompletedProcess(arguments, 0, "", "")
        raise AssertionError(f"unexpected subprocess call: {arguments}")

    root_assets = type(
        "RootAssets",
        (),
        {
            "_source_files": staticmethod(lambda: []),
            "materialize_immutable_assets": staticmethod(lambda source, checkout: []),
        },
    )

    class InstallLinks:
        @staticmethod
        def verify_pages_install_links(
            site: Path,
            *,
            version: str,
            channels: tuple[str, ...],
        ) -> int:
            del site
            assert version == _package_version()
            verified.append(tuple(channels))
            return 1

    def export_ref(revision: str, output: Path, *, root: Path) -> None:
        assert revision == commit
        output.relative_to(root)
        version = _package_version()
        versions = [
            {"version": "dev", "title": "dev", "aliases": []},
            {"version": version, "title": version, "aliases": ["latest"]},
        ]
        required = set(module.required_site_files(mode, version))
        for channel in ("dev", version, "latest"):
            required.update((f"{channel}/index.html", f"{channel}/zh/index.html"))
        for relative in sorted(required):
            target = output / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            payload = json.dumps(versions) if relative == "versions.json" else relative
            target.write_text(payload, encoding="utf-8")

    export_site = type("ExportSite", (), {"export_ref": staticmethod(export_ref)})
    modules = {
        "root_assets": root_assets,
        "install_links": InstallLinks,
        "export_site": export_site,
    }
    monkeypatch.setattr(module, "_module", lambda name, relative: modules[name])
    monkeypatch.setattr(module.subprocess, "run", fake_subprocess_run)
    monkeypatch.setattr(module, "_run", fake_run)

    published = module._prepare_candidate(
        mode=mode,
        candidate=f"pages-test-{mode}",
        source_commit=source_commit,
    )

    assert published == commit
    assert verified == [expected_channels, expected_channels]
    pushes = [arguments for arguments in calls if arguments[:2] == ["git", "push"]]
    assert pushes == [["git", "push", "origin", f"{commit}:gh-pages"]]
    mike_calls = [arguments for arguments in calls if arguments[:1] == ["mike"]]
    if mode == "stable":
        assert ["mike", "list", "--branch", f"pages-test-{mode}", "--json"] in mike_calls
        assert [
            "mike",
            "delete",
            "--branch",
            f"pages-test-{mode}",
            "0.1.0",
        ] in mike_calls
        delete_index = mike_calls.index(
            ["mike", "delete", "--branch", f"pages-test-{mode}", "0.1.0"]
        )
        default_index = mike_calls.index(
            ["mike", "set-default", "--branch", f"pages-test-{mode}", "latest"]
        )
        assert delete_index < default_index
    else:
        assert not any("delete" in arguments for arguments in mike_calls)


OLD_PAGES_LINK = "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0/" + WHEEL_NAME


def _old_pages_page() -> str:
    return f'<html><body><a href="{OLD_PAGES_LINK}">{OLD_PAGES_LINK}</a></body></html>'


def _new_pages_page() -> str:
    wheel = f"glycornascout-{_package_version()}-py3-none-manylinux_2_39_x86_64.whl"
    return f"<html><body>Download from GitHub Releases <code>{wheel}</code></body></html>"


def _write_channel(repository: Path, channel: str, payload: str) -> None:
    for relative in (
        f"{channel}/index.html",
        f"{channel}/zh/index.html",
        f"{channel}/installation/index.html",
        f"{channel}/zh/installation/index.html",
    ):
        path = repository / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(payload, encoding="utf-8")


def _create_mixed_pages_repository(repository: Path) -> None:
    repository.mkdir(parents=True, exist_ok=True)
    (repository / "index.html").write_text("documentation index", encoding="utf-8")
    (repository / "versions.json").write_text(
        json.dumps(
            [
                {"version": "dev", "title": "dev", "aliases": []},
                {"version": "0.1.0", "title": "0.1.0", "aliases": ["latest"]},
            ]
        ),
        encoding="utf-8",
    )
    for channel in ("dev", "0.1.0", "latest"):
        _write_channel(repository, channel, _old_pages_page())
    _init_git_repository(repository)
    _git(repository, "add", ".")
    _git(repository, "commit", "-qm", "legacy mixed documentation channels")


def _replace_pages_channel(repository: Path, channels: tuple[str, ...], payload: str) -> None:
    for channel in channels:
        _write_channel(repository, channel, payload)
        _git(repository, "add", channel)
    _git(repository, "commit", "-qm", f"render {','.join(channels)} documentation")


def test_pages_mixed_channel_migration_preserves_inherited_channels(tmp_path: Path) -> None:
    exporter = _script("export-pages-site.py")
    links = _script("verify-pages-install-links.py")
    version = _package_version()

    dev_repository = tmp_path / "dev-update"
    _create_mixed_pages_repository(dev_repository)
    dev_export = dev_repository / ".pages-artifact"
    exporter.export_ref("HEAD", dev_export, root=dev_repository)
    with pytest.raises(links.PagesInstallLinkError, match="retired installation reference"):
        links.verify_pages_install_links(dev_export, version=version, channels=("dev",))
    preserved_stable = {
        relative: (dev_export / relative).read_text(encoding="utf-8")
        for relative in (
            "0.1.0/installation/index.html",
            "latest/zh/installation/index.html",
        )
    }

    _replace_pages_channel(dev_repository, ("dev",), _new_pages_page())
    exporter.export_ref("HEAD", dev_export, root=dev_repository)
    assert (
        links.verify_pages_install_links(
            dev_export,
            version=version,
            channels=("dev",),
        )
        == 4
    )
    with pytest.raises(links.PagesInstallLinkError, match="retired installation reference"):
        links.verify_pages_install_links(
            dev_export,
            version=version,
            channels=("0.1.0", "latest"),
        )
    for relative, payload in preserved_stable.items():
        assert (dev_export / relative).read_text(encoding="utf-8") == payload

    stable_repository = tmp_path / "stable-update"
    _create_mixed_pages_repository(stable_repository)
    stable_export = stable_repository / ".pages-artifact"
    for channel in (version, "latest"):
        _write_channel(stable_repository, channel, _new_pages_page())
    (stable_repository / "versions.json").write_text(
        json.dumps(
            [
                {"version": "dev", "title": "dev", "aliases": []},
                {"version": version, "title": version, "aliases": ["latest"]},
                {"version": "0.1.0", "title": "0.1.0", "aliases": []},
            ]
        ),
        encoding="utf-8",
    )
    _git(stable_repository, "add", version, "latest", "versions.json")
    _git(stable_repository, "commit", "-qm", "render stable documentation")
    exporter.export_ref("HEAD", stable_export, root=stable_repository)
    assert (
        links.verify_pages_install_links(
            stable_export,
            version=version,
            channels=(version, "latest"),
        )
        == 8
    )
    with pytest.raises(links.PagesInstallLinkError, match="retired installation reference"):
        links.verify_pages_install_links(stable_export, version=version, channels=("dev",))
    assert (stable_export / "dev/installation/index.html").read_text(encoding="utf-8") == (
        _old_pages_page()
    )
    assert (stable_export / "dev/zh/installation/index.html").is_file()
    assert (stable_export / "0.1.0/installation/index.html").read_text(encoding="utf-8") == (
        _old_pages_page()
    )


def test_publish_helper_enforces_distribution_gate_before_any_gh_call(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    assets = _release_assets(tmp_path)
    (assets / "RBP_Information.txt").write_text(
        "synthetic forbidden official payload\n",
        encoding="utf-8",
    )
    module = _script("publish-github-release.py")

    def forbidden_gh(arguments: list[str], *, cwd: Path | None = None) -> str:
        del cwd
        raise AssertionError(f"gh was called before distribution admission: {arguments}")

    monkeypatch.setattr(module, "_run_gh", forbidden_gh)
    with pytest.raises(RuntimeError, match="forbidden external CISBP-RNA payload"):
        module.publish_release(
            assets=assets,
            tag="v0.1.0",
            source_commit="a" * 40,
            repository="QuaSiMoDooooo/glycornascout",
            root=ROOT,
        )


_OFFICIAL_CISBP_MEMBERS = (
    "RBP_Information.txt",
    "RBP_Information_all_motifs.txt",
    "pwms/M03040_2.00.txt",
    "CISBP-RNA_2.00/pwms/M03040_2.00.txt",
    "M03040_2.00.txt",
    "CISBP-RNA_entire_RBPinfo_PWMs.zip",
)


def _write_distribution_gate_fixture(root: Path) -> None:
    root.mkdir(parents=True, exist_ok=True)
    (root / "pyproject.toml").write_text(
        '[project]\nname = "glycornascout"\nversion = "0.1.1"\nrequires-python = ">=3.11,<3.14"\n',
        encoding="utf-8",
    )
    (root / "THIRD_PARTY_NOTICES.md").write_text("fixture notice\n", encoding="utf-8")
    (root / "contracts").mkdir()
    (root / "contracts/release-distribution.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "version": "0.1.1",
                "components": [
                    {
                        "id": "cisbp-rna-2.00-motif-resources",
                        "status": "external",
                        "redistribution": "forbidden",
                        "license": "fixture external resource",
                        "basis": "fixture forbids bundled redistribution",
                        "decision": "fixture keeps CISBP-RNA data outside artifacts",
                        "previous_bundled_review": {
                            "status": "blocked",
                            "resolve_by": "fixture",
                        },
                        "evidence": ["THIRD_PARTY_NOTICES.md"],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )


@pytest.mark.parametrize("member", _OFFICIAL_CISBP_MEMBERS)
def test_distribution_gate_rejects_official_cisbp_files_in_candidate_source_tree(
    tmp_path: Path,
    member: str,
) -> None:
    root = tmp_path / "candidate"
    _write_distribution_gate_fixture(root)
    target = root / "src/glycornascout/resources" / member
    target.parent.mkdir(parents=True)
    target.write_bytes(b"synthetic forbidden payload placeholder\n")
    module = _script("check-release-distribution.py")

    with pytest.raises(
        module.DistributionAuthorizationError,
        match="candidate source tree contains forbidden external CISBP-RNA payload",
    ):
        module.enforce("staging", root=root)


@pytest.mark.parametrize("member", _OFFICIAL_CISBP_MEMBERS)
def test_distribution_gate_rejects_official_cisbp_files_in_rendered_pages(
    tmp_path: Path,
    member: str,
) -> None:
    root = tmp_path / "candidate"
    _write_distribution_gate_fixture(root)
    site = tmp_path / "site"
    target = site / "assets" / member
    target.parent.mkdir(parents=True)
    target.write_bytes(b"synthetic forbidden payload placeholder\n")
    module = _script("check-release-distribution.py")

    with pytest.raises(
        module.DistributionAuthorizationError,
        match="documentation site contains forbidden external CISBP-RNA payload",
    ):
        module.enforce("staging", root=root, site=site)


def test_distribution_gate_scans_wheel_and_sdist_members(tmp_path: Path) -> None:
    root = tmp_path / "candidate"
    _write_distribution_gate_fixture(root)
    dist = tmp_path / "dist"
    dist.mkdir()
    wheel = dist / "glycornascout-0.1.1-py3-none-any.whl"
    wheel_members = tuple(f"glycornascout/vendor/{member}" for member in _OFFICIAL_CISBP_MEMBERS)
    with zipfile.ZipFile(wheel, "w") as archive:
        for member in wheel_members:
            archive.writestr(member, "synthetic forbidden payload placeholder\n")

    sdist = dist / "glycornascout-0.1.1.tar.gz"
    sdist_members = tuple(
        f"glycornascout-0.1.1/vendor/{member}" for member in _OFFICIAL_CISBP_MEMBERS
    )
    with tarfile.open(sdist, "w:gz") as archive:
        for member in sdist_members:
            payload = b"synthetic forbidden payload placeholder\n"
            info = tarfile.TarInfo(member)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
    module = _script("check-release-distribution.py")

    with pytest.raises(module.DistributionAuthorizationError) as excinfo:
        module.enforce("staging", root=root, dist=dist)
    message = str(excinfo.value)
    for member in wheel_members:
        assert f"{wheel.name}!{member}" in message
    for member in sdist_members:
        assert f"{sdist.name}!{member}" in message


def test_candidate_source_snapshot_scan_skips_generated_and_history_directories(
    tmp_path: Path,
) -> None:
    root = tmp_path / "candidate"
    _write_distribution_gate_fixture(root)
    for generated in (".git", "build", "dist", "site", "tmp"):
        target = root / generated / "CISBP-RNA_2.00" / "RBP_Information.txt"
        target.parent.mkdir(parents=True)
        target.write_text("historical or generated fixture\n", encoding="utf-8")
    module = _script("check-release-distribution.py")

    result = module.enforce("staging", root=root)

    assert result["external"] == ["cisbp-rna-2.00-motif-resources"]


def _bind_historical_pages_asset(root: Path, relative: str, digest: str) -> None:
    contract_path = root / "contracts/release-distribution.json"
    payload = json.loads(contract_path.read_text(encoding="utf-8"))
    components = payload["components"]
    component = next(item for item in components if item["id"] == "cisbp-rna-2.00-motif-resources")
    component["historical_pages_assets"] = {
        "basis": "historical public fixture retained only at its exact published bytes",
        "files": [{"path": relative, "sha256": digest}],
    }
    contract_path.write_text(json.dumps(payload), encoding="utf-8")


def _write_forbidden_pages_archive(site: Path, relative: str) -> Path:
    target = site / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(target, "w") as archive:
        archive.writestr(
            "glycornascout/resources/native-runtime/web/runtime/motif-resources.tar.gz",
            b"synthetic historical payload\n",
        )
    return target


def test_distribution_gate_carries_forward_only_pinned_historical_pages_asset(
    tmp_path: Path,
) -> None:
    root = tmp_path / "candidate"
    _write_distribution_gate_fixture(root)
    site = tmp_path / "site"
    relative = "assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    archive = _write_forbidden_pages_archive(site, relative)
    module = _script("check-release-distribution.py")
    _bind_historical_pages_asset(root, relative, module._sha256(archive))

    result = module.enforce("publish", root=root, site=site)

    assert result["external"] == ["cisbp-rna-2.00-motif-resources"]
    archive.write_bytes(archive.read_bytes() + b"\n")
    with pytest.raises(
        module.DistributionAuthorizationError,
        match="historical Pages asset changed",
    ):
        module.enforce("staging", root=root, site=site)


@pytest.mark.parametrize(
    "relative",
    (
        "assets/dist/0.1.0/glycornascout-0.1.0-new.whl",
        "dev/legacy-motif.whl",
    ),
)
def test_distribution_gate_rejects_unpinned_or_relocated_pages_archive(
    tmp_path: Path,
    relative: str,
) -> None:
    root = tmp_path / "candidate"
    _write_distribution_gate_fixture(root)
    site = tmp_path / "site"
    pinned_relative = "assets/dist/0.1.0/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    pinned = _write_forbidden_pages_archive(site, pinned_relative)
    module = _script("check-release-distribution.py")
    _bind_historical_pages_asset(root, pinned_relative, module._sha256(pinned))
    _write_forbidden_pages_archive(site, relative)

    with pytest.raises(
        module.DistributionAuthorizationError,
        match="documentation site contains forbidden external CISBP-RNA payload",
    ):
        module.enforce("staging", root=root, site=site)
