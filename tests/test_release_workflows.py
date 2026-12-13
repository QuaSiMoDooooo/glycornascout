from __future__ import annotations

import importlib.util
import io
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path
from types import ModuleType
from typing import Any, cast

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / ".github/workflows"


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


def _write_release_fixture(
    root: Path,
    *,
    project_version: str = "0.1.0",
    metadata_version: str = "0.1.0",
) -> Path:
    (root / "pyproject.toml").write_text(
        f'[project]\nname = "glycornascout"\nversion = "{project_version}"\n',
        encoding="utf-8",
    )
    dist = root / "dist"
    dist.mkdir()
    wheel = dist / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    with zipfile.ZipFile(wheel, "w") as archive:
        archive.writestr(
            "glycornascout-0.1.0.dist-info/METADATA",
            f"Metadata-Version: 2.1\nName: glycornascout\nVersion: {metadata_version}\n",
        )
    sdist = dist / "glycornascout-0.1.0.tar.gz"
    metadata = (
        f"Metadata-Version: 2.1\nName: glycornascout\nVersion: {metadata_version}\n"
    ).encode()
    with tarfile.open(sdist, "w:gz") as archive:
        member = tarfile.TarInfo("glycornascout-0.1.0/PKG-INFO")
        member.size = len(metadata)
        archive.addfile(member, io.BytesIO(metadata))
    return dist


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
    assert [item["kind"] for item in payload["artifacts"]] == ["wheel", "sdist"]

    wheel = dist / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    with wheel.open("ab") as stream:
        stream.write(b"changed")
    changed_artifacts = module.verify_artifact_set(dist)
    with pytest.raises(module.ReleaseContractError, match="does not match"):
        module.verify_receipt(receipt, changed_artifacts)


def test_release_artifacts_are_staged_to_pages_only_after_receipt_verification(
    tmp_path: Path,
) -> None:
    module = _script("verify-release-artifacts.py")
    dist = _write_release_fixture(tmp_path)
    receipt = tmp_path / "release-receipt.json"
    commit = "b" * 40
    artifacts = module.verify_artifact_set(dist)
    module.write_receipt(receipt, artifacts, source_commit=commit)
    site = tmp_path / "site"
    site.mkdir()

    module.verify(
        root=tmp_path,
        dist=dist,
        receipt=receipt,
        source_commit=commit,
        stage_pages_dir=site,
    )

    staged = site / "assets/dist/0.1.0"
    expected_names = {record.filename for record in artifacts} | {"release-receipt.json"}
    assert {path.name for path in staged.iterdir() if path.is_file()} == expected_names
    immutable = staged / commit
    assert {path.name for path in immutable.iterdir()} == expected_names
    for directory in (staged, immutable):
        for artifact in artifacts:
            assert (directory / artifact.filename).read_bytes() == (
                dist / artifact.filename
            ).read_bytes()

    wheel = dist / "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
    with wheel.open("ab") as stream:
        stream.write(b"changed")
    with pytest.raises(module.ReleaseContractError, match="does not match"):
        module.verify(
            root=tmp_path,
            dist=dist,
            receipt=receipt,
            source_commit=commit,
            stage_pages_dir=site,
        )


def test_rendered_install_pages_use_the_receipt_bound_immutable_candidate(
    tmp_path: Path,
) -> None:
    release_module = _script("verify-release-artifacts.py")
    rewrite_module = _script("rewrite-pages-candidate-links.py")
    dist = _write_release_fixture(tmp_path)
    receipt = tmp_path / "release-receipt.json"
    commit = "f" * 40
    artifacts = release_module.verify_artifact_set(dist)
    release_module.write_receipt(receipt, artifacts, source_commit=commit)
    site = tmp_path / "site"
    site.mkdir()
    release_module.verify(
        root=tmp_path,
        dist=dist,
        receipt=receipt,
        source_commit=commit,
        stage_pages_dir=site,
    )

    fixed_base = "https://quasimodooooo.github.io/glycornascout/assets/dist/0.1.0"
    for relative in (
        "dev/index.html",
        "0.1.0/installation/index.html",
        "0.1.0/zh/installation/index.html",
        "latest/installation/index.html",
        "latest/zh/installation/index.html",
    ):
        page = site / relative
        page.parent.mkdir(parents=True, exist_ok=True)
        page.write_text(
            (
                '<a href="'
                f"{fixed_base}/glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl"
                '">wheel</a>'
            ),
            encoding="utf-8",
        )

    rewritten = rewrite_module.rewrite_pages_candidate_links(site)
    assert {path.as_posix() for path in rewritten} == {
        "dev/index.html",
        "0.1.0/installation/index.html",
        "0.1.0/zh/installation/index.html",
        "latest/installation/index.html",
        "latest/zh/installation/index.html",
    }
    immutable_base = f"{fixed_base}/{commit}"
    for relative in (
        "0.1.0/installation/index.html",
        "0.1.0/zh/installation/index.html",
        "latest/installation/index.html",
        "latest/zh/installation/index.html",
    ):
        payload = (site / relative).read_text(encoding="utf-8")
        assert immutable_base in payload
        assert f"{fixed_base}/glycornascout" not in payload
    assert rewrite_module.rewrite_pages_candidate_links(site) == ()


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


def test_release_contract_rejects_version_drift(tmp_path: Path) -> None:
    module = _script("verify-release-artifacts.py")
    (tmp_path / "pyproject.toml").write_text(
        '[project]\nname = "glycornascout"\nversion = "0.2.0"\n',
        encoding="utf-8",
    )
    with pytest.raises(module.ReleaseContractError, match=r"must be '0\.1\.0'"):
        module.project_version(tmp_path)

    _write_release_fixture(tmp_path, metadata_version="0.2.0")
    with pytest.raises(module.ReleaseContractError, match="metadata must be"):
        module.verify_artifact_set(tmp_path / "dist")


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
    repository.mkdir()
    for relative in (
        "index.html",
        "versions.json",
        "dev/index.html",
        "0.1.0/index.html",
        "0.1.0/zh/index.html",
        "latest/index.html",
        "latest/zh/index.html",
    ):
        path = repository / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(relative, encoding="utf-8")
    subprocess.run(("git", "init", "-q"), cwd=repository, check=True)
    subprocess.run(
        ("git", "config", "user.name", "release test"),
        cwd=repository,
        check=True,
    )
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


def test_pages_export_uses_the_exact_published_revision(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("export-pages-site.py")
    repository = tmp_path / "repository"
    repository.mkdir()
    for relative in (
        "index.html",
        "versions.json",
        "dev/index.html",
        "0.1.0/index.html",
        "0.1.0/zh/index.html",
        "latest/index.html",
        "latest/zh/index.html",
    ):
        path = repository / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(relative, encoding="utf-8")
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
    revision = subprocess.run(
        ("git", "rev-parse", "HEAD"),
        cwd=repository,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()

    output = repository / ".pages-artifact"
    monkeypatch.setattr(module, "ROOT", repository)

    assert module.main(["--revision", revision, "--output", str(output)]) == 0
    assert (output / "dev/index.html").read_text(encoding="utf-8") == "exact published revision"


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
    assert set(publish["jobs"]["publish"]["needs"]) == {"build", "release-gate"}
    publish_steps = publish["jobs"]["publish"]["steps"]
    downloads = {
        step["with"]["name"]
        for step in publish_steps
        if isinstance(step, dict)
        and str(step.get("uses", "")).startswith("actions/download-artifact")
    }
    assert downloads == {"verified-dist", "release-receipt"}
    assert not any(
        isinstance(step, dict) and "python -m build" in str(step.get("run", ""))
        for step in publish_steps
    )
    upload = next(
        step
        for step in publish_steps
        if isinstance(step, dict) and step.get("uses") == "pypa/gh-action-pypi-publish@release/v1"
    )
    assert upload["with"]["packages-dir"] == "verified-dist/"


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


def test_pages_workflows_validate_before_official_artifact_deployment() -> None:
    docs = _workflow("docs.yml")
    assert docs["permissions"] == {
        "actions": "write",
        "contents": "write",
        "pages": "write",
        "id-token": "write",
    }
    assert docs["concurrency"] == {
        "group": "docs-gh-pages",
        "cancel-in-progress": False,
    }
    docs_job = docs["jobs"]["docs"]
    docs_steps = [step for step in docs_job["steps"] if isinstance(step, dict) and step.get("name")]
    positions = {step["name"]: index for index, step in enumerate(docs_steps)}
    assert positions["Build strict"] < positions["Deploy development docs"]
    assert (
        positions["Deploy development docs"]
        < positions["Export Mike data branch as a Pages artifact"]
    )
    assert (
        positions["Export Mike data branch as a Pages artifact"]
        < positions["Rewrite installation links to immutable candidate assets"]
    )
    assert (
        positions["Rewrite installation links to immutable candidate assets"]
        < positions["Prune stale Pages artifacts from earlier attempts"]
    )
    assert (
        positions["Prune stale Pages artifacts from earlier attempts"]
        < positions["Upload Pages artifact"]
    )
    assert positions["Upload Pages artifact"] < positions["Deploy GitHub Pages"]
    assert (
        "--site .pages-artifact"
        in _commands(docs_job)["Rewrite installation links to immutable candidate assets"]
    )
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
    assert "release-gate" in release_job["needs"]
    commands = _commands(release_job)
    deployment = commands["Deploy version and latest after the wheel gate"]
    deploy_line = next(
        line.strip() for line in deployment.splitlines() if line.strip().startswith("mike deploy")
    )
    assert deploy_line == 'mike deploy --push --alias-type copy "$version"'
    assert "sync-latest-doc-alias.py --repair" in deployment
    assert "publish" not in release_job["needs"]


def test_stable_docs_branch_deploys_only_receipt_bound_candidate_artifacts() -> None:
    stable = _workflow("stable-docs.yml")
    assert set(stable["jobs"]) == {"build", "release-gate", "docs-release"}
    assert stable["concurrency"] == {
        "group": "docs-gh-pages",
        "cancel-in-progress": False,
    }
    assert stable["jobs"]["release-gate"]["uses"] == "./.github/workflows/wheel-gate.yml"
    assert set(stable["jobs"]["docs-release"]["needs"]) == {"build", "release-gate"}

    all_steps = [step for step in stable["jobs"]["docs-release"]["steps"] if isinstance(step, dict)]
    steps = [step for step in all_steps if step.get("name")]
    positions = {step["name"]: index for index, step in enumerate(steps)}
    assert (
        positions["Verify stable documentation"]
        < positions["Deploy stable version and latest after the wheel gate"]
    )
    assert (
        positions["Deploy stable version and latest after the wheel gate"]
        < positions["Persist receipt-bound candidate distributions"]
    )
    assert (
        positions["Persist receipt-bound candidate distributions"]
        < positions["Export Mike data branch as a Pages artifact"]
    )
    assert (
        positions["Export Mike data branch as a Pages artifact"]
        < positions["Verify and stage exact candidate distributions"]
    )
    assert (
        positions["Verify and stage exact candidate distributions"]
        < positions["Rewrite installation links to immutable candidate assets"]
    )
    assert (
        positions["Rewrite installation links to immutable candidate assets"]
        < positions["Prune stale Pages artifacts from earlier attempts"]
    )
    assert (
        positions["Prune stale Pages artifacts from earlier attempts"]
        < positions["Upload Pages artifact"]
    )
    assert positions["Upload Pages artifact"] < positions["Deploy GitHub Pages"]

    downloads = {
        step["with"]["name"]
        for step in all_steps
        if str(step.get("uses", "")).startswith("actions/download-artifact")
    }
    assert downloads == {"verified-dist", "release-receipt"}
    commands = _commands(stable["jobs"]["docs-release"])
    assert (
        "--stage-pages-dir .pages-artifact"
        in commands["Verify and stage exact candidate distributions"]
    )
    assert (
        '--source-commit "${GITHUB_SHA}"'
        in commands["Rewrite installation links to immutable candidate assets"]
    )
    assert (
        'mike deploy --push --alias-type copy "${version}"'
        in commands["Deploy stable version and latest after the wheel gate"]
    )
    assert (
        '--source-commit "${GITHUB_SHA}"'
        in commands["Persist receipt-bound candidate distributions"]
    )
    assert (
        '--commit-file "${RUNNER_TEMP}/pages-commit"'
        in commands["Persist receipt-bound candidate distributions"]
    )
    assert (
        '--revision "$(cat "${RUNNER_TEMP}/pages-commit")"'
        in commands["Export Mike data branch as a Pages artifact"]
    )
    assert stable["permissions"]["actions"] == "write"

    publish = _workflow("publish.yml")
    publish_commands = _commands(publish["jobs"]["docs-release"])
    assert (
        '--source-commit "${GITHUB_SHA}"'
        in publish_commands["Persist receipt-bound candidate distributions"]
    )
    assert (
        "--stage-pages-dir .pages-artifact"
        in publish_commands["Verify and stage exact candidate distributions"]
    )
    assert (
        '--source-commit "${GITHUB_SHA}"'
        in publish_commands["Rewrite installation links to immutable candidate assets"]
    )
    assert (
        '--commit-file "${RUNNER_TEMP}/pages-commit"'
        in publish_commands["Persist receipt-bound candidate distributions"]
    )
    assert (
        '--revision "$(cat "${RUNNER_TEMP}/pages-commit")"'
        in publish_commands["Export Mike data branch as a Pages artifact"]
    )
    assert publish["jobs"]["docs-release"]["permissions"]["actions"] == "write"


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


def test_candidate_assets_survive_a_later_development_docs_deployment(
    tmp_path: Path,
) -> None:
    release_module = _script("verify-release-artifacts.py")
    publish_module = _script("publish-release-pages-assets.py")
    export_module = _script("export-pages-site.py")
    dist = _write_release_fixture(tmp_path)
    commit = "c" * 40
    receipt = tmp_path / "release-receipt.json"
    artifacts = release_module.verify_artifact_set(dist)
    release_module.write_receipt(receipt, artifacts, source_commit=commit)

    pages = tmp_path / "pages"
    pages.mkdir()
    for relative in (
        "index.html",
        "versions.json",
        "dev/index.html",
        "0.1.0/index.html",
        "0.1.0/zh/index.html",
        "latest/index.html",
        "latest/zh/index.html",
    ):
        path = pages / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(relative, encoding="utf-8")
    subprocess.run(("git", "init", "-q"), cwd=pages, check=True)
    subprocess.run(("git", "config", "user.name", "release test"), cwd=pages, check=True)
    subprocess.run(
        ("git", "config", "user.email", "release-test@localhost"),
        cwd=pages,
        check=True,
    )
    subprocess.run(("git", "add", "."), cwd=pages, check=True)
    subprocess.run(("git", "commit", "-qm", "initial pages"), cwd=pages, check=True)

    assert publish_module.materialize_release_assets(
        dist=dist,
        receipt=receipt,
        checkout=pages,
        source_commit=commit,
    )
    subprocess.run(
        ("git", "add", "--", "assets/dist/0.1.0"),
        cwd=pages,
        check=True,
    )
    subprocess.run(("git", "commit", "-qm", "publish candidate"), cwd=pages, check=True)

    (pages / "dev/index.html").write_text("new development docs", encoding="utf-8")
    subprocess.run(("git", "add", "--", "dev/index.html"), cwd=pages, check=True)
    subprocess.run(("git", "commit", "-qm", "deploy development docs"), cwd=pages, check=True)

    output = pages / ".pages-artifact"
    export_module.export_ref("HEAD", output, root=pages)
    published = output / "assets/dist/0.1.0"
    expected_names = {
        "glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl",
        "glycornascout-0.1.0.tar.gz",
        "release-receipt.json",
    }
    assert {path.name for path in published.iterdir() if path.is_file()} == expected_names
    immutable = published / commit
    assert {path.name for path in immutable.iterdir()} == expected_names
    for name in expected_names:
        assert (published / name).read_bytes() == (immutable / name).read_bytes()
    assert not publish_module.materialize_release_assets(
        dist=dist,
        receipt=receipt,
        checkout=pages,
        source_commit=commit,
    )


def test_publish_returns_the_git_revision_when_pages_assets_are_unchanged(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("publish-release-pages-assets.py")
    commit = "d" * 40
    calls: list[list[str]] = []

    def fake_run(arguments: list[str], *, cwd: Path) -> str:
        del cwd
        calls.append(arguments)
        return f"{commit}\n" if arguments == ["git", "rev-parse", "HEAD"] else ""

    def fake_remove(*args: object, **kwargs: object) -> subprocess.CompletedProcess[str]:
        del args, kwargs
        return subprocess.CompletedProcess([], 0, "", "")

    monkeypatch.setattr(module, "_run", fake_run)
    monkeypatch.setattr(module, "materialize_release_assets", lambda **kwargs: False)
    monkeypatch.setattr(module.subprocess, "run", fake_remove)

    published = module._publish(
        dist=tmp_path / "dist",
        receipt=tmp_path / "release-receipt.json",
        source_commit=commit,
        branch="gh-pages",
        remote="origin",
    )

    assert published == commit
    assert ["git", "rev-parse", "HEAD"] in calls


def test_publish_writes_the_exact_revision_for_the_pages_exporter(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("publish-release-pages-assets.py")
    commit = "e" * 40
    commit_file = tmp_path / "pages-commit"

    monkeypatch.setattr(module, "_publish", lambda **kwargs: commit)

    assert (
        module.main(
            [
                "--dist",
                str(tmp_path / "dist"),
                "--receipt",
                str(tmp_path / "release-receipt.json"),
                "--source-commit",
                commit,
                "--commit-file",
                str(commit_file),
            ]
        )
        == 0
    )
    assert commit_file.read_text(encoding="utf-8") == f"{commit}\n"
