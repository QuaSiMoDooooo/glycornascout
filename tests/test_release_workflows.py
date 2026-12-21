from __future__ import annotations

import importlib.util
import io
import json
import os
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


def test_pages_artifact_replay_is_idempotent_but_cannot_replace_committed_bytes(
    tmp_path: Path,
) -> None:
    module = _script("verify-release-artifacts.py")
    dist = _write_release_fixture(tmp_path)
    commit = "1" * 40
    receipt = tmp_path / "release-receipt.json"
    site = tmp_path / "site"
    site.mkdir()
    artifacts = module.verify_artifact_set(dist)
    module.write_receipt(receipt, artifacts, source_commit=commit)

    fixed, immutable = module.stage_pages_artifacts(
        dist,
        site,
        artifacts,
        receipt=receipt,
        source_commit=commit,
    )
    original = {
        "fixed": {path.name: path.read_bytes() for path in fixed.iterdir() if path.is_file()},
        "immutable": {
            path.name: path.read_bytes() for path in immutable.iterdir() if path.is_file()
        },
    }

    replayed_fixed, replayed_immutable = module.stage_pages_artifacts(
        dist,
        site,
        artifacts,
        receipt=receipt,
        source_commit=commit,
    )
    assert replayed_fixed == fixed
    assert replayed_immutable == immutable
    assert {
        path.name: path.read_bytes() for path in replayed_fixed.iterdir() if path.is_file()
    } == original["fixed"]
    assert {
        path.name: path.read_bytes() for path in replayed_immutable.iterdir() if path.is_file()
    } == original["immutable"]

    wheel = dist / artifacts[0].filename
    with wheel.open("ab") as stream:
        stream.write(b"replacement")
    changed_artifacts = module.verify_artifact_set(dist)
    changed_receipt = tmp_path / "changed-release-receipt.json"
    module.write_receipt(changed_receipt, changed_artifacts, source_commit=commit)
    with pytest.raises(module.ReleaseContractError, match="replace immutable"):
        module.stage_pages_artifacts(
            dist,
            site,
            changed_artifacts,
            receipt=changed_receipt,
            source_commit=commit,
        )
    assert {
        path.name: path.read_bytes() for path in immutable.iterdir() if path.is_file()
    } == original["immutable"]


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
    with pytest.raises(module.PagesExportError, match="must stay inside"):
        module.export_ref("HEAD", tmp_path / "outside", root=repository)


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
    assert docs["concurrency"] == {
        "group": "docs-gh-pages",
        "cancel-in-progress": False,
    }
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
    _assert_pages_artifact_visibility_gate(docs_job)
    docs_commands = _commands(docs_job)
    assert (
        "scripts/prepare-pages-transaction.py"
        in docs_commands["Assemble and publish one verified development Pages transaction"]
    )
    assert (
        "--mode dev"
        in docs_commands["Assemble and publish one verified development Pages transaction"]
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
    transaction = commands["Assemble and publish one verified release Pages transaction"]
    assert "scripts/prepare-pages-transaction.py" in transaction
    assert "--mode stable" in transaction
    assert '--source-commit "${GITHUB_SHA}"' in transaction
    assert '--commit-file "${RUNNER_TEMP}/pages-commit"' in transaction
    assert all("mike deploy" not in command for command in commands.values())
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
        < positions["Assemble and publish one verified stable Pages transaction"]
    )
    assert (
        positions["Assemble and publish one verified stable Pages transaction"]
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
    _assert_pages_artifact_visibility_gate(stable["jobs"]["docs-release"])

    downloads = {
        step["with"]["name"]
        for step in all_steps
        if str(step.get("uses", "")).startswith("actions/download-artifact")
    }
    assert downloads == {"verified-dist", "release-receipt"}
    commands = _commands(stable["jobs"]["docs-release"])
    transaction = commands["Assemble and publish one verified stable Pages transaction"]
    assert "scripts/prepare-pages-transaction.py" in transaction
    assert "--mode stable" in transaction
    assert "--dist verified-dist" in transaction
    assert "--receipt release-receipt/release-receipt.json" in transaction
    assert '--source-commit "${GITHUB_SHA}"' in transaction
    assert '--commit-file "${RUNNER_TEMP}/pages-commit"' in transaction
    assert (
        '--revision "$(cat "${RUNNER_TEMP}/pages-commit")"'
        in commands["Export Mike data branch as a Pages artifact"]
    )
    assert stable["permissions"]["actions"] == "write"

    publish = _workflow("publish.yml")
    publish_commands = _commands(publish["jobs"]["docs-release"])
    publish_transaction = publish_commands[
        "Assemble and publish one verified release Pages transaction"
    ]
    assert "scripts/prepare-pages-transaction.py" in publish_transaction
    assert "--mode stable" in publish_transaction
    assert '--commit-file "${RUNNER_TEMP}/pages-commit"' in publish_transaction
    assert (
        '--revision "$(cat "${RUNNER_TEMP}/pages-commit")"'
        in publish_commands["Export Mike data branch as a Pages artifact"]
    )
    assert publish["jobs"]["docs-release"]["permissions"]["actions"] == "write"
    _assert_pages_artifact_visibility_gate(publish["jobs"]["docs-release"])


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


def test_pages_transaction_pushes_once_only_after_every_gate(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("prepare-pages-transaction.py")
    commit = "2" * 40
    fixed_commit = "3" * 40
    base_commit = "1" * 40
    events: list[str] = []
    calls: list[list[str]] = []

    monkeypatch.setattr(module, "ROOT", tmp_path)
    monkeypatch.setattr(module, "_mike_executable", lambda: "mike")

    def fake_run(arguments: list[str], *, cwd: Path) -> str:
        del cwd
        calls.append(arguments)
        if arguments[:4] == ["git", "worktree", "add", "--detach"]:
            Path(arguments[4]).mkdir(parents=True)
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
        elif arguments[:2] == ["git", "push"]:
            events.append("push")
        return ""

    def fake_subprocess_run(arguments, **kwargs):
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
            "materialize_immutable_assets": staticmethod(
                lambda source, checkout: events.append("root-assets") or []
            ),
        },
    )
    release_assets = type(
        "ReleaseAssets",
        (),
        {
            "materialize_release_assets": staticmethod(
                lambda **kwargs: events.append("release-assets")
            )
        },
    )
    rewrite = type(
        "Rewrite",
        (),
        {
            "rewrite_pages_candidate_links": staticmethod(
                lambda checkout, source_commit: events.append("link-rewrite")
            )
        },
    )

    def export_ref(revision: str, output: Path, *, root: Path) -> None:
        del revision
        output.relative_to(root)
        events.append("site-export")
        for relative in module.REQUIRED_SITE_FILES:
            path = output / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(relative, encoding="utf-8")

    export_site = type("ExportSite", (), {"export_ref": staticmethod(export_ref)})

    def fake_module(name: str, relative: str):
        del relative
        return {
            "root_assets": root_assets,
            "release_assets": release_assets,
            "link_rewrite": rewrite,
            "export_site": export_site,
        }[name]

    monkeypatch.setattr(module, "_module", fake_module)
    monkeypatch.setattr(
        module,
        "_verify_fixed_release",
        lambda checkout: events.append("fixed-release") or fixed_commit,
    )
    monkeypatch.setattr(module.subprocess, "run", fake_subprocess_run)
    monkeypatch.setattr(module, "_run", fake_run)

    published = module._prepare_candidate(
        mode="stable",
        candidate="pages-test",
        dist=tmp_path / "dist",
        receipt=tmp_path / "release-receipt.json",
        source_commit=commit,
    )

    assert published == commit
    assert events == [
        "root-assets",
        "release-assets",
        "fixed-release",
        "link-rewrite",
        "site-export",
        "fixed-release",
        "push",
    ]
    assert sum(arguments[:2] == ["git", "push"] for arguments in calls) == 1
    assert [
        "git",
        "-c",
        "user.name=github-actions[bot]",
        "-c",
        "user.email=41898282+github-actions[bot]@users.noreply.github.com",
        "-c",
        "commit.gpgSign=false",
        "commit",
        "--no-verify",
        "-m",
        f"Publish verified Pages transaction for {commit}",
    ] in calls
    push = next(arguments for arguments in calls if arguments[:2] == ["git", "push"])
    assert push == ["git", "push", "origin", f"{commit}:gh-pages"]


def test_pages_transaction_rerun_with_identical_tree_is_idempotent(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("prepare-pages-transaction.py")
    base_commit = "5" * 40
    calls: list[list[str]] = []
    events: list[str] = []

    monkeypatch.setattr(module, "ROOT", tmp_path)
    monkeypatch.setattr(module, "_mike_executable", lambda: "mike")

    def fake_run(arguments: list[str], *, cwd: Path) -> str:
        del cwd
        calls.append(arguments)
        if arguments[:4] == ["git", "worktree", "add", "--detach"]:
            Path(arguments[4]).mkdir(parents=True)
        elif arguments == ["git", "rev-parse", "FETCH_HEAD"]:
            return base_commit
        elif arguments == ["git", "status", "--porcelain=v1", "--untracked-files=all"]:
            return " M index.html"
        elif arguments == ["git", "rev-parse", f"{base_commit}^{{tree}}"] or arguments == [
            "git",
            "write-tree",
        ]:
            return "same-tree"
        elif arguments[:2] == ["git", "push"]:
            events.append("push")
        return ""

    def fake_subprocess_run(arguments, **kwargs):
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
            "materialize_immutable_assets": staticmethod(
                lambda source, checkout: events.append("root-assets") or []
            ),
        },
    )
    release_assets = type(
        "ReleaseAssets",
        (),
        {
            "materialize_release_assets": staticmethod(
                lambda **kwargs: events.append("release-assets")
            )
        },
    )
    rewrite = type(
        "Rewrite",
        (),
        {
            "rewrite_pages_candidate_links": staticmethod(
                lambda checkout, source_commit: events.append("link-rewrite")
            )
        },
    )

    def export_ref(revision: str, output: Path, *, root: Path) -> None:
        assert revision == base_commit
        output.relative_to(root)
        events.append("site-export")
        for relative in module.REQUIRED_SITE_FILES:
            path = output / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(relative, encoding="utf-8")

    export_site = type("ExportSite", (), {"export_ref": staticmethod(export_ref)})

    def fake_module(name: str, relative: str):
        del relative
        return {
            "root_assets": root_assets,
            "release_assets": release_assets,
            "link_rewrite": rewrite,
            "export_site": export_site,
        }[name]

    monkeypatch.setattr(module, "_module", fake_module)
    monkeypatch.setattr(
        module,
        "_verify_fixed_release",
        lambda checkout: events.append("fixed-release") or base_commit,
    )
    monkeypatch.setattr(module.subprocess, "run", fake_subprocess_run)
    monkeypatch.setattr(module, "_run", fake_run)

    published = module._prepare_candidate(
        mode="stable",
        candidate="pages-test-rerun",
        dist=tmp_path / "dist",
        receipt=tmp_path / "release-receipt.json",
        source_commit=base_commit,
    )

    assert published == base_commit
    assert events == [
        "root-assets",
        "release-assets",
        "fixed-release",
        "link-rewrite",
        "site-export",
        "fixed-release",
    ]
    assert not any(arguments[:2] == ["git", "push"] for arguments in calls)
    assert not any(arguments[:2] == ["git", "commit"] for arguments in calls)


def test_pages_transaction_reports_captured_command_stderr(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("prepare-pages-transaction.py")

    def fail_run(arguments: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        del kwargs
        raise subprocess.CalledProcessError(
            1,
            arguments,
            output="",
            stderr="fatal: author identity unknown\n",
        )

    monkeypatch.setattr(module.subprocess, "run", fail_run)

    with pytest.raises(
        module.PagesTransactionError,
        match=r"git commit --amend.*fatal: author identity unknown",
    ):
        module._run(["git", "commit", "--amend"], cwd=tmp_path)


def test_pages_transaction_gate_failure_never_pushes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    module = _script("prepare-pages-transaction.py")
    calls: list[list[str]] = []

    monkeypatch.setattr(module, "ROOT", tmp_path)
    monkeypatch.setattr(module, "_mike_executable", lambda: "mike")

    def fake_run(arguments: list[str], *, cwd: Path) -> str:
        del cwd
        calls.append(arguments)
        if arguments[:4] == ["git", "worktree", "add", "--detach"]:
            Path(arguments[4]).mkdir(parents=True)
        if arguments == ["git", "rev-parse", "FETCH_HEAD"]:
            return "6" * 40
        return ""

    def fake_subprocess_run(arguments, **kwargs):
        del kwargs
        if arguments[:2] == ["git", "show-ref"]:
            return subprocess.CompletedProcess(arguments, 0, "", "")
        if arguments[:3] == ["git", "worktree", "remove"]:
            return subprocess.CompletedProcess(arguments, 0, "", "")
        if arguments[:3] == ["git", "branch", "-D"]:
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

    def reject_release(**kwargs) -> None:
        del kwargs
        raise module.PagesTransactionError("release receipt gate failed")

    release_assets = type(
        "ReleaseAssets",
        (),
        {"materialize_release_assets": staticmethod(reject_release)},
    )

    def fake_module(name: str, relative: str):
        del relative
        return {
            "root_assets": root_assets,
            "release_assets": release_assets,
        }[name]

    monkeypatch.setattr(module, "_module", fake_module)
    monkeypatch.setattr(module.subprocess, "run", fake_subprocess_run)
    monkeypatch.setattr(module, "_run", fake_run)

    with pytest.raises(module.PagesTransactionError, match="receipt gate failed"):
        module._prepare_candidate(
            mode="stable",
            candidate="pages-test",
            dist=tmp_path / "dist",
            receipt=tmp_path / "release-receipt.json",
            source_commit="4" * 40,
        )

    assert not any(arguments[:2] == ["git", "push"] for arguments in calls)
