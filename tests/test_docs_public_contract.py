"""Validate public API examples and product documentation boundaries."""

from __future__ import annotations

import ast
import csv
import hashlib
import inspect
import re
import tomllib
from pathlib import Path

import pytest
import yaml

from glycornascout.api import GlycoRNAScout
from glycornascout.results import ResultRepository

ROOT = Path(__file__).resolve().parents[1]
PAGES = sorted([*ROOT.glob("README*.md"), *(ROOT / "docs").rglob("*.md")])
PYTHON_FENCE = re.compile(r"^\s*```python[^\n]*\n(.*?)^\s*```[^\S\n]*$", re.M | re.S)
_VALUE = object()
REAL_RESULT_HASHES = {
    "candidate-annotations.json": (
        "a856391160d73df66b8e8a5b9bb4d76cdb049a8fce805395445b780fd07d8acd"
    ),
    "candidates.tsv": "45a92c071590badf8dd035bacf8b4f4f9d31eba7392b4c43f4086315e5087405",
    "evidence.tsv": "5f946c58fc27d0d091e7a6e81defe6e20064d67bf2262f6edc38efbd670f37c6",
}
PUBLIC_REPOSITORY_URL = "https://github.com/QuaSiMoDooooo/glycornascout"
WRONG_REPOSITORY_URL = "https://github.com/QuaSiMoDoooooo/glycornascout"


def _python_blocks() -> list[tuple[Path, str]]:
    return [
        (page, match.group(1))
        for page in PAGES
        for match in PYTHON_FENCE.finditer(page.read_text(encoding="utf-8"))
    ]


def _first_yaml_document(page: Path) -> dict[str, object]:
    match = re.search(
        r"^\s*```ya?ml[^\n]*\n(.*?)^\s*```[^\S\n]*$",
        page.read_text("utf-8"),
        re.M | re.S,
    )
    assert match is not None, page
    payload = yaml.safe_load(match.group(1))
    assert isinstance(payload, dict), page
    return payload


def _bind_call(signature: inspect.Signature, call: ast.Call) -> None:
    positional = [_VALUE for _ in call.args]
    keywords: dict[str, object] = {}
    for keyword in call.keywords:
        if keyword.arg is None:
            continue
        keywords[keyword.arg] = _VALUE
    signature.bind(*positional, **keywords)


def _bound_signature(function: object, owner: type[object]) -> inspect.Signature:
    return inspect.signature(function.__get__(object(), owner))  # type: ignore[attr-defined]


def test_public_python_examples_bind_to_current_api() -> None:
    assert _python_blocks()
    for page, block in _python_blocks():
        if "GlycoRNAScout" not in block and "client." not in block and "repository." not in block:
            continue
        tree = ast.parse(block, filename=str(page))
        clients: set[str] = set()
        repositories: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, (ast.Assign, ast.AnnAssign)):
                value = node.value
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                if (
                    isinstance(value, ast.Call)
                    and isinstance(value.func, ast.Name)
                    and value.func.id == "GlycoRNAScout"
                ):
                    _bind_call(inspect.signature(GlycoRNAScout), value)
                    clients.update(target.id for target in targets if isinstance(target, ast.Name))
                if (
                    isinstance(value, ast.Call)
                    and isinstance(value.func, ast.Attribute)
                    and value.func.attr == "results"
                ):
                    repositories.update(
                        target.id for target in targets if isinstance(target, ast.Name)
                    )
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
                continue
            owner = node.func.value
            if not isinstance(owner, ast.Name):
                continue
            if owner.id in clients:
                method = getattr(GlycoRNAScout, node.func.attr, None)
                assert method is not None, (page, node.func.attr)
                _bind_call(_bound_signature(method, GlycoRNAScout), node)
            elif owner.id in repositories:
                method = getattr(ResultRepository, node.func.attr, None)
                assert method is not None, (page, node.func.attr)
                _bind_call(_bound_signature(method, ResultRepository), node)


def test_public_examples_do_not_require_a_web_checkout() -> None:
    text = "\n".join(page.read_text(encoding="utf-8") for page in PAGES)
    assert 'GlycoRNAScout("/path/to/GlycoRNA_webserver")' not in text
    assert "export GLYCORNASCOUT_RUNTIME=" not in text
    assert "export GLYCO_PIPELINE_ROOT=" not in text


def test_public_docs_name_the_task_ready_reference_bundle() -> None:
    text = "\n".join(page.read_text(encoding="utf-8") for page in PAGES)
    assert "native-reference.zip" not in text
    assert "public-reference.zip" in text


@pytest.mark.parametrize(
    "relative",
    [
        "docs/input-schema.md",
        "docs/input-schema.zh.md",
        "docs/reference-auto-build.md",
        "docs/reference-auto-build.zh.md",
    ],
)
def test_custom_reference_root_documents_the_source_only_boundary(relative: str) -> None:
    text = (ROOT / relative).read_text(encoding="utf-8")
    assert "source-only" in text
    assert "built/" in text
    assert "validated-reference.json" in text
    assert "public-reference.zip" in text


def test_public_docs_do_not_name_a_nonexistent_rerun_command() -> None:
    text = "\n".join(page.read_text(encoding="utf-8") for page in PAGES)
    assert "glycornascout-rerun" not in text


def test_changelog_has_one_unreleased_section_after_format_guidance() -> None:
    text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    headings = re.findall(r"^## (?:\[Unreleased\]|Unreleased)[ \t]*$", text, re.MULTILINE)
    assert headings == ["## [Unreleased]"]
    assert text.index("The format follows") < text.index("## [Unreleased]")


def test_python_minimum_matches_runtime_ci_packaging_and_docs() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    metadata = project["project"]
    assert metadata["requires-python"] == ">=3.11,<3.14"
    python_classifiers = {
        item
        for item in metadata["classifiers"]
        if item.startswith("Programming Language :: Python :: 3.")
    }
    assert python_classifiers == {
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
    }

    expected_matrix = 'python-version: ["3.11", "3.12", "3.13"]'
    for workflow in (".github/workflows/ci.yml", ".github/workflows/wheel-gate.yml"):
        text = (ROOT / workflow).read_text(encoding="utf-8")
        assert expected_matrix in text
        assert '"3.10"' not in text

    assert not (ROOT / "recipes/meta.yaml").exists()
    for relative in ("environment.yml",):
        normalized = re.sub(r"\s+", "", (ROOT / relative).read_text(encoding="utf-8").casefold())
        assert "python>=3.11,<3.14" in normalized
    for relative in ("docs/installation.md", "docs/installation.zh.md"):
        assert "Python 3.11" in (ROOT / relative).read_text(encoding="utf-8")


def test_release_workflows_trigger_glob_tags_and_validate_semver() -> None:
    expected = '"v[0-9]*.[0-9]*.[0-9]*"'
    docs = (ROOT / ".github/workflows/docs.yml").read_text(encoding="utf-8")
    assert "tags:" not in docs
    publish = (ROOT / ".github/workflows/publish.yml").read_text(encoding="utf-8")
    assert expected in publish
    assert '"v[0-9]+.[0-9]+.[0-9]+*"' not in publish
    assert "verify-release-artifacts.py --tag" in publish
    assert "Dispatch and await stable Documentation workflow" in publish
    assert "scripts/dispatch-pages-release.py" in publish
    assert not (ROOT / ".github/workflows/stable-docs.yml").exists()
    assert "publish-release" in publish
    assert "scripts/publish-github-release.py" in publish


def test_public_install_commands_use_the_current_github_release() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    version = project["project"]["version"]
    wheel = f"glycornascout-{version}-py3-none-manylinux_2_39_x86_64.whl"
    for relative in (
        "docs/installation.md",
        "docs/installation.zh.md",
    ):
        text = (ROOT / relative).read_text(encoding="utf-8")
        assert "GitHub Releases" in text, relative
        assert wheel in text, relative
        assert f"gh release download v{version}" in text, relative
        assert f"sha256sum -c glycornascout-{version}-SHA256SUMS" in text, relative
        assert f"glycornascout-{version}-release-receipt.json" in text, relative
        assert "optional" in text.casefold() or "可选" in text, relative
        assert "assets/dist/" not in text, relative
        assert "python -m pip install glycornascout" not in text, relative
        assert "has not been published yet" not in text, relative
        assert "尚未发布" not in text, relative
        assert "尚未正式发布" not in text, relative
        assert "0.1.0" not in text, relative
    for relative, installation_link in (
        ("README.md", "installation.md"),
        ("docs/index.md", "installation.md"),
        ("docs/index.zh.md", "installation.zh.md"),
        ("docs/quickstart.md", "installation.md"),
        ("docs/quickstart.zh.md", "installation.zh.md"),
    ):
        text = (ROOT / relative).read_text(encoding="utf-8")
        assert "GitHub Releases" in text, relative
        assert installation_link in text, relative
        assert f"v{version}" in text, relative
        assert f"gh release download v{version}" not in text, relative
        assert f"sha256sum -c glycornascout-{version}-SHA256SUMS" not in text, relative
        assert f"glycornascout-{version}-release-receipt.json" not in text, relative
        assert "assets/dist/" not in text, relative
        assert "python -m pip install glycornascout" not in text, relative
        assert "has not been published yet" not in text, relative
        assert "尚未发布" not in text, relative
        assert "尚未正式发布" not in text, relative
        assert "0.1.0" not in text, relative
    for relative in (
        "docs/tutorials/wga-glycorna-profiling.md",
        "docs/tutorials/wga-glycorna-profiling.zh.md",
        "docs/tutorials/glycorna-rt-stop-mapping.md",
        "docs/tutorials/glycorna-rt-stop-mapping.zh.md",
    ):
        text = (ROOT / relative).read_text(encoding="utf-8")
        assert "GitHub Releases" in text, relative
        assert "assets/dist/" not in text, relative
        assert "python -m pip install glycornascout" not in text, relative
    for relative in (
        "README.md",
        "docs/installation.md",
        "docs/installation.zh.md",
    ):
        text = (ROOT / relative).read_text(encoding="utf-8")
        normalized = " ".join(text.split())
        assert version in normalized
        assert "GitHub Releases" in normalized


@pytest.mark.parametrize(
    "name",
    [
        "tutorials/glycorna-rt-stop-mapping.md",
        "tutorials/glycorna-rt-stop-mapping.zh.md",
    ],
)
def test_site_tutorial_matches_export_and_receipt_species_contract(name: str) -> None:
    text = (ROOT / "docs" / name).read_text(encoding="utf-8")
    assert "Candidate-000001" in text
    assert "annotation_locus\tdescription" in text
    assert '"requested_species": null' in text
    assert '"requested_species": "human"' not in text


@pytest.mark.parametrize(
    "name",
    [
        "tutorials/wga-glycorna-profiling.md",
        "tutorials/wga-glycorna-profiling.zh.md",
    ],
)
def test_rna_tutorial_matches_receipt_species_contract(name: str) -> None:
    text = (ROOT / "docs" / name).read_text(encoding="utf-8")
    assert '"requested_species": null' in text
    assert '"requested_species": "mouse"' not in text


@pytest.mark.parametrize("name", ["support-matrix.md", "support-matrix.zh.md"])
def test_support_matrix_names_every_core_workflow_and_species(name: str) -> None:
    from glycornascout.catalog import CORE_SPECIES, WORKFLOWS
    from glycornascout.prepared_roles import REQUIRED_ROLES

    text = (ROOT / "docs" / name).read_text(encoding="utf-8")
    assert all(workflow.name in text for workflow in WORKFLOWS)
    assert all(species in text for species in CORE_SPECIES)
    assert "91" in text
    assert "84" in text
    for workflow in WORKFLOWS:
        row = next(line for line in text.splitlines() if line.startswith(f"| {workflow.name} |"))
        for role in REQUIRED_ROLES[workflow.public_id]:
            assert f"`{role}`" in row, (name, workflow.public_id, role)


def test_support_matrix_matches_the_executable_auto_build_matrix(tmp_path: Path) -> None:
    """Keep the public workflow matrix tied to the packaged planner, not prose alone."""
    from glycornascout.autobuild import AutoBuildManager
    from glycornascout.catalog import CORE_SPECIES, WORKFLOWS, supported_combinations
    from glycornascout.runtime import discover_runtime

    expected = {(workflow.public_id, species) for workflow in WORKFLOWS for species in CORE_SPECIES}
    assert set(supported_combinations()) == expected

    manager = AutoBuildManager(discover_runtime())
    plans = [
        manager.plan(
            workflow.public_id,
            species,
            tmp_path / f"{workflow.public_id}-{species}",
            allow_network=False,
        )
        for workflow in WORKFLOWS
        for species in CORE_SPECIES
    ]
    assert len(plans) == 91
    assert all(plan.executable for plan in plans)
    assert all(plan.manual_required == [] for plan in plans)
    assert {(plan.workflow, plan.species.canonical) for plan in plans} == expected


@pytest.mark.parametrize(
    "relative",
    [
        "README.md",
        "docs/quickstart.md",
        "docs/quickstart.zh.md",
        "docs/input-schema.md",
        "docs/input-schema.zh.md",
        "docs/tutorials/glycorna-rt-stop-mapping.md",
        "docs/tutorials/glycorna-rt-stop-mapping.zh.md",
        "docs/tutorials/wga-glycorna-profiling.md",
        "docs/tutorials/wga-glycorna-profiling.zh.md",
    ],
)
def test_default_public_analysis_examples_use_a_self_contained_reference(relative: str) -> None:
    payload = _first_yaml_document(ROOT / relative)
    reference = payload["reference"]
    assert isinstance(reference, dict)
    assert reference["mode"] == "custom"
    assert str(reference["bundle"]).endswith("public-reference.zip")


@pytest.mark.parametrize("name", ["rna-analysis.yml", "site-analysis.yml"])
def test_public_example_configs_use_a_generated_bundle(name: str) -> None:
    payload = yaml.safe_load((ROOT / "examples" / name).read_text(encoding="utf-8"))
    assert isinstance(payload, dict)
    assert payload["reference"]["mode"] == "custom"
    assert payload["reference"]["bundle"].endswith("public-reference.zip")


def test_public_real_result_files_are_published_with_stable_hashes() -> None:
    from glycornascout.examples import EXAMPLE_FILES

    repository_copy = ROOT / "examples/results/wga-pmn-real-subset"
    site_copy = ROOT / "docs/assets/examples/wga-pmn-real-subset"
    packaged_copy = ROOT / "src/glycornascout/resources/examples/wga-pmn-real-subset"
    for name, expected in REAL_RESULT_HASHES.items():
        repository = repository_copy / name
        published = site_copy / name
        packaged = packaged_copy / "analysis/result" / name
        assert repository.is_file()
        assert published.is_file()
        assert packaged.is_file()
        assert repository.read_bytes() == published.read_bytes()
        assert repository.read_bytes() == packaged.read_bytes()
        assert hashlib.sha256(repository.read_bytes()).hexdigest() == expected
    assert (
        hashlib.sha256((repository_copy / "README.md").read_bytes()).hexdigest()
        == (EXAMPLE_FILES["README.md"])
    )
    assert (repository_copy / "README.md").read_bytes() == (
        packaged_copy / "README.md"
    ).read_bytes()

    with (repository_copy / "candidates.tsv").open(encoding="utf-8", newline="") as stream:
        candidates = list(csv.DictReader(stream, delimiter="\t"))
    with (repository_copy / "evidence.tsv").open(encoding="utf-8", newline="") as stream:
        evidence = list(csv.DictReader(stream, delimiter="\t"))
    assert len(candidates) == len(evidence) == 39
    assert candidates[0]["candidate_id"] == "Candidate-000001"
    assert candidates[0]["rna_id"] == "URS00027E1AA4_10090"


def test_public_repository_identity_is_consistent() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    urls = project["project"]["urls"]
    assert urls["Repository"] == PUBLIC_REPOSITORY_URL
    assert urls["Issues"] == f"{PUBLIC_REPOSITORY_URL}/issues"
    assert urls["Changelog"] == f"{PUBLIC_REPOSITORY_URL}/blob/main/CHANGELOG.md"

    public_metadata = (
        "CITATION.cff",
        "mkdocs.yml",
        "pyproject.toml",
        "docs/troubleshooting.md",
        "docs/troubleshooting.zh.md",
    )
    for relative in public_metadata:
        content = (ROOT / relative).read_text(encoding="utf-8")
        assert PUBLIC_REPOSITORY_URL in content, relative
        assert WRONG_REPOSITORY_URL not in content, relative
