import importlib.util
from pathlib import Path
from types import ModuleType


def _metadata_gate() -> ModuleType:
    path = Path(__file__).parents[1] / "scripts/check-release-metadata.py"
    spec = importlib.util.spec_from_file_location("check_release_metadata", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_release_metadata_gate_accepts_complete_metadata(tmp_path: Path) -> None:
    for relative in ("pyproject.toml", "CITATION.cff", "recipes/meta.yaml"):
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("https://github.com/owner/project\n", encoding="utf-8")
    assert _metadata_gate().findings(tmp_path) == []


def test_release_metadata_gate_reports_every_placeholder(tmp_path: Path) -> None:
    (tmp_path / "pyproject.toml").write_text(
        'email = "author@example.invalid"\n'
        'repository = "https://github.com/example/glycornascout"\n',
        encoding="utf-8",
    )
    (tmp_path / "CITATION.cff").write_text(
        'repository-code: "https://github.com/example/glycornascout"\n',
        encoding="utf-8",
    )
    recipe = tmp_path / "recipes/meta.yaml"
    recipe.parent.mkdir()
    recipe.write_text("sha256: TO_BE_FILLED_AT_RELEASE\n", encoding="utf-8")

    issues = _metadata_gate().findings(tmp_path)

    assert len(issues) == 4
    assert {issue["path"] for issue in issues} == {
        "pyproject.toml",
        "CITATION.cff",
        "recipes/meta.yaml",
    }
