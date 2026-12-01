import hashlib
import importlib.util
from pathlib import Path
from types import ModuleType

import pytest


def _recipe_tool() -> ModuleType:
    path = Path(__file__).parents[1] / "scripts/update-conda-recipe.py"
    spec = importlib.util.spec_from_file_location("update_conda_recipe", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_update_recipe_changes_only_source_identity(tmp_path: Path) -> None:
    tool = _recipe_tool()
    recipe = tmp_path / "meta.yaml"
    recipe.write_text(
        """
source:
  url: https://example.invalid/old.tar.gz
  sha256: OLD

build:
  number: 0
""".lstrip(),
        encoding="utf-8",
    )
    digest = hashlib.sha256(b"source").hexdigest()
    tool.update_recipe(
        recipe,
        "https://downloads.example.org/glycornascout-0.1.0.tar.gz",
        digest,
    )
    text = recipe.read_text(encoding="utf-8")
    assert "https://downloads.example.org/glycornascout-0.1.0.tar.gz" in text
    assert f"sha256: {digest}" in text
    assert "build:\n  number: 0" in text


@pytest.mark.parametrize(
    "url",
    [
        "http://example.org/package.tar.gz",
        "https://user:secret@example.org/package.tar.gz",
    ],
)
def test_update_recipe_rejects_unsafe_source_urls(tmp_path: Path, url: str) -> None:
    tool = _recipe_tool()
    recipe = tmp_path / "meta.yaml"
    recipe.write_text(
        "source:\n  url: old\n  sha256: old\nbuild:\n  number: 0\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="credential-free HTTPS"):
        tool.update_recipe(recipe, url, "0" * 64)


def test_source_distribution_requires_one_archive(tmp_path: Path) -> None:
    tool = _recipe_tool()
    with pytest.raises(ValueError, match="found 0"):
        tool.source_distribution(tmp_path)
    first = tmp_path / "glycornascout-0.1.0.tar.gz"
    second = tmp_path / "glycornascout-0.2.0.tar.gz"
    first.write_bytes(b"a")
    second.write_bytes(b"b")
    with pytest.raises(ValueError, match="found 2"):
        tool.source_distribution(tmp_path)
