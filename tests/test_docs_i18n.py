import runpy
from pathlib import Path
from typing import cast

import pytest
import yaml

from glycornascout.catalog import WORKFLOWS

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"


class _MkDocsLoader(yaml.SafeLoader):
    pass


def _construct_env(loader: yaml.SafeLoader, node: yaml.Node) -> object:
    values = loader.construct_sequence(node, deep=True)
    return values[-1] if values else None


_MkDocsLoader.add_constructor("!ENV", _construct_env)


def _load_mkdocs() -> dict[str, object]:
    return cast(
        dict[str, object],
        yaml.load(
            (ROOT / "mkdocs.yml").read_text(encoding="utf-8"),
            Loader=_MkDocsLoader,
        ),
    )


def _nav_files(items: object) -> set[str]:
    paths: set[str] = set()
    if isinstance(items, list):
        for item in items:
            paths.update(_nav_files(item))
    elif isinstance(items, dict):
        for value in items.values():
            paths.update(_nav_files(value))
    elif isinstance(items, str) and items.endswith(".md"):
        paths.add(items)
    return paths


def _i18n_config() -> dict[str, object]:
    config = _load_mkdocs()
    for plugin in config["plugins"]:
        if isinstance(plugin, dict) and "i18n" in plugin:
            return plugin["i18n"]
    raise AssertionError("mkdocs.yml has no i18n plugin configuration")


def test_every_document_has_a_chinese_translation() -> None:
    english = {
        path.relative_to(DOCS).as_posix()
        for path in DOCS.rglob("*.md")
        if not path.name.endswith(".zh.md")
    }
    chinese = {
        str(path.relative_to(DOCS)).removesuffix(".zh.md") + ".md" for path in DOCS.rglob("*.zh.md")
    }
    assert english == chinese


def test_every_navigation_page_is_translated() -> None:
    config = _load_mkdocs()
    missing = [
        path
        for path in sorted(_nav_files(config["nav"]))
        if not (DOCS / path).with_name((DOCS / path).stem + ".zh.md").is_file()
    ]
    assert missing == []


def test_i18n_uses_english_root_and_chinese_subdirectory() -> None:
    config = _i18n_config()
    languages = {language["locale"]: language for language in config["languages"]}
    assert config["docs_structure"] == "suffix"
    assert languages["en"]["default"] is True
    assert languages["en"]["link"] == "/"
    assert languages["zh"]["name"] == "中文"
    assert languages["zh"]["link"] == "/zh/"
    assert languages["zh"]["nav_translations"]["Home"] == "首页"


def test_all_public_workflow_names_match_navigation_and_bilingual_pages() -> None:
    expected = {f"workflows/{item.id}.md": item.name for item in WORKFLOWS}
    nav = next(entry["Workflows"] for entry in _load_mkdocs()["nav"] if "Workflows" in entry)
    observed = {path: label for entry in nav for label, path in entry.items() if path in expected}
    assert observed == expected
    chinese = next(lang for lang in _i18n_config()["languages"] if lang["locale"] == "zh")
    for path, name in expected.items():
        assert chinese["nav_translations"].get(name, name) == name
        for suffix in (".md", ".zh.md"):
            page = (DOCS / path).with_suffix(suffix)
            assert page.read_text(encoding="utf-8").splitlines()[0] == f"# {name}"
        for index in ("index.md", "index.zh.md"):
            assert f"[{name}]({Path(path).name})" in (DOCS / "workflows" / index).read_text(
                encoding="utf-8"
            )


def test_built_name_check_distinguishes_display_text_from_urls() -> None:
    check = runpy.run_path(str(ROOT / "scripts/verify-docs-i18n.py"))["_check_visible_names"]
    check("doc", '<a href="workflows/cell21/">GlycoRNA RT-stop mapping</a>')
    with pytest.raises(SystemExit, match="obsolete workflow name"):
        check("doc", '<a href="workflows/cell21/">Cell21 RT-stop</a>')
