import json
import runpy
from pathlib import Path
from typing import cast

import pytest
import yaml

from glycornascout.catalog import NATIVE_TEMPLATE_WORKFLOWS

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


EXCLUDED_PUBLIC_PAGES = {
    "architecture.md",
    "testing.md",
    "PROCESS.md",
    "release.md",
    "contributing.md",
}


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


def test_maintenance_pages_are_excluded_from_public_documentation() -> None:
    config = _load_mkdocs()
    excluded = {line.strip() for line in str(config["exclude_docs"]).splitlines() if line.strip()}
    expected = {
        path if suffix == ".md" else path.removesuffix(".md") + suffix
        for path in EXCLUDED_PUBLIC_PAGES
        for suffix in (".md", ".zh.md")
    }
    assert excluded == expected
    assert _nav_files(config["nav"]).isdisjoint(expected)
    chinese = next(lang for lang in _i18n_config()["languages"] if lang["locale"] == "zh")
    assert "Development" not in chinese["nav_translations"]


def test_i18n_uses_english_root_and_chinese_subdirectory() -> None:
    config = _i18n_config()
    languages = {language["locale"]: language for language in config["languages"]}
    assert config["docs_structure"] == "suffix"
    assert languages["en"]["default"] is True
    assert languages["en"]["link"] == "/"
    assert languages["zh"]["name"] == "中文"
    assert languages["zh"]["link"] == "/zh/"
    assert languages["zh"]["nav_translations"]["Home"] == "首页"


def test_versioned_docs_keep_development_and_release_channels_separate() -> None:
    config = _load_mkdocs()
    assert config["extra"]["version"]["provider"] == "mike"
    assert config["extra"]["version"]["default"] == "latest"
    workflow = yaml.safe_load((ROOT / ".github/workflows/docs.yml").read_text(encoding="utf-8"))
    steps = workflow["jobs"]["docs"]["steps"]
    commands = {
        step["name"]: step.get("run", "")
        for step in steps
        if isinstance(step, dict) and "name" in step
    }
    development = commands["Assemble and publish one verified development Pages transaction"]
    assert "scripts/prepare-pages-transaction.py" in development
    assert "--mode dev" in development
    assert "latest" not in development
    release = commands["Assemble and publish one verified release Pages transaction"]
    assert "scripts/prepare-pages-transaction.py" in release
    assert "--mode stable" in release
    assert '--source-commit "${RELEASE_COMMIT}"' in release
    assert "--dist" not in release
    publish = yaml.safe_load((ROOT / ".github/workflows/publish.yml").read_text(encoding="utf-8"))
    release_job = publish["jobs"]["docs-release"]
    assert {"build", "release-gate", "publish-release"} <= set(release_job["needs"])
    release_commands = {
        step["name"]: step.get("run", "")
        for step in release_job["steps"]
        if isinstance(step, dict) and "name" in step
    }
    assert (
        "scripts/dispatch-pages-release.py"
        in release_commands["Dispatch and await stable Documentation workflow"]
    )
    assert all(
        str(step.get("uses", "")) != "actions/deploy-pages@v4"
        for step in release_job["steps"]
        if isinstance(step, dict)
    )
    assert workflow["concurrency"] == {
        "group": "docs-gh-pages",
        "cancel-in-progress": False,
    }
    assert "actions/deploy-pages@v4" in {
        step.get("uses") for step in steps if isinstance(step, dict)
    }


def test_latest_alias_targets_only_the_newest_stable_release() -> None:
    module = runpy.run_path(str(ROOT / "scripts/sync-latest-doc-alias.py"))
    versions = [
        {"version": "dev", "aliases": []},
        {"version": "0.1.0", "aliases": []},
        {"version": "0.2.0", "aliases": ["latest"]},
    ]
    assert module["_stable_release"](versions) == "0.2.0"
    assert module["_latest_owners"](versions) == ["0.2.0"]


def test_documentation_language_links_preserve_the_release_channel() -> None:
    module = runpy.run_path(str(ROOT / "scripts/sync-latest-doc-alias.py"))
    valid = """
    <link rel="canonical" href="https://example.test/glycornascout/0.1.0/">
    <link rel="alternate" href="/glycornascout/0.1.0/" hreflang="en">
    <link rel="alternate" href="/glycornascout/0.1.0/zh/" hreflang="zh">
    """
    module["_assert_html_contract"](valid, version="0.1.0")
    with pytest.raises(RuntimeError, match="alternate escapes release"):
        module["_assert_html_contract"](
            valid.replace("/glycornascout/0.1.0/zh/", "/glycornascout/dev/zh/"),
            version="0.1.0",
        )


def test_all_public_workflow_names_match_navigation_and_bilingual_pages() -> None:
    expected = {
        f"workflows/{item.public_id.lower()}.md": item.name for item in NATIVE_TEMPLATE_WORKFLOWS
    }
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
    check("doc", '<a href="workflows/glycorna-rt-stop-mapping/">GlycoRNA RT-stop mapping</a>')
    with pytest.raises(SystemExit, match="obsolete workflow name"):
        check("doc", '<a href="workflows/glycorna-rt-stop-mapping/">Cell21 RT-stop</a>')


def test_built_name_check_keeps_historical_process_log_out_of_scope() -> None:
    module = runpy.run_path(str(ROOT / "scripts/verify-docs-i18n.py"))
    is_process = module["_is_historical_process_location"]
    search_fields = module["_search_index_fields"]
    assert is_process("PROCESS/")
    assert is_process("zh/PROCESS/")
    assert is_process("PROCESS/index.html")
    assert is_process("PROCESS/#2026-12-21t2140030800")
    assert is_process("zh/PROCESS/#2026-12-21t2140030800")
    assert not is_process("tools/")
    assert not is_process("zh/workflows/glycorna-rt-stop-mapping/")
    assert search_fields("PROCESS/#2026-12-23t1652400800") == ()
    assert search_fields("zh/PROCESS/#2026-12-23t1652400800") == ()
    assert search_fields("tools/") == ("title", "text")


def test_built_site_rejects_banned_public_phrases(tmp_path: Path) -> None:
    check = runpy.run_path(str(ROOT / "scripts/verify-docs-i18n.py"))[
        "_check_banned_public_phrases"
    ]
    site = tmp_path / "site"
    search = site / "search"
    search.mkdir(parents=True)
    page = site / "index.html"
    search_index = search / "search_index.json"
    sitemap = site / "sitemap.xml"
    page.write_text(
        "<main>Developmental biology and development studies.</main>",
        encoding="utf-8",
    )
    search_index.write_text(json.dumps({"docs": []}), encoding="utf-8")
    sitemap.write_text("<urlset></urlset>", encoding="utf-8")
    check(site)

    page.write_text("<main>source-preview procedure</main>", encoding="utf-8")
    with pytest.raises(SystemExit, match="banned public phrase"):
        check(site)

    page.write_text(
        "<main>A successful plan does not imply later upstream availability.</main>",
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="banned public phrase"):
        check(site)

    page.write_text("<main>显著 Motif 数为 0 不是执行失败。</main>", encoding="utf-8")
    with pytest.raises(SystemExit, match="banned public phrase"):
        check(site)

    page.write_text("<main>Welcome</main>", encoding="utf-8")
    search_index.write_text(
        json.dumps({"docs": [{"text": "开发预览"}]}, ensure_ascii=False),
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="banned public phrase"):
        check(site)

    search_index.write_text(json.dumps({"docs": []}), encoding="utf-8")
    sitemap.write_text(
        "<urlset><url><loc>https://example.test/preview/</loc></url></urlset>",
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="banned public phrase"):
        check(site)


def test_built_site_rejects_development_navigation_group(tmp_path: Path) -> None:
    check = runpy.run_path(str(ROOT / "scripts/verify-docs-i18n.py"))["_check_public_navigation"]
    site = tmp_path / "site"
    site.mkdir()
    page = site / "index.html"
    page.write_text(
        "<nav><a>Dev</a><a>Home</a></nav><main>Development studies</main>",
        encoding="utf-8",
    )
    check(site)

    page.write_text("<nav><span>Development</span></nav>", encoding="utf-8")
    with pytest.raises(SystemExit, match="forbidden public navigation label"):
        check(site)


def test_built_sitemap_requires_real_bilingual_alternates(tmp_path: Path) -> None:
    check = runpy.run_path(str(ROOT / "scripts/verify-docs-i18n.py"))["_check_bilingual_sitemap"]
    sitemap = tmp_path / "sitemap.xml"
    sitemap.write_text(
        """<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9"
 xmlns:xhtml="http://www.w3.org/1999/xhtml"><url>
 <loc>https://example.test/glycornascout/docker/</loc>
 <xhtml:link rel="alternate" hreflang="en"
  href="https://example.test/glycornascout/docker/"/>
 <xhtml:link rel="alternate" hreflang="zh"
  href="https://example.test/glycornascout/zh/docker/"/>
</url></urlset>""",
        encoding="utf-8",
    )
    assert check(sitemap) == 1

    sitemap.write_text(
        sitemap.read_text(encoding="utf-8").replace("/zh/", "zh/"),
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="Chinese alternate"):
        check(sitemap)


def test_theme_sitemap_override_normalizes_version_url() -> None:
    config = _load_mkdocs()
    theme = config["theme"]
    assert theme["custom_dir"] == "overrides"
    template = (ROOT / "overrides" / "sitemap.xml").read_text(encoding="utf-8")
    assert 'if site_url and not site_url.endswith("/")' in template
    assert "config.site_url ~" not in template
    assert "site_url ~ i18n_file.url" in template


def test_built_site_internal_links_and_anchors_are_checked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    check_links = runpy.run_path(str(ROOT / "scripts/verify-docs-i18n.py"))["_check_internal_links"]
    monkeypatch.chdir(tmp_path)
    site = Path("site")
    guide = site / "guide"
    guide.mkdir(parents=True)
    (site / "index.html").write_text(
        '<a href="guide/#install">Install</a>',
        encoding="utf-8",
    )
    (guide / "index.html").write_text(
        '<h2 id="install">Install</h2>',
        encoding="utf-8",
    )
    assert check_links(site) == 1

    (guide / "index.html").write_text(
        '<h2 id="different">Install</h2>',
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="missing anchor"):
        check_links(site)

    (site / "index.html").write_text(
        '<a href="missing/">Missing</a>',
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match=r"broken internal link in index\.html"):
        check_links(site)
