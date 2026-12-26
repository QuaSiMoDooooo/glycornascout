#!/usr/bin/env python3
# Purpose: Verify the built English and Chinese MkDocs outputs
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-14
"""Validate bilingual build output, search configuration and page switching."""

from __future__ import annotations

import argparse
import json
import re
import xml.etree.ElementTree as ET
from collections.abc import Iterator
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

from glycornascout.catalog import NATIVE_TEMPLATE_WORKFLOWS, WGA

OBSOLETE = re.compile(
    r"(?<![a-z0-9])(?:cell[\s_-]*(?:21|24)|(?:21|24)[\s_-]+cell|"
    r"surface[\s-]+seq|galnaz (?:exosome )?ont|"
    r"[no]-glycosylated (?:spcgrna|tnorna))(?![a-z0-9])",
    re.IGNORECASE,
)
HISTORICAL_PROCESS_PAGE = Path("PROCESS.md")
EXCLUDED_PUBLIC_PAGES = (
    Path("architecture.md"),
    Path("testing.md"),
    Path("PROCESS.md"),
    Path("release.md"),
    Path("contributing.md"),
)
EXCLUDED_PUBLIC_SLUGS = frozenset(page.stem for page in EXCLUDED_PUBLIC_PAGES)
BANNED_PUBLIC_PHRASES = (
    "development-only",
    "development preview",
    "development runtime",
    "dev preview",
    "source preview",
    "source-preview",
    "开发预览",
    "开发运行时",
    "源码预览",
    "preview",
    "预览",
    "not a general requirement",
    "not a universal sample count",
    "not a required sample count",
    "not an execution failure",
    "not self-contained",
    "neither is a completed-run receipt",
    "does not imply",
    "there is no separate public rerun command",
    "not intended to",
    "never falls back",
    "instead of falling back",
    "chemical proof",
    "rather than lowering the scientific gate",
    "rather than being replaced",
    "rather than querying",
    "not bundled",
    "not shipped",
    "never downloads",
    "never downloaded",
    "does not substitute",
    "never substitutes",
    "does not rewrite",
    "never rewrites",
    "does not replace",
    "never replace",
    "不是通用资源要求",
    "不是新研究必须使用的样本数",
    "不代表所有研究都使用相同样本数",
    "不是执行失败",
    "不存在额外的公开 rerun 子命令",
    "化学证明",
    "两者均不代表",
    "不会回退",
    "不会自动下载",
    "不会创建第二套环境",
    "不会复用其他来源的同名文件",
    "不会重复增加原始 source count",
    "不会用猜测",
    "不补造基因组位置",
    "不会破坏已有有效库",
    "不会被覆盖",
    "不会覆盖原始产物",
    "不会传入原生设计",
    "规划阶段不会解包",
    "不能与动作参数组合",
    "不适用于 RNA 级分析",
    "不适用于该模式",
)
FORBIDDEN_NAVIGATION = re.compile(
    r"(?<![a-z])development(?![a-z])|开发",
    re.IGNORECASE,
)
WHITESPACE = re.compile(r"\s+")
SITEMAP_NAMESPACE = {
    "sitemap": "http://www.sitemaps.org/schemas/sitemap/0.9",
    "xhtml": "http://www.w3.org/1999/xhtml",
}


class _VisibleText(HTMLParser):
    """Read rendered strings, ids and links without treating scripts as content."""

    def __init__(self) -> None:
        super().__init__()
        self.parts: list[str] = []
        self.navigation_parts: list[str] = []
        self.ids: set[str] = set()
        self.links: list[str] = []
        self.skip: str | None = None
        self.navigation_depth = 0

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag in {"script", "style"}:
            self.skip = tag
        if tag == "nav":
            self.navigation_depth += 1
        attributes = dict(attrs)
        identifier = attributes.get("id")
        if identifier:
            self.ids.add(identifier)
        if tag == "a" and attributes.get("href"):
            self.links.append(str(attributes["href"]))

    def handle_endtag(self, tag: str) -> None:
        if tag == self.skip:
            self.skip = None
        if tag == "nav" and self.navigation_depth:
            self.navigation_depth -= 1

    def handle_data(self, data: str) -> None:
        if self.skip is None:
            self.parts.append(data)
            if self.navigation_depth:
                self.navigation_parts.append(data)


def _check_visible_names(label: str, content: str) -> None:
    parser = _VisibleText()
    parser.feed(content)
    for text in parser.parts:
        if match := OBSOLETE.search(text):
            _fail(f"obsolete workflow name {match.group()!r} in {label}")


def _phrase_views(text: str) -> tuple[str, str]:
    normalized = WHITESPACE.sub(" ", text).strip().casefold()
    return normalized, WHITESPACE.sub("", normalized)


def _check_banned_phrases(label: str, content: str) -> None:
    normal, compact = _phrase_views(content)
    for phrase in BANNED_PUBLIC_PHRASES:
        phrase_normal, phrase_compact = _phrase_views(phrase)
        if phrase_normal in normal or phrase_compact in compact:
            _fail(f"banned public phrase {phrase!r} in {label}")


def _json_strings(value: object) -> Iterator[str]:
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for key, item in value.items():
            yield str(key)
            yield from _json_strings(item)
    elif isinstance(value, list):
        for item in value:
            yield from _json_strings(item)


def _check_banned_public_phrases(site: Path) -> None:
    for page in sorted(site.rglob("*.html")):
        if not page.is_file():
            continue
        parser = _VisibleText()
        parser.feed(page.read_text(encoding="utf-8"))
        _check_banned_phrases(
            str(page.relative_to(site)),
            " ".join(parser.parts),
        )

    search_index = site / "search" / "search_index.json"
    if not search_index.is_file():
        _fail(f"missing search index {search_index}")
    payload = json.loads(search_index.read_text(encoding="utf-8"))
    _check_banned_phrases("search index", "\n".join(_json_strings(payload)))

    sitemap = site / "sitemap.xml"
    if not sitemap.is_file():
        _fail(f"missing sitemap {sitemap}")
    _check_banned_phrases("sitemap.xml", sitemap.read_text(encoding="utf-8"))


def _check_public_navigation(site: Path) -> None:
    for page in sorted(site.rglob("*.html")):
        if not page.is_file():
            continue
        parser = _VisibleText()
        parser.feed(page.read_text(encoding="utf-8"))
        navigation = " ".join(parser.navigation_parts)
        if match := FORBIDDEN_NAVIGATION.search(navigation):
            _fail(
                f"forbidden public navigation label {match.group()!r} in {page.relative_to(site)}"
            )


def _is_historical_process_location(location: str) -> bool:
    """Identify the append-only process log and its Chinese search entries."""
    normalized = urlsplit(location).path.lstrip("/")
    if normalized.startswith("zh/"):
        normalized = normalized[3:]
    return normalized.rstrip("/") in {"PROCESS", "PROCESS/index.html"}


def _search_index_fields(location: str) -> tuple[str, ...]:
    """Return search fields subject to public workflow-name checks."""
    if _is_historical_process_location(location):
        return ()
    return ("title", "text")


def _default_pages(docs: Path) -> list[Path]:
    return sorted(
        path
        for path in docs.rglob("*.md")
        if not path.name.endswith(".zh.md") and path.relative_to(docs) not in EXCLUDED_PUBLIC_PAGES
    )


def _excluded_public_slug(location: str) -> str | None:
    """Return an excluded public slug when a site or search location uses one."""
    parts = [part for part in urlsplit(location).path.split("/") if part]
    if parts and parts[-1] in EXCLUDED_PUBLIC_SLUGS:
        return parts[-1]
    return None


def _check_excluded_public_pages(site: Path, docs: Path) -> None:
    """Reject excluded maintenance pages in the bilingual site output."""
    for page in EXCLUDED_PUBLIC_PAGES:
        relative = _page_url(docs, docs / page)
        for output in (site / relative, site / "zh" / relative):
            if output.exists():
                _fail(f"excluded maintenance page was generated: {output}")

    sitemap = site / "sitemap.xml"
    if not sitemap.is_file():
        _fail(f"missing sitemap {sitemap}")
    for location in re.findall(r"<loc>([^<]+)</loc>", sitemap.read_text(encoding="utf-8")):
        if slug := _excluded_public_slug(location):
            _fail(f"excluded maintenance page appears in sitemap: {slug}")


def _check_bilingual_sitemap(sitemap: Path) -> int:
    """Require every sitemap entry to link to its real English and Chinese page."""
    try:
        root = ET.parse(sitemap).getroot()
    except (ET.ParseError, OSError) as error:
        _fail(f"invalid sitemap {sitemap}: {error}")
    entries = root.findall("sitemap:url", SITEMAP_NAMESPACE)
    if not entries:
        _fail(f"sitemap has no URL entries: {sitemap}")
    for entry in entries:
        location = entry.findtext("sitemap:loc", default="", namespaces=SITEMAP_NAMESPACE)
        location_path = urlsplit(location).path
        if not location.startswith(("http://", "https://")) or not location_path.endswith("/"):
            _fail(f"sitemap loc is not an absolute page URL: {location!r}")
        alternates = {}
        for link in entry.findall("xhtml:link", SITEMAP_NAMESPACE):
            if link.get("rel") != "alternate":
                _fail(f"sitemap alternate has an unexpected rel: {location!r}")
            locale = link.get("hreflang", "")
            if locale in alternates:
                _fail(f"sitemap repeats the {locale!r} alternate: {location!r}")
            alternates[locale] = link.get("href", "")
        if set(alternates) != {"en", "zh"}:
            _fail(f"sitemap entry lacks en/zh alternates: {location!r}")
        english = urlsplit(alternates["en"])
        chinese = urlsplit(alternates["zh"])
        if (english.scheme, english.netloc) != (chinese.scheme, chinese.netloc):
            _fail(f"sitemap alternates use different origins: {location!r}")
        if not english.path.endswith("/") or not chinese.path.endswith("/"):
            _fail(f"sitemap alternates must be page URLs: {location!r}")
        english_parts = [part for part in english.path.split("/") if part]
        if english_parts and english_parts[0] == "glycornascout":
            prefix = "/glycornascout"
            suffix_parts = english_parts[1:]
        else:
            prefix = ""
            suffix_parts = english_parts
        expected_chinese = "/".join([prefix, "zh", *suffix_parts, ""])
        if chinese.path != expected_chinese:
            _fail(
                f"sitemap Chinese alternate has the wrong /zh/ path: "
                f"{alternates['zh']!r}; expected {expected_chinese!r}"
            )
        if location_path not in {english.path, chinese.path}:
            _fail(f"sitemap loc matches neither alternate: {location!r}")
    return len(entries)


def _site_relative_path(site: Path, page: Path, value: str) -> tuple[Path, str | None] | None:
    split = urlsplit(value)
    if split.scheme or split.netloc or split.path.startswith(("mailto:", "tel:", "data:")):
        return None
    path = unquote(split.path)
    if not path:
        target = page
    elif path.startswith("/"):
        relative = path.lstrip("/")
        first, _, remainder = relative.partition("/")
        if first == "glycornascout":
            relative = remainder
        target = site / relative
    else:
        target = page.parent / path
    target = target.resolve()
    try:
        target.relative_to(site.resolve())
    except ValueError:
        _fail(f"internal link escapes the documentation site: {page}: {value}")
    if target.is_dir() or path.endswith("/") or not target.suffix:
        target = target / "index.html"
    return target, unquote(split.fragment) or None


def _check_internal_links(site: Path) -> int:
    site = site.resolve()
    checked = 0
    parsed_pages: dict[Path, _VisibleText] = {}
    html_pages = sorted(path for path in site.rglob("*.html") if path.is_file())
    for page in html_pages:
        parser = _VisibleText()
        parser.feed(page.read_text(encoding="utf-8"))
        parsed_pages[page.resolve()] = parser
    for page, parser in parsed_pages.items():
        for link in parser.links:
            selected = _site_relative_path(site, page, link)
            if selected is None:
                continue
            target, fragment = selected
            checked += 1
            if not target.is_file():
                _fail(f"broken internal link in {page.relative_to(site)}: {link} -> {target}")
            if fragment is not None:
                target_parser = parsed_pages.get(target.resolve())
                if target_parser is None:
                    target_parser = _VisibleText()
                    target_parser.feed(target.read_text(encoding="utf-8"))
                    parsed_pages[target.resolve()] = target_parser
                if fragment not in target_parser.ids:
                    _fail(
                        f"missing anchor in {target.relative_to(site)}: "
                        f"{link} (expected #{fragment})"
                    )
    return checked


def _page_url(docs: Path, page: Path) -> Path:
    relative = page.relative_to(docs).with_suffix("")
    if relative.name == "index":
        relative = relative.parent
    return relative / "index.html"


def _fail(message: str) -> None:
    raise SystemExit(f"i18n documentation check failed: {message}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, default=Path("site"))
    parser.add_argument("--docs", type=Path, default=Path("docs"))
    args = parser.parse_args()

    english_pages = _default_pages(args.docs)
    if not english_pages:
        _fail(f"no English source pages found under {args.docs}")

    for page in english_pages:
        relative = _page_url(args.docs, page)
        english_output = args.site / relative
        chinese_output = args.site / "zh" / relative
        if not english_output.is_file():
            _fail(f"missing English output {english_output}")
        if not chinese_output.is_file():
            _fail(f"missing Chinese output {chinese_output}")
        if page.relative_to(args.docs) != HISTORICAL_PROCESS_PAGE:
            for output in (english_output, chinese_output):
                _check_visible_names(str(output), output.read_text(encoding="utf-8"))
    _check_excluded_public_pages(args.site, args.docs)
    _check_banned_public_phrases(args.site)
    _check_public_navigation(args.site)
    sitemap_entries = _check_bilingual_sitemap(args.site / "sitemap.xml")

    search_index = args.site / "search" / "search_index.json"
    if not search_index.is_file():
        _fail(f"missing search index {search_index}")
    payload = json.loads(search_index.read_text(encoding="utf-8"))
    languages = payload.get("config", {}).get("lang", [])
    if "en" not in languages or "zh" not in languages:
        _fail(f"search languages do not contain en and zh: {languages}")
    locations = {entry.get("location", "") for entry in payload.get("docs", [])}
    if not any(location.startswith("zh/") for location in locations):
        _fail("search index has no Chinese page entries")
    for entry in payload.get("docs", []):
        location = str(entry.get("location", ""))
        if slug := _excluded_public_slug(location):
            _fail(f"excluded maintenance page appears in search index: {slug}")
        for field in _search_index_fields(location):
            _check_visible_names(f"search index: {entry.get('location')}", entry.get(field, ""))

    titles = {entry.get("location"): entry.get("title") for entry in payload.get("docs", [])}
    for workflow in NATIVE_TEMPLATE_WORKFLOWS:
        for prefix in ("", "zh/"):
            location = f"{prefix}workflows/{workflow.public_id.lower()}/"
            page = (args.site / location / "index.html").read_text(encoding="utf-8")
            heading = re.search(r"<h1\b[^>]*>\s*([^<]+)", page)
            if not heading or heading.group(1).strip() != workflow.name:
                _fail(f"expected workflow heading {workflow.name!r} at {location}")
            if not prefix and titles.get(location) != workflow.name:
                _fail(f"expected search title {workflow.name!r} at {location}")

    english_home = (args.site / "index.html").read_text(encoding="utf-8")
    chinese_home = (args.site / "zh" / "index.html").read_text(encoding="utf-8")
    if 'hreflang="zh"' not in english_home or 'hreflang="en"' not in chinese_home:
        _fail("homepage language-switch metadata is incomplete")

    sample = Path(f"workflows/{WGA.lower()}/index.html")
    english_sample = (args.site / sample).read_text(encoding="utf-8")
    chinese_sample = (args.site / "zh" / sample).read_text(encoding="utf-8")
    if 'hreflang="zh"' not in english_sample or 'hreflang="en"' not in chinese_sample:
        _fail("WGA glycoRNA profiling page does not switch to its translated counterpart")

    link_count = _check_internal_links(args.site)
    print(
        f"Verified {len(english_pages)} English and Chinese documentation pages "
        f", {link_count} internal links and {sitemap_entries} bilingual sitemap entries"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
