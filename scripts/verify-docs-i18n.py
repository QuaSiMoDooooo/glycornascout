#!/usr/bin/env python3
# Purpose: Verify the built English and Chinese MkDocs outputs
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-02
"""Validate bilingual build output, search configuration and page switching."""

from __future__ import annotations

import argparse
import json
import re
from html.parser import HTMLParser
from pathlib import Path

from glycornascout.catalog import WORKFLOWS

OBSOLETE = re.compile(
    r"(?<![a-z0-9])(?:cell[\s_-]*(?:21|24)|(?:21|24)[\s_-]+cell|"
    r"surface[\s-]+seq|merr-hrp-seq|galnaz (?:exosome )?ont|"
    r"[no]-glycosylated (?:spcgrna|tnorna))(?![a-z0-9])",
    re.IGNORECASE,
)


class _VisibleText(HTMLParser):
    """Read rendered strings without treating hrefs or scripts as visible labels."""

    def __init__(self) -> None:
        super().__init__()
        self.parts: list[str] = []
        self.skip: str | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag in {"script", "style"}:
            self.skip = tag

    def handle_endtag(self, tag: str) -> None:
        if tag == self.skip:
            self.skip = None

    def handle_data(self, data: str) -> None:
        if self.skip is None:
            self.parts.append(data)


def _check_visible_names(label: str, content: str) -> None:
    parser = _VisibleText()
    parser.feed(content)
    for text in parser.parts:
        if match := OBSOLETE.search(text):
            _fail(f"obsolete workflow name {match.group()!r} in {label}")


def _default_pages(docs: Path) -> list[Path]:
    return sorted(path for path in docs.rglob("*.md") if not path.name.endswith(".zh.md"))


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
        for output in (english_output, chinese_output):
            _check_visible_names(str(output), output.read_text(encoding="utf-8"))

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
        for field in ("title", "text"):
            _check_visible_names(f"search index: {entry.get('location')}", entry.get(field, ""))

    titles = {entry.get("location"): entry.get("title") for entry in payload.get("docs", [])}
    for workflow in WORKFLOWS:
        for prefix in ("", "zh/"):
            location = f"{prefix}workflows/{workflow.id}/"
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

    sample = Path("workflows/cell24/index.html")
    english_sample = (args.site / sample).read_text(encoding="utf-8")
    chinese_sample = (args.site / "zh" / sample).read_text(encoding="utf-8")
    if 'hreflang="zh"' not in english_sample or 'hreflang="en"' not in chinese_sample:
        _fail("WGA glycoRNA profiling page does not switch to its translated counterpart")

    print(f"Verified {len(english_pages)} English and Chinese documentation pages")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
