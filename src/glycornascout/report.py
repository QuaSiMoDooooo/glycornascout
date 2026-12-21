"""Generate a self-contained HTML report for one completed result."""

from __future__ import annotations

import csv
import json
import tempfile
from collections import Counter
from collections.abc import Callable
from datetime import UTC, datetime
from html import escape
from pathlib import Path
from typing import Any

from glycornascout.catalog import workflow_by_id
from glycornascout.errors import ResultError
from glycornascout.paths import normalize_lexical_path
from glycornascout.runtime import public_native_record

COLORS = (
    "#1976D2",
    "#26A69A",
    "#F79015",
    "#865CBE",
    "#D32F2F",
    "#5C8D89",
    "#B7791F",
    "#5B6CFF",
)


def _table(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))
    except (OSError, UnicodeError, csv.Error) as error:
        raise ResultError(f"Could not read report input {path.name}: {error}") from error


def _annotation_map(path: Path) -> dict[str, dict[str, Any]]:
    if not path.is_file():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise ResultError(f"Could not read candidate annotations: {error}") from error
    candidates = payload.get("candidates") if isinstance(payload, dict) else None
    return candidates if isinstance(candidates, dict) else {}


def _display(row: dict[str, str], annotation: dict[str, Any]) -> dict[str, str]:
    references = annotation.get("reference_ids") or []
    labelled_name = annotation.get("rna_name")
    identifier = row.get("rna_id", "")
    if references:
        identifier = str(references[0])
    elif labelled_name and labelled_name != "Not annotated":
        identifier = str(labelled_name)
    name = str(annotation.get("rna_name") or row.get("rna_name") or row.get("description") or "")
    location = row.get("locus") or row.get("annotation_locus") or ""
    if not location:
        locations = (
            annotation.get("genomic_intervals") or annotation.get("reference_intervals") or []
        )
        location = "; ".join(str(value) for value in locations)
    return {
        "rna_id": identifier,
        "rna_name": name,
        "rna_type": row.get("rna_type") or "Unspecified",
        "location": location,
        "evidence": row.get("evidence_state") or row.get("native_method") or "",
        "group": row.get("group_id") or row.get("cohort") or "",
    }


def _chart(types: Counter[str]) -> str:
    if not types:
        return '<p class="empty">No candidate RNA types are available.</p>'
    maximum = max(types.values())
    rows = []
    for index, (name, count) in enumerate(types.most_common()):
        width = max(2.0, 100 * count / maximum)
        color = COLORS[index % len(COLORS)]
        rows.append(
            '<div class="bar-row">'
            f'<span class="bar-label">{escape(name)}</span>'
            f'<span class="bar-track"><span class="bar-fill" style="width:{width:.3f}%;'
            f'background:{color}"></span></span>'
            f'<span class="bar-value">{count:,}</span>'
            "</div>"
        )
    return '<div class="bars">' + "".join(rows) + "</div>"


def _section(title: str, columns: list[tuple[str, str]], rows: list[dict[str, Any]]) -> str:
    if not rows or not columns:
        return ""
    headings = "".join(f"<th>{escape(label)}</th>" for _, label in columns)
    body = "".join(
        "<tr>"
        + "".join(
            f"<td>{escape(str(row[key])) if row.get(key) is not None else ''}</td>"
            for key, _ in columns
        )
        + "</tr>"
        for row in rows
    )
    return (
        f'<section><h2>{escape(title)}</h2><div class="table-wrap"><table>'
        f"<thead><tr>{headings}</tr></thead><tbody>{body}</tbody></table></div></section>"
    )


def generate_result_report(
    job_directory: str | Path,
    *,
    workflow_id: str,
    species: str,
    destination: str | Path | None = None,
    sections: dict[str, Any] | None = None,
    distribution: dict[str, Any] | None = None,
    project_evidence: Callable[[dict[str, str]], list[dict[str, str]]] | None = None,
    public_text: Callable[[str, dict[str, str]], str] | None = None,
) -> Path:
    """Write a self-contained HTML report and return its path."""
    job = normalize_lexical_path(job_directory)
    result = job / "analysis/result"
    candidates = _table(result / "candidates.tsv")
    evidence = _table(result / "evidence.tsv")
    annotations = _annotation_map(result / "candidate-annotations.json")
    preview = candidates[:100]
    keys = {row.get("candidate_id", "") for row in preview}
    aliases: dict[str, str] = {}
    for row in preview:
        key = row.get("candidate_id") or row.get("rna_id")
        if key:
            aliases.setdefault(key, f"Candidate-{len(aliases) + 1:06d}")
    groups: dict[str, set[str]] = {}
    for row in evidence:
        key = row.get("candidate_id", "")
        if key not in keys or not key:
            continue
        for item in project_evidence(row) if project_evidence is not None else [row]:
            group = item.get("group_id")
            if item.get("scope") == "across_groups":
                group = "Across groups"
            if group:
                groups.setdefault(key, set()).add(group)
    displayed = []
    for row in preview:
        key = row.get("candidate_id", "")
        item = public_native_record(
            _display(row, annotations.get(row.get("rna_id", ""), annotations.get(key, {})))
        )
        if public_text is not None:
            for field in ("rna_id", "rna_name", "location", "evidence"):
                item[field] = public_text(item[field], aliases)
        if key in groups:
            item["group"] = "; ".join(sorted(groups[key]))
        displayed.append(item)
    distribution = distribution or {}
    categories = distribution.get("final_rna_categories")
    types = (
        Counter(
            {public_native_record(item["name"], field="name"): item["value"] for item in categories}
        )
        if categories is not None
        else Counter(row.get("rna_type") or "Unspecified" for row in candidates)
    )
    workflow = workflow_by_id(workflow_id)
    output = normalize_lexical_path(destination) if destination is not None else job / "report.html"
    output.parent.mkdir(parents=True, exist_ok=True)
    table_rows = "".join(
        "<tr>"
        f"<td>{escape(row['group'])}</td>"
        f"<td><code>{escape(row['rna_id'])}</code></td>"
        f"<td>{escape(row['rna_name'])}</td>"
        f"<td>{escape(row['rna_type'])}</td>"
        f"<td>{escape(row['location'])}</td>"
        f"<td>{escape(row['evidence'])}</td>"
        "</tr>"
        for row in displayed
    )
    generated = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    target_meta = f"{escape(workflow.target)} · {escape(species)} · {escape(workflow.route)} level"
    publication_meta = f"{escape(workflow.publication)} · {escape(workflow.venue)} {workflow.year}"
    headings = "".join(
        f"<th>{heading}</th>"
        for heading in ("Group", "RNA ID", "Name", "Type", "Location", "Evidence")
    )
    caption = (
        f"Showing {len(displayed):,} of {len(candidates):,} candidate records. "
        "The TSV and native result archive contain the complete tables."
    )
    sections = sections or {}
    samples = sections.get("samples") or {}
    samples = public_native_record(samples)
    comparisons = public_native_record(sections.get("comparisons") or {})
    public_distribution = public_native_record(distribution)
    sample_section = _section(
        "Samples",
        [(col["key"], col["label"]) for col in samples.get("columns", [])],
        samples.get("rows", []),
    )
    comparison_section = _section(
        "Comparisons",
        [("group", "Group"), ("name", "Comparison"), ("method", "Method"), ("status", "Status")],
        comparisons.get("rows", []),
    )
    quantification_section = _section(
        str(public_distribution.get("aligned_read_title", "Candidate-associated counts")),
        [("name", "RNA type"), ("value", "Count")],
        public_distribution.get("aligned_read_categories", []),
    )
    document = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{escape(workflow.name)} results</title>
  <style>
    :root {{
      --primary: #1976D2;
      --accent: #F79015;
      --page: #F3F8FD;
      --text: #2F2622;
      --muted: #685F59;
      --border: #C9DDEC;
      --ui: "Helvetica Neue", Helvetica, Arial, sans-serif;
      --mono: "SFMono-Regular", Consolas, "Liberation Mono", monospace;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      background: var(--page);
      color: var(--text);
      font: 16px/1.5 var(--ui);
    }}
    header {{
      background: var(--primary);
      color: white;
      padding: 20px max(24px, calc((100vw - 1180px) / 2));
      border-bottom: 4px solid var(--accent);
    }}
    header strong {{ font-size: 22px; font-weight: 650; }}
    main {{ max-width: 1180px; margin: 0 auto; padding: 24px; }}
    h1, h2 {{ font-size: 18px; line-height: 1.3; margin: 0; }}
    h1 {{ margin-bottom: 8px; }}
    section {{
      background: white;
      border: 1px solid var(--border);
      border-radius: 8px;
      padding: 20px;
      margin-bottom: 20px;
    }}
    .meta {{ color: var(--muted); font-size: 14.4px; }}
    .summary {{
      display: grid;
      grid-template-columns: repeat(4, minmax(0, 1fr));
      gap: 12px;
      margin-top: 16px;
    }}
    .metric {{ border-left: 4px solid var(--primary); padding-left: 12px; }}
    .metric:nth-child(2n) {{ border-color: var(--accent); }}
    .metric strong {{ display: block; font-size: 18px; }}
    .metric span {{ color: var(--muted); font-size: 14.4px; }}
    .bars {{ display: grid; gap: 8px; margin-top: 16px; }}
    .bar-row {{
      display: grid;
      grid-template-columns: minmax(130px, 220px) 1fr 70px;
      gap: 12px;
      align-items: center;
      font-size: 14.4px;
    }}
    .bar-label {{ overflow-wrap: anywhere; }}
    .bar-track {{ height: 12px; background: #E9F4FC; border-radius: 3px; overflow: hidden; }}
    .bar-fill {{ display: block; height: 100%; }}
    .bar-value {{ text-align: right; font-variant-numeric: tabular-nums; }}
    .table-wrap {{ overflow-x: auto; margin-top: 12px; }}
    table {{ width: 100%; border-collapse: collapse; font-size: 14.4px; }}
    th, td {{ text-align: left; padding: 8px 10px; border-bottom: 1px solid var(--border); }}
    th {{ position: sticky; top: 0; background: #E9F4FC; }}
    code {{ font: inherit; overflow-wrap: anywhere; }}
    .empty {{ color: var(--muted); }}
    .caption {{ color: var(--muted); font-size: 14.4px; margin-top: 8px; }}
    @media (max-width: 760px) {{
      main {{ padding: 16px; }}
      .summary {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
      .bar-row {{ grid-template-columns: 1fr 56px; }}
      .bar-track {{ grid-column: 1 / -1; grid-row: 2; }}
    }}
  </style>
</head>
<body>
  <header><strong>GlycoRNAScout</strong></header>
  <main>
    <section>
      <h1>{escape(workflow.name)}</h1>
      <div class="meta">{target_meta}</div>
      <div class="meta">{publication_meta}</div>
      <div class="summary">
        <div class="metric"><strong>{len(candidates):,}</strong><span>Candidate records</span></div>
        <div class="metric"><strong>{len(evidence):,}</strong><span>Evidence records</span></div>
        <div class="metric"><strong>{len(types):,}</strong><span>RNA types</span></div>
        <div class="metric"><strong>{generated}</strong><span>Generated</span></div>
      </div>
    </section>
    <section>
      <h2>RNA type distribution</h2>
      {_chart(types)}
    </section>
    {sample_section}
    {comparison_section}
    {quantification_section}
    <section>
      <h2>Candidates</h2>
      <div class="table-wrap">
        <table>
          <thead><tr>{headings}</tr></thead>
          <tbody>{table_rows}</tbody>
        </table>
      </div>
      <p class="caption">{caption}</p>
    </section>
  </main>
</body>
</html>
"""
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=output.parent,
        prefix=f".{output.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(document)
    temporary.replace(output)
    return output
