#!/usr/bin/env python3
# Purpose: Render workflow parameters and sample roles from the frozen package contract
# Created: 2026-12-01
# Creator: Quasimodo
# Last modified: 2026-12-01
"""Generate the parameter and sample-role reference from workflow-contract.json."""

from __future__ import annotations

import argparse
from pathlib import Path

from glycornascout.catalog import WORKFLOWS
from glycornascout.contract import contract_document


def _cell(value: object) -> str:
    return str(value).replace("|", "\\|").replace("\n", " ")


def _range(spec) -> str:
    if spec.kind == "choice":
        return ", ".join(f"`{_cell(value)}`" for value in spec.options)
    if spec.minimum is None and spec.maximum is None:
        return ""
    lower = "(" if spec.exclusive_min else "["
    return f"{lower}{_cell(spec.minimum)}, {_cell(spec.maximum)}]"


def render() -> str:
    """Render deterministic Markdown from the package contract."""
    document = contract_document()
    lines = [
        "# Parameters and sample roles",
        "",
        "This reference is generated from the frozen unified Web registry.",
        "",
        f"- Reference snapshot: `{document.reference_snapshot}`",
        f"- Registered workflows: {len(document.workflows)}",
        "- Species per prepared workflow: seven",
        "",
        "Regenerate with:",
        "",
        "```bash",
        "python scripts/render-contract-docs.py",
        "```",
        "",
    ]
    for workflow in WORKFLOWS:
        contract = document.workflows[workflow.id]
        lines.extend(
            [
                f"## {workflow.name}",
                "",
                f"- Route: `{contract.route}`",
                f"- Example species: `{contract.example_species}`",
                "",
                "### Sample roles",
                "",
                "| Template role | Condition | Assay | Layout |",
                "| --- | --- | --- | --- |",
            ]
        )
        for role in contract.sample_roles:
            layout = "paired-end" if role.paired_end else "single-end"
            assay = "Small RNA" if role.assay == "cell24-small" else _cell(role.assay) or "-"
            lines.append(
                f"| `{_cell(role.template_role)}` | `{_cell(role.condition)}` | "
                f"{assay} | {layout} |"
            )
        lines.extend(
            [
                "",
                "### Parameters",
                "",
                "| Parameter | Type | Default | Range or choices | Group | Purpose |",
                "| --- | --- | --- | --- | --- | --- |",
            ]
        )
        for name, spec in contract.parameters.items():
            default = contract.parameter_defaults[name]
            lines.append(
                f"| `{name}` | {_cell(spec.kind)} | `{_cell(default)}` | "
                f"{_cell(_range(spec)) or '-'} | {_cell(spec.group) or '-'} | "
                f"{_cell(spec.help.purpose) or '-'} |"
            )
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def main() -> int:
    """Write the generated reference page."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("docs/parameters.md"))
    args = parser.parse_args()
    args.output.write_text(render(), encoding="utf-8")
    print(f"Wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
