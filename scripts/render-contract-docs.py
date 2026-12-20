#!/usr/bin/env python3
# Purpose: Render workflow parameters and sample roles from the frozen package contract
# Created: 2026-12-01
# Creator: Quasimodo
# Last modified: 2026-12-09
"""Generate the parameter and sample-role reference from workflow-contract.json."""

from __future__ import annotations

import argparse
from pathlib import Path

from glycornascout.catalog import NATIVE_TEMPLATE_WORKFLOWS
from glycornascout.contract import contract_document, workflow_contract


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
        f"- Registered native workflows: {len(document.workflows)}",
        "- Species supported for every workflow plan: seven",
        "",
        "Regenerate with:",
        "",
        "```bash",
        "python scripts/render-contract-docs.py",
        "```",
        "",
    ]
    for workflow in NATIVE_TEMPLATE_WORKFLOWS:
        contract = workflow_contract(workflow.public_id)
        lines.extend(
            [
                f"## {workflow.name}",
                "",
                f"- Route: `{contract.route}`",
                f"- Example species: `{contract.example_species}`",
                "",
                "### Sample roles",
                "",
                "| Template role | Condition | Public assay ID | Layout |",
                "| --- | --- | --- | --- |",
            ]
        )
        for role in contract.sample_roles:
            layout = "paired-end" if role.paired_end else "single-end"
            assay = _cell(role.assay) or "-"
            lines.append(
                f"| `{_cell(role.template_role)}` | `{_cell(role.condition)}` | "
                f"{assay} | {layout} |"
            )
        if workflow.public_id == "SCOOPS-seq":
            lines.extend(
                [
                    "",
                    "For ordinary submissions, omit `template_role` and assign at least one "
                    "`Input` and one `SCOOPS` sample to the same `group`. The rows above are "
                    "the frozen historical example roles. All included task libraries "
                    "contribute to median-of-ratios normalization; each group applies "
                    "`log2fc` and `replicate_count` only to its own Input and SCOOPS libraries.",
                ]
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
