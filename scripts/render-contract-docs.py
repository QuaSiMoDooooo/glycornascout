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
from glycornascout.contract import workflow_contract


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
    lines = [
        "# Parameters and sample roles",
        "",
        "Start with the sample design, then choose workflow parameters.",
        "`glycornascout catalog --json` reports each workflow's stable `public_id`",
        "and display name. The CLI `--workflow` option and the YAML `workflow`",
        "field accept either exact value.",
        "",
        "## Sample fields",
        "",
        "Each row in `samples` is one independent sequencing library. Technical",
        "runs for the same library belong in that row as a list of FASTQ paths.",
        "They do not add independent replicates.",
        "",
        "- `sample_id`: unique, path-safe label for the library.",
        "- `condition`: condition expected by the workflow, such as `Input`, `WGA`,",
        "  `input`, or `enriched`. AMOUR, SPCgRNA, and TnORNA can infer it in some",
        "  cases.",
        "- `group`: comparison unit or independent experimental group. Libraries",
        "  in the same group are compared or normalized together when the native",
        "  workflow operates within groups. `cohort` is a legacy alias.",
        "- `replicate`: biological library label within a group and condition. If",
        "  omitted, the runtime assigns one.",
        "- `fastq1` / `fastq2`: single-end reads or R1/R2 paths. For paired-end",
        "  libraries, keep R1 and R2 lists in matching technical-run order.",
        "- `template_role`: optional when the workflow can infer the role; otherwise",
        "  use the role or `assay` required by that workflow. The tables below list",
        "  the published example roles, not a required sample count for new studies.",
        "",
        "See [Input schema](input-schema.md) for all fields and the",
        "[workflow selection guide](workflows/index.md) for each workflow's design.",
        "General Pipeline uses the RNA-level configuration described on the",
        "[General Pipeline](workflows/general-pipeline.md) page.",
        "",
        "## Minimal example",
        "",
        "This verified two-library WGA configuration shows how the fields relate.",
        "Replace the paths and use the parameters and sample design of your selected",
        "workflow.",
        "",
        "```yaml",
        "schema_version: 1",
        "workflow: WGA glycoRNA profiling",
        "species: mouse",
        "reference:",
        "  mode: custom",
        "  bundle: references/mouse-wga/public-reference.zip",
        "samples:",
        "  - sample_id: pMN_Input",
        "    condition: Input",
        "    group: pMN",
        "    replicate: \"1\"",
        "    fastq1: /data/SRR27034834.fastq.gz",
        "  - sample_id: pMN_WGA",
        "    condition: WGA",
        "    group: pMN",
        "    replicate: \"1\"",
        "    fastq1: /data/SRR27034830.fastq.gz",
        "parameters:",
        "  counts_per_library: 30",
        "  fdr: 0.05",
        "  rpm_fold: 4",
        "output_dir: results/pmn-wga",
        "threads: 8",
        "execute: true",
        "```",
        "",
        "## Workflow tables",
        "",
        "The tables below list the published example roles and the accepted",
        "parameter values for each literature workflow. The role names come from",
        "the source studies and are examples, not a universal sample count.",
        "General Pipeline parameters and sample modes are documented on its",
        "workflow page.",
        "",
    ]
    for index, workflow in enumerate(NATIVE_TEMPLATE_WORKFLOWS):
        contract = workflow_contract(workflow.public_id)
        legacy_anchor = "sample-roles" if index == 0 else f"sample-roles_{index}"
        lines.extend(
            [
                f"## {workflow.name}",
                "",
                f"- Route: `{contract.route}`",
                f"- Example species: `{contract.example_species}`",
                "",
                f'<a id="{legacy_anchor}"></a>',
                "",
                "### Historical example roles",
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
