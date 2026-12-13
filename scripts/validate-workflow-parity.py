#!/usr/bin/env python3
# Purpose: Check package inputs and task bindings against the active WebServer registry
# Created: 2026-12-09
# Creator: Quasimodo
# Last modified: 2026-12-10
"""Check all registered workflow/species designs; optionally build native task configurations."""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from copy import deepcopy
from pathlib import Path
from typing import Any

import yaml

from glycornascout.autobuild import AutoBuildManager
from glycornascout.catalog import supported_combinations
from glycornascout.config import AnalysisConfig, SampleConfig
from glycornascout.contract import workflow_contract
from glycornascout.engine import WebserverEngine, _bind_fastq_names, build_design
from glycornascout.runtime import activated_runtime, discover_runtime, engine_key

OVERRIDES = {
    "amour": {"tpm": 45},
    "cell21": {"mapq": 42},
    "cell24": {"counts_per_library": 47},
    "ev": {"log2fc": 3},
    "merr": {"fdr": 0.07},
    "ont": {"min_count": 2},
    "rpal": {"umi_iterations": 25},
    "scoops": {"replicate_count": 31},
    "spcgrna": {"minimum_count": 22},
    "surface": {"pbmc_alpha": 0.12, "pbmc_log2fc": 1.5},
    "tnorna": {"minimum_count": 22},
    "vegf": {"fdr": 0.08, "log2fc": 1.5},
}


def _conditions(pid: str, options: list[str]) -> list[str]:
    if pid == "merr":
        if {"HRP_ER", "no_HRP_ER"} <= set(options):
            return ["HRP_ER", "no_HRP_ER"]
        control = next(key for key in ("label_input", "control_enriched") if key in options)
        return ["label_enriched", control]
    if pid == "cell24":
        return ["Input", next(value for value in options if value != "Input")]
    return options


def _samples(pid: str, schema: dict[str, Any], folder: Path, *, write: bool) -> list[SampleConfig]:
    from glycoserver.sample_schema import READ_TOKENS, sample_read_layout

    conditions = _conditions(pid, schema["conditions"])
    samples = []
    for group, labels in (("group-a", conditions), ("group-b", [*conditions, conditions[0]])):
        for index, condition in enumerate(labels):
            sample_id = f"{group}-{index + 1}"
            layout = sample_read_layout(schema, condition)
            read1, *read2 = (
                READ_TOKENS[layout][:2] if layout == "paired_end" else (READ_TOKENS[layout][0],)
            )
            run_ids = ("run-1", "run-2") if index == 0 else ("run-1",)
            reads = {role: [] for role in (read1, *read2)}
            replicate = "rep-1" if index < len(conditions) else "rep-2"
            for run in run_ids:
                for role in reads:
                    name = f"sample={sample_id}__group={group}"
                    if pid != "amour":
                        name += f"__condition={condition}"
                    path = folder / f"{name}__replicate={replicate}__run={run}__read={role}.fastq"
                    if write:
                        sequence = "ACGT" * 20
                        path.write_text(
                            f"@{sample_id}-{run}\n{sequence}\n+\n{'I' * len(sequence)}\n",
                            encoding="ascii",
                        )
                    reads[role].append(path)
            samples.append(
                SampleConfig(
                    sample_id=sample_id,
                    condition=condition,
                    group=group,
                    replicate=replicate,
                    fastq1=reads[read1],
                    fastq2=list(reversed(reads["R2"])) if read2 else None,
                )
            )
    return samples


def _check_design(design: dict[str, Any], paths: dict[str, str]) -> dict[str, Any]:
    groups = Counter(row["group_id"] for row in design["samples"])
    assert groups["group-b"] == groups["group-a"] + 1
    all_samples = {row["sample_id"]: row["group_id"] for row in design["samples"]}
    for item in design["comparison_plan"]:
        for condition, sample_ids in item["sample_ids"].items():
            assert len(sample_ids) == item["condition_counts"][condition]
            assert all(all_samples[sample] == item["group"] for sample in sample_ids)
    for row in design["samples"]:
        if row["read2_keys"]:
            r1 = [Path(paths[key]).name.rpartition("__read=")[0] for key in row["read1_keys"]]
            r2 = [Path(paths[key]).name.rpartition("__read=")[0] for key in row["read2_keys"]]
            assert r1 == r2
    if design["pipeline_id"] == "cell24":
        coefficient = design["analysis_parameters"]["counts_per_library"]
        for item in design["comparison_plan"]:
            count = groups[item["group"]]
            assert item["filter_rule"].startswith(
                f"Total count > {count * coefficient:g} across {count} "
            )
    return {"libraries": groups, "comparisons": design["comparison_plan"]}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bind", choices=("none", "examples", "all"), default="none")
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    runtime = discover_runtime(args.runtime)
    receipt = []
    with activated_runtime(runtime):
        from flask import Flask
        from glycoserver.group_runtime import prepare, requires_fanout
        from glycoserver.workflow_selection import current_entry, sample_schema_for_profile
        from glycoserver.workflow_selection import validate as validate_web

        app = Flask("glycornascout-workflow-parity")
        app.config.update(
            UNIFIED_ROOT=str(runtime.unified_root),
            UNIFIED_REGISTRY=str(runtime.registry_directory or ""),
        )
        with app.app_context():
            entry = current_entry()
            if entry is None:
                raise RuntimeError("No active unified WebServer registry")
            for public_id, species in supported_combinations():
                native_key = engine_key(public_id)
                contract = workflow_contract(public_id)
                bind = args.bind == "all" or (
                    args.bind == "examples" and species == contract.example_species
                )
                folder = root / public_id / species
                if bind:
                    (folder / "fastq").mkdir(parents=True)
                template = entry.template(
                    native_key, species, example=False, include_downloads=False
                )
                schema = sample_schema_for_profile(native_key, species)
                samples = _samples(native_key, schema, folder / "fastq", write=bind)
                record: dict[str, Any] = {
                    "workflow": public_id,
                    "species": species,
                    "assembly": template["assembly"],
                }
                for settings, overrides in (
                    ("defaults", {}),
                    ("overrides", OVERRIDES[native_key]),
                ):
                    config = AnalysisConfig(
                        workflow=contract.name,
                        species=species,
                        reference={"mode": "prepared"},
                        analysis_name="parity-audit",
                        samples=samples,
                        parameters=overrides,
                        output_dir=folder / settings,
                        validate_fastq=bind,
                        execute=False,
                        threads=2,
                    )
                    design, paths = build_design(
                        config,
                        template,
                        "literature",
                        template["reference"],
                        template["assembly"],
                        reference_snapshot=template["reference_snapshot"],
                        reference_revision=template["reference_revision"],
                    )
                    design = validate_web(design)
                    _bind_fastq_names(design, paths, config.samples)
                    record[settings] = _check_design(design, paths)
                    if settings == "defaults" and len(schema["conditions"]) > 1:
                        incomplete = deepcopy(design)
                        missing = incomplete["samples"].pop(0)
                        try:
                            validate_web(incomplete)
                        except ValueError as error:
                            assert missing["group_id"] in str(error)
                            record["incomplete_group_rejected"] = True
                        else:
                            raise AssertionError(
                                f"{public_id}/{species}: incomplete group was accepted"
                            )
                    assert {
                        key: design["analysis_parameters"][key] for key in config.parameters
                    } == config.parameters
                    if bind and settings == "overrides":
                        result = WebserverEngine(runtime).run(config)
                        native_configuration = result.job_directory / "config.yaml"
                        saved = yaml.safe_load(native_configuration.read_text(encoding="utf-8"))
                        effective = json.loads(
                            (result.job_directory / "effective.json").read_text(encoding="utf-8")
                        )
                        assert effective["schema_version"] == 1
                        assert effective["status"] == "bound"
                        assert effective["parameters"] == overrides
                        for key, value in overrides.items():
                            assert effective["adapter_parameters"][key] == value
                        assert "web_parameters" not in saved["parameters"]
                        binding = json.loads(
                            (result.job_directory / "task-binding.json").read_text(encoding="utf-8")
                        )
                        assert (
                            binding["config_sha256"]
                            == hashlib.sha256(native_configuration.read_bytes()).hexdigest()
                        )
                        group_runs = (
                            prepare(result.job_directory, saved["web_design"])
                            if requires_fanout(saved["web_design"])
                            else []
                        )
                        assert len(group_runs) == (0 if native_key == "scoops" else 2)
                        record["task_binding"] = {
                            "group_runs": len(group_runs),
                            "parameters": overrides,
                        }
                plan = AutoBuildManager(runtime).plan(contract.name, species, folder / "reference")
                assert (
                    plan.sources
                    and not plan.manual_required
                    and plan.assembly == template["assembly"]
                )
                record["source_roles"] = [item.role for item in plan.sources]
                receipt.append(record)
                print(
                    f"{public_id}/{species}: {len(samples)} libraries, "
                    f"{len(plan.sources)} source roles; bound={bind}",
                    flush=True,
                )
    (root / "parity-receipt.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
