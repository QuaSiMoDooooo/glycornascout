#!/usr/bin/env python3
# Purpose: Validate package identify configuration against an existing native job
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-09
"""Bind a package YAML design to a saved RT-stop mapping or WGA profiling job."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import yaml

from glycornascout.config import AnalysisConfig, ReferenceConfig, RuntimeConfig, SampleConfig
from glycornascout.engine import WebserverEngine
from glycornascout.runtime import workflow_from_engine
from glycornascout.task_plan import read_effective


def main() -> int:
    """Create and validate a task configuration without rerunning FASTQ."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--job", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--runtime", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--validate-fastq", action="store_true")
    args = parser.parse_args()
    saved = yaml.safe_load((args.job / "config.yaml").read_text(encoding="utf-8"))
    design = saved["web_design"]
    files = saved["files"]
    samples = [
        SampleConfig(
            sample_id=row["sample_id"],
            condition=row["condition"],
            cohort=row["group_id"],
            replicate=row["replicate_id"],
            assay=row["assay"],
            template_role=row["template_role"],
            fastq1=[files[key] for key in row["read1_keys"]],
            fastq2=[files[key] for key in row["read2_keys"]] or None,
        )
        for row in design["samples"]
    ]
    config = AnalysisConfig(
        workflow=workflow_from_engine(design["pipeline_id"]).public_id,
        species=design["species"],
        reference=ReferenceConfig(mode="prepared"),
        samples=samples,
        parameters=design.get("analysis_parameters", {}),
        output_dir=args.out,
        threads=args.threads,
        validate_fastq=args.validate_fastq,
        execute=args.execute,
        runtime=RuntimeConfig(project_root=args.runtime),
    )
    result = WebserverEngine().run(config)
    effective = read_effective(result.job_directory)
    summary = {
        "workflow": result.workflow,
        "species": result.species,
        "route": result.route,
        "configuration": str(result.configuration),
        "samples": len(config.samples),
        "parameters": effective.parameters,
        "reference": effective.reference.model_dump(mode="json"),
        "executed": args.execute,
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
