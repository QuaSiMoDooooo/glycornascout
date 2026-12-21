#!/usr/bin/env python3
"""Exercise public failure boundaries with small isolated fixtures."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

REFERENCE_ZIP = (
    "/mnt/raid/wutian/project/GlycoRNA_pipeline/test/"
    "multi-species-pipeline-unified-version/02-reference-rebuild/main/01-build-reference/"
    "result/source-bundles/rpal/source-supported-v2/mouse.zip"
)
SCENARIO_A_CONFIG = (
    "test/real-world-end-to-end/main/02-general-enrichment/data/general-enrichment-full.yml"
)
SCENARIO_A_OUTPUT = "scenarios/general-enrichment/full"
TINY_SEQUENCE = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def write_tiny_fastq(path: Path) -> None:
    quality = "I" * len(TINY_SEQUENCE)
    text = (
        "@SYNTHETIC_READ_1\n"
        f"{TINY_SEQUENCE}\n"
        "+\n"
        f"{quality}\n"
        "@SYNTHETIC_READ_2\n"
        f"{TINY_SEQUENCE}\n"
        "+\n"
        f"{quality}\n"
    )
    with gzip.open(path, "wt", encoding="ascii", newline="\n") as stream:
        stream.write(text)


def base_config(reference: Path, fastq1: Path, output_dir: Path) -> dict[str, Any]:
    return {
        "schema_version": 1,
        "workflow": "General Pipeline",
        "species": "mouse",
        "reference": {"mode": "custom", "bundle": str(reference), "assembly": "GRCm39"},
        "quantification_mode": "abundance_detection",
        "read_layout": "single_end",
        "preprocessing_preset": "none",
        "execution_version": "cutadapt-em-v2",
        "samples": [
            {
                "sample_id": "tiny_r1",
                "condition": "input",
                "group": "tiny",
                "replicate": "1",
                "fastq1": str(fastq1),
            }
        ],
        "parameters": {
            "minimum_count": 1,
            "minimum_rpm": 0.0,
            "minimum_tpm": 0.0,
            "minimum_replicates": 1,
            "mapq": 0,
            "alignment_mode": "local",
            "alignment_sensitivity": "very-sensitive",
            "align_strand": "forward",
            "max_alignments": 10,
            "alignment_seed": 0,
            "em_beta": 0.1,
            "em_gamma": 1.0,
            "em_weight_mode": "AS",
            "em_max_iterations": 30,
            "em_tolerance": 0.001,
            "em_per_read_delta_as": 2,
            "em_per_read_top_k": 0,
            "align_d": 15,
            "align_r": 2,
            "seed_mismatches": 0,
            "seed_length": 22,
            "seed_interval": "S,1,1.15",
            "score_min": "G,20,8",
        },
        "output_dir": str(output_dir),
        "threads": 1,
        "validate_fastq": True,
        "execute": False,
        "generate_report": False,
    }


def write_config(path: Path, payload: dict[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    return path


def run_cli(
    cli: Path,
    args: list[str],
    *,
    env: dict[str, str],
    log_dir: Path,
    name: str,
    timeout: int = 180,
) -> dict[str, Any]:
    completed = subprocess.run(
        [str(cli), *args],
        cwd="/tmp",
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    (log_dir / f"{name}.stdout.txt").write_text(completed.stdout, encoding="utf-8")
    (log_dir / f"{name}.stderr.txt").write_text(completed.stderr, encoding="utf-8")
    return {
        "command": [str(cli), *args],
        "exit_code": completed.returncode,
        "stdout_tail": completed.stdout.splitlines()[-12:],
        "stderr_tail": completed.stderr.splitlines()[-12:],
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--worktree", type=Path, required=True)
    parser.add_argument("--result", type=Path, required=True)
    args = parser.parse_args()
    scratch = args.scratch.resolve()
    worktree = args.worktree.resolve()
    result_dir = args.result
    result_dir.mkdir(parents=True, exist_ok=True)
    root = scratch / "scenarios/failure-checks"
    fixtures = root / "fixtures"
    logs = root / "logs"
    fixtures.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    cli = scratch / "venv/bin/glycornascout"
    env = dict(os.environ)
    env.update(
        {
            "TMPDIR": str(scratch / "tmp"),
            "XDG_CACHE_HOME": str(scratch / "cache/xdg"),
            "GLYCORNASCOUT_HOME": str(scratch / "runtime"),
            "GLYCORNASCOUT_TOOL_PREFIX": str(scratch / "tools"),
            "PYTHONNOUSERSITE": "1",
        }
    )
    env.pop("PYTHONPATH", None)

    r1 = fixtures / "tiny_r1.fastq.gz"
    r1_alt = fixtures / "tiny_r1_alt.fastq.gz"
    write_tiny_fastq(r1)
    write_tiny_fastq(r1_alt)
    reference = Path(REFERENCE_ZIP)
    reference_alt = fixtures / "mouse-alt.zip"
    shutil.copyfile(reference, reference_alt)
    checks: dict[str, Any] = {}

    # 1. Paired-end request with a missing mate must fail before scientific outputs exist.
    pe_output = root / "pe-missing-pair-output"
    pe_config = base_config(reference, r1, pe_output)
    pe_config["read_layout"] = "paired_end"
    pe_config["samples"][0]["fastq2"] = str(fixtures / "missing_R2.fastq.gz")
    pe_config["execute"] = True
    pe_config_path = write_config(fixtures / "general-pe-missing-pair.json", pe_config)
    pe_run = run_cli(
        cli,
        ["identify", "--config", str(pe_config_path)],
        env=env,
        log_dir=logs,
        name="pe-missing-pair",
    )
    public_artifacts = (
        sorted(
            str(path.relative_to(pe_output))
            for section in ("analysis/public", "analysis/result")
            for path in (pe_output / section).rglob("*.tsv")
        )
        if pe_output.exists()
        else []
    )
    scientific_result_directories = [
        section
        for section in ("analysis/public", "analysis/result")
        if (pe_output / section).exists()
    ]
    committed_receipt = pe_output / "glycornascout-run.json"
    pe_error = " ".join([*pe_run["stdout_tail"], *pe_run["stderr_tail"]])
    checks["pe_missing_pair"] = {
        "status": "passed"
        if pe_run["exit_code"] != 0
        and not committed_receipt.exists()
        and not public_artifacts
        and not scientific_result_directories
        and "missing_R2.fastq.gz" in pe_error
        and "FASTQ file is missing or empty" in pe_error
        else "failed",
        "run": pe_run,
        "output_exists": pe_output.exists(),
        "output_files": (
            sorted(str(path.relative_to(pe_output)) for path in pe_output.rglob("*"))
            if pe_output.exists()
            else []
        ),
        "public_tables": public_artifacts,
        "scientific_result_directories": scientific_result_directories,
    }

    # 2. A dry-run plan reused after changing the input must fail without rewriting plan files.
    input_plan = root / "planned-input-change"
    input_plan_config = base_config(reference, r1, input_plan)
    input_plan_path = write_config(fixtures / "planned-input-original.json", input_plan_config)
    plan_render = run_cli(
        cli,
        ["identify", "--config", str(input_plan_path)],
        env=env,
        log_dir=logs,
        name="planned-input-render",
    )
    original_plan_hashes = {
        name: sha256(input_plan / name) for name in ("config.json", "effective.json")
    }
    changed_input_config = json.loads(json.dumps(input_plan_config))
    changed_input_config["samples"][0]["fastq1"] = str(r1_alt)
    changed_input_config["execute"] = True
    changed_input_path = write_config(fixtures / "planned-input-changed.json", changed_input_config)
    changed_input = run_cli(
        cli,
        ["identify", "--config", str(changed_input_path)],
        env=env,
        log_dir=logs,
        name="planned-input-changed",
    )
    after_input_plan_hashes = {
        name: sha256(input_plan / name) for name in ("config.json", "effective.json")
    }
    input_error = " ".join([*changed_input["stdout_tail"], *changed_input["stderr_tail"]])
    checks["planned_input_change"] = {
        "status": "passed"
        if plan_render["exit_code"] == 0
        and changed_input["exit_code"] != 0
        and "Existing plan file differs" in input_error
        and original_plan_hashes == after_input_plan_hashes
        and not (input_plan / "analysis").exists()
        else "failed",
        "plan_render": plan_render,
        "reuse_attempt": changed_input,
        "plan_hashes_before": original_plan_hashes,
        "plan_hashes_after": after_input_plan_hashes,
        "additional_entries": sorted(
            str(path.relative_to(input_plan)) for path in input_plan.rglob("*")
        ),
    }

    # 3. A dry-run plan reused after changing the reference must fail without rewriting plan files.
    reference_plan = root / "planned-reference-change"
    reference_plan_config = base_config(reference, r1, reference_plan)
    reference_plan_path = write_config(
        fixtures / "planned-reference-original.json", reference_plan_config
    )
    reference_render = run_cli(
        cli,
        ["identify", "--config", str(reference_plan_path)],
        env=env,
        log_dir=logs,
        name="planned-reference-render",
    )
    original_reference_hashes = {
        name: sha256(reference_plan / name) for name in ("config.json", "effective.json")
    }
    changed_reference_config = json.loads(json.dumps(reference_plan_config))
    changed_reference_config["reference"]["bundle"] = str(reference_alt)
    changed_reference_config["execute"] = True
    changed_reference_path = write_config(
        fixtures / "planned-reference-changed.json", changed_reference_config
    )
    changed_reference = run_cli(
        cli,
        ["identify", "--config", str(changed_reference_path)],
        env=env,
        log_dir=logs,
        name="planned-reference-changed",
    )
    after_reference_hashes = {
        name: sha256(reference_plan / name) for name in ("config.json", "effective.json")
    }
    reference_error = " ".join(
        [*changed_reference["stdout_tail"], *changed_reference["stderr_tail"]]
    )
    checks["planned_reference_change"] = {
        "status": "passed"
        if reference_render["exit_code"] == 0
        and changed_reference["exit_code"] != 0
        and "Existing plan file differs" in reference_error
        and original_reference_hashes == after_reference_hashes
        and not (reference_plan / "analysis").exists()
        else "failed",
        "plan_render": reference_render,
        "reuse_attempt": changed_reference,
        "plan_hashes_before": original_reference_hashes,
        "plan_hashes_after": after_reference_hashes,
        "additional_entries": sorted(
            str(path.relative_to(reference_plan)) for path in reference_plan.rglob("*")
        ),
    }

    # 4. Re-running a committed task directory must reject without touching sealed artifacts.
    committed_output = scratch / SCENARIO_A_OUTPUT
    committed_config = worktree / SCENARIO_A_CONFIG
    sealed_paths = [
        committed_output / "glycornascout-run.json",
        committed_output / "analysis/public/candidates.tsv",
        committed_output / "analysis/public/evidence.tsv",
        committed_output / "analysis/public/candidate-annotations.json",
        committed_output / "config.json",
        committed_output / "effective.json",
    ]
    before_sealed = {path.name + ":" + str(path.parent): sha256(path) for path in sealed_paths}
    before_top = sorted(path.name for path in committed_output.iterdir())
    repeat_run = run_cli(
        cli,
        ["identify", "--config", str(committed_config)],
        env=env,
        log_dir=logs,
        name="committed-directory-repeat",
    )
    after_sealed = {path.name + ":" + str(path.parent): sha256(path) for path in sealed_paths}
    after_top = sorted(path.name for path in committed_output.iterdir())
    repeat_error = " ".join([*repeat_run["stdout_tail"], *repeat_run["stderr_tail"]])
    checks["committed_directory_repeat"] = {
        "status": "passed"
        if repeat_run["exit_code"] != 0
        and "already contains a committed GlycoRNAScout lifecycle" in repeat_error
        and before_sealed == after_sealed
        and before_top == after_top
        else "failed",
        "run": repeat_run,
        "sealed_hashes_before": before_sealed,
        "sealed_hashes_after": after_sealed,
        "top_level_before": before_top,
        "top_level_after": after_top,
    }

    # 5. Missing external tools must identify the missing executable and recovery steps.
    empty_tools = root / "empty-tools"
    empty_home = root / "empty-home"
    empty_tools.mkdir(parents=True, exist_ok=True)
    empty_home.mkdir(parents=True, exist_ok=True)
    missing_env = dict(env)
    missing_env["GLYCORNASCOUT_TOOL_PREFIX"] = str(empty_tools)
    missing_env["GLYCORNASCOUT_HOME"] = str(empty_home)
    doctor_run = run_cli(
        cli,
        ["doctor", "--json"],
        env=missing_env,
        log_dir=logs,
        name="doctor-empty-tools",
        timeout=180,
    )
    doctor_rows: list[dict[str, Any]] = []
    try:
        doctor_payload = json.loads("\n".join(doctor_run["stdout_tail"]))
        if isinstance(doctor_payload, list):
            doctor_rows = [row for row in doctor_payload if isinstance(row, dict)]
    except json.JSONDecodeError:
        doctor_rows = []
    if not doctor_rows:
        doctor_text = (logs / "doctor-empty-tools.stdout.txt").read_text(encoding="utf-8")
        loaded = json.loads(doctor_text)
        if isinstance(loaded, list):
            doctor_rows = [row for row in loaded if isinstance(row, dict)]
    missing_rows = [row for row in doctor_rows if row.get("status") == "missing"]
    query = fixtures / "tiny-query.fa"
    target = fixtures / "tiny-target.fa"
    query.write_text(f">q1\n{TINY_SEQUENCE}\n", encoding="ascii")
    target.write_text(f">t1\n{TINY_SEQUENCE}\n", encoding="ascii")
    blast_output = root / "missing-tool-blast"
    blast_run = run_cli(
        cli,
        [
            "tool",
            "--blast",
            "--query",
            str(query),
            "--target",
            str(target),
            "--out",
            str(blast_output),
        ],
        env=missing_env,
        log_dir=logs,
        name="tool-missing-blastn",
    )
    blast_error = " ".join([*blast_run["stdout_tail"], *blast_run["stderr_tail"]])
    remediation_samples = sorted(
        {
            str(row.get("remediation", "")).strip()
            for row in missing_rows
            if str(row.get("remediation", "")).strip()
        }
    )
    checks["missing_tools"] = {
        "status": "passed"
        if doctor_run["exit_code"] != 0
        and len(missing_rows) >= 1
        and any(row.get("name") == "native_tool:blastn" for row in missing_rows)
        and any("bootstrap" in text for text in remediation_samples)
        and blast_run["exit_code"] != 0
        and "blastn is not available in the active environment" in blast_error
        else "failed",
        "doctor_run": doctor_run,
        "doctor_total": len(doctor_rows),
        "missing_count": len(missing_rows),
        "missing_names": [row.get("name") for row in missing_rows],
        "remediation": remediation_samples[:5],
        "blast_run": blast_run,
        "blast_output_entries": (
            sorted(str(path.relative_to(blast_output)) for path in blast_output.rglob("*"))
            if blast_output.exists()
            else []
        ),
    }

    payload = {
        "python": sys.executable,
        "scratch": str(scratch),
        "worktree": str(worktree),
        "checks": checks,
        "passed": all(check.get("status") == "passed" for check in checks.values()),
    }
    summary_path = result_dir / "failure-boundary-checks.json"
    summary_path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({name: check["status"] for name, check in checks.items()}, indent=2))
    return 0 if payload["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
