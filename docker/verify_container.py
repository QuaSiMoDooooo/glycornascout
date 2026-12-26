#!/usr/bin/env python3
"""Emit deterministic container/package contracts and compare two installations."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import yaml

from glycornascout import GlycoRNAScout

_HELP_COMMANDS = (
    ("--help",),
    ("reference", "--help"),
    ("identify", "--help"),
    ("tool", "--help"),
    ("motif-library", "--help"),
    ("bootstrap", "--help"),
    ("export", "--help"),
)
_EXPORTS = (
    ("candidates", "candidates.tsv"),
    ("evidence", "evidence.tsv"),
    ("annotations", "annotations.json"),
)
_RESOURCE_FILES = (
    "resources/adapter-contract.json",
    "resources/native-runtime/manifest.json",
    "resources/native-tools/manifest.json",
    "resources/workflow-contract.json",
    "resources/web-contract-snapshot.json",
    "resources/source-lock.json",
    "resources/THIRD_PARTY_NOTICES.md",
)
_FORBIDDEN_ASSET_TOKENS = (
    "rbp_information",
    "rbp_information_all_motifs",
    "cisbp-rna_entire_rbpin",
    "motif-resources",
    "/pwms/",
)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode(
        "utf-8"
    )


def _normalize(value: Any, replacements: dict[str, str]) -> Any:
    if isinstance(value, str):
        result = value
        for source, target in sorted(replacements.items(), key=lambda item: -len(item[0])):
            if source:
                result = result.replace(source, target)
        return result
    if isinstance(value, (list, tuple)):
        return [_normalize(item, replacements) for item in value]
    if isinstance(value, dict):
        return {
            str(key): _normalize(item, replacements)
            for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))
        }
    return value


def _run(
    command: list[str],
    *,
    environment: dict[str, str],
    expected: int | None = 0,
) -> subprocess.CompletedProcess[str]:
    completed = subprocess.run(
        command,
        check=False,
        text=True,
        capture_output=True,
        env=environment,
        timeout=180,
    )
    if expected is not None and completed.returncode != expected:
        raise SystemExit(
            f"command failed ({completed.returncode}): {' '.join(command)}\n"
            f"stdout:\n{completed.stdout}\nstderr:\n{completed.stderr}"
        )
    return completed


def _cli_path() -> Path:
    candidate = Path(sys.executable).with_name("glycornascout")
    if not candidate.is_file():
        raise SystemExit(f"glycornascout entry point is missing beside {sys.executable}")
    return candidate


def _environment(home: Path | None) -> dict[str, str]:
    environment = os.environ.copy()
    environment.update({"COLUMNS": "100", "NO_COLOR": "1", "TERM": "dumb"})
    if home is not None:
        environment["GLYCORNASCOUT_HOME"] = str(home)
    return environment


def _help_contract(cli: Path, environment: dict[str, str], root: Path) -> dict[str, Any]:
    results: dict[str, Any] = {}
    for arguments in _HELP_COMMANDS:
        completed = _run([str(cli), *arguments], environment=environment)
        normalized = completed.stdout
        for source, target in (
            (str(root), "<WORK>"),
            (sys.executable, "<PYTHON>"),
            (sys.prefix, "<PREFIX>"),
        ):
            normalized = normalized.replace(source, target)
        results[" ".join(arguments)] = {
            "exit_code": completed.returncode,
            "stdout_sha256": _sha256(normalized.encode("utf-8")),
            "lines": len(normalized.splitlines()),
        }
    return results


def _artifact_summary(path: Path, replacements: dict[str, str]) -> dict[str, Any]:
    payload = path.read_bytes()
    normalized = _normalize(payload.decode("utf-8"), replacements)
    summary: dict[str, Any] = {
        "filename": path.name,
        "bytes": len(payload),
        "normalized_sha256": _sha256(normalized.encode("utf-8")),
    }
    if path.suffix.casefold() == ".json":
        parsed = json.loads(normalized)
        summary["top_level_keys"] = sorted(parsed) if isinstance(parsed, dict) else None
        if isinstance(parsed, dict):
            for key in ("schema_version", "status", "workflow", "workflow_id"):
                if key in parsed:
                    summary[key] = parsed[key]
    else:
        reader = csv.DictReader(normalized.splitlines(), delimiter="\t")
        rows = list(reader)
        summary.update(
            {
                "columns": list(reader.fieldnames or []),
                "rows": len(rows),
            }
        )
    return summary


def _parity_contract(
    *,
    root: Path,
    environment: dict[str, str],
    replacements: dict[str, str],
) -> dict[str, Any]:
    cli = _cli_path()
    client = GlycoRNAScout()
    catalog = json.loads(_run([str(cli), "catalog", "--json"], environment=environment).stdout)
    api_workflows = _normalize(client.workflows(), replacements)
    package_root = Path(__import__("glycornascout").__file__).resolve().parent

    example = root / "example"
    _run([str(cli), "example", "--out", str(example)], environment=environment)
    example_files = [
        {
            "path": path.relative_to(example).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": _sha256(path.read_bytes()),
        }
        for path in sorted(example.rglob("*"))
        if path.is_file()
    ]
    exports: dict[str, Any] = {}
    export_dir = root / "exports"
    export_dir.mkdir(parents=True)
    for kind, filename in _EXPORTS:
        output = export_dir / filename
        _run(
            [
                str(cli),
                "export",
                "--result",
                str(example),
                "--kind",
                kind,
                "--out",
                str(output),
            ],
            environment=environment,
        )
        exports[kind] = _artifact_summary(output, replacements)
    repository = client.results(example)
    repository_contract = {
        "candidates": len(repository.candidates()),
        "annotation_candidates": len(repository.annotations().get("candidates", [])),
    }

    plans: dict[str, Any] = {}
    for workflow in api_workflows:
        output = root / "reference-plans" / str(workflow["name"]).replace("/", "_")
        operation = client.reference_plan(
            str(workflow["name"]),
            "human",
            output,
            allow_network=False,
        )
        summary = operation.as_dict()
        plan_dir = Path(str(summary["plan_directory"]))
        plans[str(workflow["name"])] = {
            "summary": _normalize(summary, replacements),
            "config": _normalize(
                json.loads((plan_dir / "config.json").read_text(encoding="utf-8")),
                replacements,
            ),
            "effective": _normalize(
                json.loads((plan_dir / "effective.json").read_text(encoding="utf-8")),
                replacements,
            ),
        }

    template_root = root / "auto-build"
    template_root.mkdir(parents=True)
    template_path = template_root / "auto-build.yml"
    template_run = _run(
        [
            str(cli),
            "reference",
            "--workflow",
            "GlycoRNA RT-stop mapping",
            "--species",
            "human",
            "--out",
            str(template_root / "output"),
            "--write-template",
            str(template_path),
        ],
        environment=environment,
    )
    template = yaml.safe_load(template_path.read_text(encoding="utf-8"))
    template_summary = {
        "workflow": template.get("workflow"),
        "species": template.get("species"),
        "assembly": template.get("assembly"),
        "provider": template.get("provider"),
        "source_snapshot": template.get("source_snapshot"),
        "source_count": len(template.get("sources", [])),
        "source_ids": sorted(str(item.get("source_id")) for item in template.get("sources", [])),
        "source_integrity": template.get("source_integrity"),
        "normalized_sha256": _sha256(_canonical_json(_normalize(template, replacements))),
        "cli_summary_sha256": _sha256(
            _canonical_json(_normalize(json.loads(template_run.stdout), replacements))
        ),
    }

    resources = {
        relative: _sha256((package_root / relative).read_bytes()) for relative in _RESOURCE_FILES
    }
    package_assets = [
        path.relative_to(package_root).as_posix()
        for path in sorted(package_root.rglob("*"))
        if path.is_file()
    ]
    forbidden_assets = [
        item
        for item in package_assets
        if any(token in f"/{item.casefold()}" for token in _FORBIDDEN_ASSET_TOKENS)
    ]
    metadata = importlib.metadata.metadata("glycornascout")
    return {
        "package": {
            "name": metadata["Name"],
            "version": importlib.metadata.version("glycornascout"),
            "requires_python": metadata.get("Requires-Python"),
        },
        "public_api": sorted(name for name in dir(GlycoRNAScout) if not name.startswith("_")),
        "cli_help": _help_contract(cli, environment, root),
        "catalog": catalog,
        "api_workflows": api_workflows,
        "example_files": example_files,
        "exports": exports,
        "repository": repository_contract,
        "reference_plans": plans,
        "auto_build_template": template_summary,
        "workflow_resources": resources,
        "forbidden_package_assets": forbidden_assets,
    }


def _diff_contracts(left: Any, right: Any, prefix: str = "") -> list[str]:
    if type(left) is not type(right):
        return [f"{prefix or '<root>'}: type {type(left).__name__} != {type(right).__name__}"]
    if isinstance(left, dict):
        differences: list[str] = []
        for key in sorted(set(left) | set(right)):
            path = f"{prefix}.{key}" if prefix else str(key)
            if key not in left:
                differences.append(f"{path}: missing from current report")
            elif key not in right:
                differences.append(f"{path}: missing from baseline report")
            else:
                differences.extend(_diff_contracts(left[key], right[key], path))
        return differences
    if isinstance(left, list):
        if left == right:
            return []
        return [f"{prefix}: list differs ({len(left)} vs {len(right)} items)"]
    if left != right:
        return [f"{prefix}: {left!r} != {right!r}"]
    return []


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--home", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--keep-work-dir", action="store_true")
    args = parser.parse_args()

    root = args.work_dir or Path(tempfile.mkdtemp(prefix="glycornascout-container-"))
    root = root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    environment = _environment(args.home)
    replacements = {
        str(root): "<WORK>",
        sys.executable: "<PYTHON>",
        str(Path(sys.executable).parent.parent): "<VENV>",
        sys.prefix: "<PREFIX>",
        sys.base_prefix: "<BASE_PREFIX>",
    }
    try:
        parity = _parity_contract(
            root=root,
            environment=environment,
            replacements=replacements,
        )
    finally:
        if not args.keep_work_dir and args.work_dir is None:
            shutil.rmtree(root, ignore_errors=True)

    report: dict[str, Any] = {
        "schema_version": 1,
        "environment": {
            "python": sys.version.split()[0],
            "executable": sys.executable,
            "prefix": sys.prefix,
        },
        "parity": parity,
    }
    differences: list[str] = []
    if args.compare is not None:
        baseline = json.loads(args.compare.read_text(encoding="utf-8"))
        differences = _diff_contracts(parity, baseline.get("parity"))
        report["comparison"] = {
            "baseline": str(args.compare),
            "equal": not differences,
            "differences": differences,
        }
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text, encoding="utf-8")
    if not args.output:
        sys.stdout.write(text)
    return 1 if differences else 0


if __name__ == "__main__":
    raise SystemExit(main())
