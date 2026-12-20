#!/usr/bin/env python3
# Purpose: Produce an isolated Web-to-wheel representative scientific equivalence receipt
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-20
"""Run the same scientific cases against Web source and an installed wheel."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[1]
WORKER = ROOT / "scripts/run-runtime-equivalence-case.py"
EXPECTED_WEB_COMMIT = "beb0b43d9ac92e8a34d321a958dc37c40a82afe5"
WEB_SOURCE_PATHS = {
    "general_alignment_records": "main/webserver/glycoserver/general_alignment_records.py",
    "general_em": "main/webserver/glycoserver/general_em.py",
    "general_pipeline": "main/webserver/glycoserver/general_pipeline.py",
    "general_preprocessing": "main/webserver/glycoserver/general_preprocessing.py",
    "general_reference": "main/webserver/glycoserver/general_reference.py",
    "general_tools": "main/webserver/glycoserver/general_tools.py",
    "rt_stop_statistics": "main/webserver/glycoserver/cell21_statistics.py",
    "rt_stop_r_model": "main/webserver/glycoserver/cell21-site-statistics.R",
    "motif_analysis": "main/webserver/glycoserver/motif_analysis.py",
    "probability": "main/webserver/glycoserver/probability.R",
}
PIPELINE_SOURCE_PATHS = {
    "wga_analysis": (
        "03-workflow-templates/main/01-build-templates/result/templates/isolated-v8/"
        "24-Cell-rerun-GSE224128/main/src/cell24-analysis.py"
    ),
    "wga_annotations": (
        "03-workflow-templates/main/01-build-templates/result/templates/isolated-v8/"
        "24-Cell-rerun-GSE224128/main/src/web_cell24_annotations.py"
    ),
}
WHEEL_SOURCE_PATHS = {
    "general_alignment_records": "web/glycoserver/general_alignment_records.py",
    "general_em": "web/glycoserver/general_em.py",
    "general_pipeline": "web/glycoserver/general_pipeline.py",
    "general_preprocessing": "web/glycoserver/general_preprocessing.py",
    "general_reference": "web/glycoserver/general_reference.py",
    "general_tools": "web/glycoserver/general_tools.py",
    "rt_stop_statistics": "web/glycoserver/cell21_statistics.py",
    "rt_stop_r_model": "web/glycoserver/cell21-site-statistics.R",
    "motif_analysis": "web/glycoserver/motif_analysis.py",
    "probability": "web/glycoserver/probability.R",
    "wga_analysis": f"unified/{PIPELINE_SOURCE_PATHS['wga_analysis']}",
    "wga_annotations": f"unified/{PIPELINE_SOURCE_PATHS['wga_annotations']}",
}
CASE_RULES = {
    "rna-level-wga-native-counts": (
        "Execute each WGA glycoRNA profiling source copy in a separate Python process; "
        "compare complete prefilter evidence, Fisher/BH statistics, candidate set and "
        "representative annotation."
    ),
    "site-level-rt-stop-replicated-and-exact": (
        "Execute each GlycoRNA RT-stop mapping source copy with the same R and Python "
        "environment; compare candidate coordinates, statistics, FDR, method selection and "
        "complete audit-table records."
    ),
    "downstream-motif-full-meme-suite": (
        "Execute complete AME, FIMO and STREME runs with one shared MEME 5.5.8/CD-HIT 4.8.1 "
        "toolchain; compare scientific result records, commands and output hashes."
    ),
}
NUMERIC_TOKEN = re.compile(r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")
NUMERIC_RELATIVE_TOLERANCE = 1e-12
NUMERIC_ABSOLUTE_TOLERANCE = 1e-15


def _sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _canonical_sha256(payload: object) -> str:
    return _sha256(
        json.dumps(
            payload,
            ensure_ascii=True,
            separators=(",", ":"),
            sort_keys=True,
        ).encode("ascii")
    )


def _git(root: Path, *arguments: str) -> str:
    completed = subprocess.run(
        ("git", *arguments),
        cwd=root,
        check=True,
        text=True,
        capture_output=True,
    )
    return completed.stdout.strip()


def _query(python: Path, source: str) -> str:
    completed = subprocess.run(
        (str(python), "-c", source),
        check=True,
        text=True,
        capture_output=True,
        env={**os.environ, "PYTHONNOUSERSITE": "1", "PYTHONPATH": ""},
    )
    return completed.stdout.strip()


def _lexical_absolute(path: Path) -> Path:
    return path.expanduser().absolute()


def _numeric(value: object) -> float | None:
    if not isinstance(value, str):
        return None
    token = value.strip()
    if not NUMERIC_TOKEN.fullmatch(token):
        return None
    try:
        return float(token)
    except ValueError:
        return None


def _diff(
    left: object,
    right: object,
    path: str = "$",
    *,
    tolerated: list[dict[str, object]] | None = None,
) -> list[str]:
    if isinstance(left, dict) and isinstance(right, dict):
        differences: list[str] = []
        for key in sorted(set(left) | set(right)):
            child = f"{path}.{key}"
            if key not in left:
                differences.append(f"{child}: missing from Web receipt")
            elif key not in right:
                differences.append(f"{child}: missing from wheel receipt")
            else:
                differences.extend(_diff(left[key], right[key], child, tolerated=tolerated))
        return differences
    if isinstance(left, list) and isinstance(right, list):
        differences = []
        if len(left) != len(right):
            differences.append(f"{path}.length: Web={len(left)}; wheel={len(right)}")
        for index, (left_item, right_item) in enumerate(zip(left, right, strict=False)):
            differences.extend(
                _diff(
                    left_item,
                    right_item,
                    f"{path}[{index}]",
                    tolerated=tolerated,
                )
            )
        return differences
    left_number = _numeric(left)
    right_number = _numeric(right)
    if (
        left_number is not None
        and right_number is not None
        and math.isclose(
            left_number,
            right_number,
            rel_tol=NUMERIC_RELATIVE_TOLERANCE,
            abs_tol=NUMERIC_ABSOLUTE_TOLERANCE,
        )
    ):
        if left != right and tolerated is not None:
            denominator = max(abs(left_number), abs(right_number), 1e-300)
            tolerated.append(
                {
                    "path": path,
                    "web": left,
                    "wheel": right,
                    "absolute_difference": abs(left_number - right_number),
                    "relative_difference": abs(left_number - right_number) / denominator,
                }
            )
        return []
    return [] if left == right else [f"{path}: Web={left!r}; wheel={right!r}"]


def _worker_command(
    *,
    python: Path,
    case: str,
    source_root: Path,
    work_root: Path,
    output: Path,
    input_root: Path,
    rscript: Path,
) -> list[str]:
    command = [
        str(python),
        str(WORKER),
        "--case",
        case,
        "--source-root",
        str(source_root),
        "--work-root",
        str(work_root),
        "--output",
        str(output),
    ]
    if case == "rna":
        command.extend(("--input-root", str(input_root)))
    if case == "rt-stop":
        command.extend(("--rscript", str(rscript)))
    return command


def _execute_worker(
    *,
    python: Path,
    command: list[str],
    tool_prefix: Path,
    retained_root: Path,
    runtime_label: str,
    redactions: dict[str, str],
) -> tuple[dict[str, Any], dict[str, object]]:
    stdout = retained_root / f"{runtime_label}.stdout.log"
    stderr = retained_root / f"{runtime_label}.stderr.log"
    environment = {
        **os.environ,
        "PATH": f"{tool_prefix / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}",
        "PYTHONNOUSERSITE": "1",
        "PYTHONPATH": "",
    }
    completed = subprocess.run(
        command,
        check=False,
        text=True,
        capture_output=True,
        env=environment,
    )
    stdout.write_text(completed.stdout, encoding="utf-8")
    stderr.write_text(completed.stderr, encoding="utf-8")
    displayed_command = [_redact(argument, redactions) for argument in command]
    execution = {
        "command": displayed_command,
        "exit_code": completed.returncode,
        "python": _query(python, "import sys; print(sys.version.split()[0])"),
        "stderr_sha256": _sha256(completed.stderr.encode()),
        "stdout_sha256": _sha256(completed.stdout.encode()),
    }
    if completed.returncode != 0:
        tail = "\n".join(completed.stderr.splitlines()[-20:])
        raise RuntimeError(f"{runtime_label} worker failed:\n{tail}")
    output_argument = Path(command[command.index("--output") + 1])
    payload = json.loads(output_argument.read_text(encoding="utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"{runtime_label} worker output must be a JSON object")
    return payload, execution


def _redact(value: str, replacements: dict[str, str]) -> str:
    result = value
    for source, target in sorted(replacements.items(), key=lambda item: -len(item[0])):
        result = result.replace(source, target)
    return result


def _redact_payload(value: Any, replacements: dict[str, str]) -> Any:
    if isinstance(value, str):
        return _redact(value, replacements)
    if isinstance(value, list):
        return [_redact_payload(item, replacements) for item in value]
    if isinstance(value, dict):
        return {str(key): _redact_payload(item, replacements) for key, item in value.items()}
    return value


def _wheel_metadata(
    wheel_python: Path,
    wheel: Path,
    repository_root: Path,
) -> tuple[Path, dict[str, Any]]:
    package_file = Path(
        _query(
            wheel_python,
            "import glycornascout; print(glycornascout.__file__)",
        )
    ).resolve()
    repository = repository_root.resolve()
    isolated_tmp = (repository / "tmp").resolve()
    source_checkout_import = (
        repository in package_file.parents and isolated_tmp not in package_file.parents
    )
    if source_checkout_import or "site-packages" not in package_file.parts:
        raise ValueError(
            "The wheel Python imports glycornascout from the source checkout instead of "
            f"the isolated environment: {package_file}"
        )
    runtime = package_file.parent / "resources/native-runtime"
    if not runtime.is_dir():
        raise ValueError(f"Installed wheel has no native runtime: {runtime}")
    metadata = {
        "distribution": "glycornascout",
        "version": _query(
            wheel_python,
            "from importlib.metadata import version; print(version('glycornascout'))",
        ),
        "wheel_filename": wheel.name,
    }
    return runtime, metadata


def _source_hashes(
    *,
    web_root: Path,
    pipeline_root: Path,
    wheel_runtime: Path,
) -> tuple[dict[str, object], str]:
    records: dict[str, object] = {}
    for name, relative in WEB_SOURCE_PATHS.items():
        records[name] = {
            "web": _file_sha256(web_root / relative),
            "wheel": _file_sha256(wheel_runtime / WHEEL_SOURCE_PATHS[name]),
        }
    for name, relative in PIPELINE_SOURCE_PATHS.items():
        records[name] = {
            "web": _file_sha256(pipeline_root / relative),
            "wheel": _file_sha256(wheel_runtime / WHEEL_SOURCE_PATHS[name]),
        }
    mismatched = [
        name
        for name, record in records.items()
        if isinstance(record, dict) and record["web"] != record["wheel"]
    ]
    if mismatched:
        raise ValueError("Web and wheel scientific source hashes differ: " + ", ".join(mismatched))
    payload = {
        name: record["wheel"]
        for name, record in sorted(records.items())
        if isinstance(record, dict)
    }
    return records, _canonical_sha256(payload)


def _tool_version(
    command: list[str],
    *,
    allowed_returncodes: tuple[int, ...] = (0,),
) -> str:
    completed = subprocess.run(command, check=False, text=True, capture_output=True)
    if completed.returncode not in allowed_returncodes:
        raise ValueError(f"Tool version command failed with {completed.returncode}: {command[0]}")
    text = (completed.stdout or completed.stderr).strip()
    return text.splitlines()[0] if text else ""


def _atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(json.dumps(payload, ensure_ascii=True, indent=2, sort_keys=True) + "\n")
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def _redaction_map(
    *,
    web_root: Path,
    pipeline_root: Path,
    package_root: Path,
    input_root: Path,
    tool_prefix: Path,
    rscript: Path,
    web_python: Path,
    wheel_python: Path,
    wheel_runtime: Path,
    work_root: Path,
) -> dict[str, str]:
    return {
        str(wheel_runtime): "<wheel-runtime>",
        str(web_root): "<web-root>",
        str(pipeline_root): "<pipeline-root>",
        str(package_root): "<package-root>",
        str(input_root): "<rna-input-root>",
        str(tool_prefix): "<tool-prefix>",
        str(rscript): "<rscript>",
        str(web_python): "<web-python>",
        str(wheel_python): "<wheel-python>",
        str(work_root): "<work-root>",
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--web-root", type=Path, required=True)
    parser.add_argument("--pipeline-root", type=Path, required=True)
    parser.add_argument("--web-python", type=Path, required=True)
    parser.add_argument("--wheel-python", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--rna-input-root", type=Path, required=True)
    parser.add_argument("--tool-prefix", type=Path, required=True)
    parser.add_argument("--rscript", type=Path, required=True)
    parser.add_argument("--work-root", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-web-commit", default=EXPECTED_WEB_COMMIT)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    web_root = args.web_root.resolve()
    pipeline_root = args.pipeline_root.resolve()
    web_python = _lexical_absolute(args.web_python)
    wheel_python = _lexical_absolute(args.wheel_python)
    wheel = args.wheel.resolve()
    input_root = args.rna_input_root.resolve()
    tool_prefix = args.tool_prefix.resolve()
    rscript = args.rscript.resolve()
    web_python_prefix = _query(web_python, "import sys; print(sys.prefix)")
    wheel_python_prefix = _query(wheel_python, "import sys; print(sys.prefix)")
    if web_python_prefix == wheel_python_prefix:
        raise ValueError("Web and wheel cases must use different Python environments")
    web_commit = _git(web_root, "rev-parse", "HEAD")
    if web_commit != args.expected_web_commit:
        raise ValueError(f"Web HEAD is {web_commit}; expected {args.expected_web_commit}")
    wheel_runtime, wheel_metadata = _wheel_metadata(wheel_python, wheel, ROOT)
    source_hashes, scientific_payload_sha256 = _source_hashes(
        web_root=web_root,
        pipeline_root=pipeline_root,
        wheel_runtime=wheel_runtime,
    )
    if args.work_root is None:
        temporary = tempfile.TemporaryDirectory(prefix="glycornascout-web-wheel-")
        work_root = Path(temporary.name)
    else:
        temporary = None
        work_root = args.work_root.resolve()
        work_root.mkdir(parents=True, exist_ok=True)
    case_specs = (
        (
            "rna",
            "rna-level-wga-native-counts",
            pipeline_root / "03-workflow-templates/main/01-build-templates/result/templates/"
            "isolated-v8/24-Cell-rerun-GSE224128/main/src",
            wheel_runtime
            / "unified/03-workflow-templates/main/01-build-templates/result/templates/"
            "isolated-v8/24-Cell-rerun-GSE224128/main/src",
        ),
        (
            "rt-stop",
            "site-level-rt-stop-replicated-and-exact",
            web_root / "main/webserver/glycoserver",
            wheel_runtime / "web/glycoserver",
        ),
        (
            "motif",
            "downstream-motif-full-meme-suite",
            web_root / "main/webserver/glycoserver",
            wheel_runtime / "web/glycoserver",
        ),
    )
    cases: list[dict[str, object]] = []
    pipeline_revision = _git(pipeline_root, "rev-parse", "HEAD")
    redactions = _redaction_map(
        web_root=web_root,
        pipeline_root=pipeline_root,
        package_root=ROOT,
        input_root=input_root,
        tool_prefix=tool_prefix,
        rscript=rscript,
        web_python=web_python,
        wheel_python=wheel_python,
        wheel_runtime=wheel_runtime,
        work_root=work_root,
    )
    try:
        for worker_case, case_id, web_source, wheel_source in case_specs:
            retained = work_root / case_id
            retained.mkdir(parents=True)
            web_output = retained / "web-worker.json"
            wheel_output = retained / "wheel-worker.json"
            web_command = _worker_command(
                python=web_python,
                case=worker_case,
                source_root=web_source,
                work_root=retained / "web-work",
                output=web_output,
                input_root=input_root,
                rscript=rscript,
            )
            wheel_command = _worker_command(
                python=wheel_python,
                case=worker_case,
                source_root=wheel_source,
                work_root=retained / "wheel-work",
                output=wheel_output,
                input_root=input_root,
                rscript=rscript,
            )
            web_payload, web_execution = _execute_worker(
                python=web_python,
                command=web_command,
                tool_prefix=tool_prefix,
                retained_root=retained,
                runtime_label="web",
                redactions=redactions,
            )
            web_payload = _redact_payload(web_payload, redactions)
            wheel_payload, wheel_execution = _execute_worker(
                python=wheel_python,
                command=wheel_command,
                tool_prefix=tool_prefix,
                retained_root=retained,
                runtime_label="wheel",
                redactions=redactions,
            )
            wheel_payload = _redact_payload(wheel_payload, redactions)
            web_comparison = dict(web_payload)
            wheel_comparison = dict(wheel_payload)
            web_comparison.pop("python", None)
            wheel_comparison.pop("python", None)
            tolerated: list[dict[str, object]] = []
            differences = _diff(
                web_comparison,
                wheel_comparison,
                tolerated=tolerated,
            )
            if differences:
                raise ValueError(
                    f"{case_id} scientific outputs differ:\n" + "\n".join(differences[:20])
                )
            cases.append(
                {
                    "case_id": case_id,
                    "kind": web_payload["kind"],
                    "status": "passed",
                    "comparison_rule": CASE_RULES[case_id],
                    "comparison": {
                        "differences": [],
                        "numeric_absolute_tolerance": NUMERIC_ABSOLUTE_TOLERANCE,
                        "numeric_relative_tolerance": NUMERIC_RELATIVE_TOLERANCE,
                        "tolerated_differences": tolerated,
                        "passed": True,
                        "worker_receipt_sha256": _canonical_sha256(web_comparison),
                    },
                    "execution": {
                        "isolation": "separate Python processes with empty PYTHONPATH",
                        "web": web_execution,
                        "wheel": wheel_execution,
                    },
                    "scientific_receipt": web_comparison,
                }
            )
    finally:
        if temporary is not None:
            temporary.cleanup()
    receipt = {
        "schema_version": 1,
        "receipt_kind": "web-wheel-representative-scientific-equivalence",
        "created_at": datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(timespec="seconds"),
        "status": "passed",
        "production_cutover": False,
        "production_equivalence_verified": True,
        "authority": {
            "repository": "GlycoRNA_webserver",
            "commit": web_commit,
            "worktree_status_sha256": _sha256(
                _git(
                    web_root,
                    "status",
                    "--porcelain=v1",
                    "--untracked-files=all",
                ).encode()
            ),
            "pipeline_revision": pipeline_revision,
            "source_hashes": source_hashes,
        },
        "package": {
            **wheel_metadata,
            "source_commit": _git(ROOT, "rev-parse", "HEAD"),
            "scientific_payload_sha256": scientific_payload_sha256,
        },
        "environment": {
            "cd_hit_est": _tool_version(
                [str(tool_prefix / "bin/cd-hit-est"), "-h"],
                allowed_returncodes=(0, 1),
            ),
            "fimo": _tool_version([str(tool_prefix / "bin/fimo"), "--version"]),
            "meme_suite": _tool_version([str(tool_prefix / "bin/ame"), "--version"]),
            "rscript": _tool_version([str(rscript), "--version"]),
            "streme": _tool_version([str(tool_prefix / "bin/streme"), "--version"]),
            "tool_prefix_layout": "external-prefix/bin",
        },
        "verification_scope": (
            "Three representative scientific cases only: WGA glycoRNA profiling identification "
            "from sealed native counts, GlycoRNA RT-stop mapping inference from native "
            "site-count matrices, and one complete Motif tool run. This does not certify every "
            "workflow or production Web activation."
        ),
        "limitations": [
            (
                "The RNA case begins at sealed WGA glycoRNA profiling native sequence counts; "
                "it does not rerun FASTQ preprocessing, alignment or transcript quantification."
            ),
            (
                "The RT-stop case uses a deterministic two-group count fixture to exercise "
                "both the replicated edgeR model and exact fallback model."
            ),
            (
                "The Motif case uses a deterministic synthetic site-window input and motif "
                "library while executing the full external MEME Suite and CD-HIT commands."
            ),
            (
                "A passing receipt establishes representative scientific equivalence, not "
                "production Web cutover or coverage of all 84 workflow/species combinations."
            ),
        ],
        "cases": cases,
    }
    _atomic_json(args.output.resolve(), receipt)
    print(f"wrote passed cross-runtime receipt with {len(cases)} cases to {args.output.resolve()}")
    print(
        "scope: WGA glycoRNA profiling native-count identification; "
        "GlycoRNA RT-stop mapping inference; "
        "complete Motif AME/FIMO/STREME"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
