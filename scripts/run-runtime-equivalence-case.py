#!/usr/bin/env python3
# Purpose: Execute one isolated scientific case for Web-to-wheel equivalence
# Created: 2026-12-14
# Creator: Quasimodo
# Last modified: 2026-12-14
"""Run one scientific case against one explicitly selected runtime."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from types import ModuleType
from typing import Any


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _file_record(path: Path) -> dict[str, object]:
    return {"bytes": path.stat().st_size, "sha256": _sha256(path)}


def _module(path: Path, name: str) -> ModuleType:
    specification = importlib.util.spec_from_file_location(name, path)
    if specification is None or specification.loader is None:
        raise ValueError(f"Could not load runtime module: {path}")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _float_token(value: object) -> str:
    number = float(str(value))
    if math.isnan(number):
        return "NaN"
    if math.isinf(number):
        return "Infinity" if number > 0 else "-Infinity"
    return format(number, ".17g")


def _command_version(command: list[str]) -> str:
    completed = subprocess.run(
        command,
        check=True,
        text=True,
        capture_output=True,
    )
    text = (completed.stdout or completed.stderr).strip()
    return text.splitlines()[0] if text else ""


def _rna_payload(input_root: Path, source_root: Path) -> dict[str, object]:
    import pandas as pd  # type: ignore[import-untyped]

    source = source_root / "cell24-analysis.py"
    annotation_source = source_root / "web_cell24_annotations.py"
    module = _module(source, "isolated_cell24_analysis")
    native = input_root / "analysis/native"
    counts_path = native / "cohort/small-rna.counts.tsv"
    reference_path = input_root / "reference-contract.json"
    expected_path = input_root / "expected-native-candidates.tsv"

    matrix = pd.read_csv(counts_path, sep="\t", index_col=0).astype("int64")
    sample_names = ("pMN_WGA", "pMN_Input")
    totals = {
        sample: int(
            json.loads(
                (native / "samples" / sample / "quantification.json").read_text(encoding="utf-8")
            )["qc"]["mapped_weighted_reads"]
        )
        for sample in sample_names
    }
    rows = [
        {
            "sample": "pMN_WGA",
            "species": "mouse",
            "cohort": "pMN",
            "condition": "WGA",
        },
        {
            "sample": "pMN_Input",
            "species": "mouse",
            "cohort": "pMN",
            "condition": "Input",
        },
    ]
    filtered, family = module.prefilter(matrix, totals, "mouse", 30)
    annotation = module.annotations(native, rows, filtered.index)
    statistics = module.statistics(
        filtered,
        totals,
        "pMN_WGA",
        "pMN_Input",
        0.05,
        4,
    ).join(annotation)

    evidence = []
    for sequence, row in statistics.sort_index().iterrows():
        evidence.append(
            {
                "sequence": sequence,
                "purified_count": int(row["purified_count"]),
                "input_count": int(row["input_count"]),
                "fold": _float_token(row["fold"]),
                "fdr": _float_token(row["FDR"]),
                "rna_name": str(row["RNAname"]),
                "rna_type": str(row["RNAtype"]),
                "p_value": _float_token(row["pvalue"]),
                "purified_rpm": _float_token(row["purified_RPM"]),
                "input_rpm": _float_token(row["input_RPM"]),
                "enriched": bool(row["enriched"]),
            }
        )
    candidates = [record for record in evidence if record["enriched"] is True]
    expected = {row["sequence"] for row in _read_tsv(expected_path) if row.get("sequence")}
    calculated = {str(record["sequence"]) for record in candidates}
    if calculated != expected:
        missing = sorted(expected - calculated)
        extra = sorted(calculated - expected)
        raise ValueError(
            "Cell24 candidate set differs from the sealed native comparison; "
            f"missing={missing[:3]}; extra={extra[:3]}"
        )
    reference = json.loads(reference_path.read_text(encoding="utf-8"))
    inputs = {
        "counts": _file_record(counts_path),
        "expected-native-candidates": _file_record(expected_path),
        "reference-contract": _file_record(reference_path),
    }
    for sample in sample_names:
        for name in ("quantification.json", "sequence-annotations.tsv"):
            path = native / "samples" / sample / name
            inputs[f"samples/{sample}/{name}"] = _file_record(path)
    return {
        "case_id": "rna-level-wga-native-counts",
        "kind": "rna-workflow",
        "scope": (
            "saved WGA glycoRNA profiling native sequence counts through prefilter, right-tail "
            "Fisher/BH, candidate selection and representative annotation"
        ),
        "source": {
            "analysis": _file_record(source),
            "annotations": _file_record(annotation_source),
        },
        "inputs": inputs,
        "reference": reference,
        "parameters": {
            "cohort": "pMN",
            "comparison": "pMN_WGA",
            "control": "pMN_Input",
            "counts_per_library": 30,
            "fdr_strictly_less_than": 0.05,
            "rpm_fold_at_least": 4,
            "test": "right-tail Fisher exact; BH per comparison",
        },
        "matrix": {
            "columns": list(matrix.columns),
            "rows": len(matrix),
            "mapped_reads": totals,
        },
        "prefilter": family,
        "evidence": evidence,
        "candidates": candidates,
        "candidate_count": len(candidates),
        "candidate_set_matches_sealed_native_result": True,
        "unit": "exact sequence fragment/isoform per comparison",
        "python": sys.version.split()[0],
    }


def _rt_stop_payload(source_root: Path, work_root: Path, rscript: Path) -> dict[str, object]:
    source = source_root / "cell21_statistics.py"
    r_source = source_root / "cell21-site-statistics.R"
    probability = source_root / "probability.R"
    sys.path.insert(0, str(source_root.parent))
    from glycoserver.cell21_statistics import publish

    root = work_root / "rt-stop"
    native = root / "analysis/native"
    result = root / "analysis/result"
    sites_path = native / "cohort/human/enriched-source-sites.tsv"
    sites_path.parent.mkdir(parents=True)
    result.mkdir(parents=True)
    sites = [
        {
            "site_id": "A:main",
            "cohort": "A",
            "branch": "repeat",
            "strand": "+",
            "reference_id": "ref",
            "reference_position": "1",
        },
        {
            "site_id": "C:main",
            "cohort": "C",
            "branch": "repeat",
            "strand": "+",
            "reference_id": "ref",
            "reference_position": "2",
        },
    ]
    _write_tsv(sites_path, sites, list(sites[0]))
    _write_tsv(
        result / "candidates.tsv",
        [
            {"candidate_id": "Candidate-000001", "source_site_id": "A:main"},
            {"candidate_id": "Candidate-000002", "source_site_id": "C:main"},
        ],
        ["candidate_id", "source_site_id"],
    )
    evidence_fields = [
        "candidate_id",
        "group_id",
        "sample_id",
        "rna_id",
        "chromosome",
        "start0",
        "end0",
        "strand",
        "coordinate_system",
    ]
    _write_tsv(
        result / "evidence.tsv",
        [
            {
                "candidate_id": "Candidate-000001",
                "group_id": "A",
                "sample_id": "",
                "rna_id": "URS_EQUIVALENCE_A",
                "chromosome": "chr1",
                "start0": "100",
                "end0": "101",
                "strand": "+",
                "coordinate_system": "0-based half-open",
            },
            {
                "candidate_id": "Candidate-000002",
                "group_id": "C",
                "sample_id": "",
                "rna_id": "URS_EQUIVALENCE_C",
                "chromosome": "chr2",
                "start0": "200",
                "end0": "201",
                "strand": "+",
                "coordinate_system": "0-based half-open",
            },
        ],
        evidence_fields,
    )

    samples: list[dict[str, Any]] = []
    for group, input_size, enriched_size in (
        ("A", 2, 2),
        ("C", 1, 3),
    ):
        for condition, size in (("Input", input_size), ("Enriched", enriched_size)):
            for index in range(size):
                samples.append(
                    {
                        "group_id": group,
                        "condition": condition,
                        "sample_id": f"{group}-{condition}-{index + 1}",
                        "replicate_id": index + 1,
                    }
                )
    rng = random.Random(217)
    for sample in samples:
        sample_dir = native / "samples" / sample["sample_id"]
        sample_dir.mkdir(parents=True)
        rows: list[dict[str, object]] = []
        for site in range(1, 81):
            target = site in {1, 2}
            base = 100 if target and sample["condition"] == "Enriched" else 10 if target else 50
            count = (
                base
                + int(str(sample["replicate_id"]))
                + (rng.randrange(0, 3) if target else rng.randint(45, 55))
            )
            rows.append({"feature_id": f"repeat|+|ref:{site}", "count": count})
        _write_tsv(sample_dir / "counts.tsv", rows, ["feature_id", "count"])
        (sample_dir / "quantification.json").write_text(
            json.dumps({"qc": {"repeat": {"input_reads": 10000}}}) + "\n",
            encoding="utf-8",
        )

    design = {"pipeline_id": "cell21", "species": "human", "samples": samples}
    destination = publish(root, design, preserve_saved=True, rscript=rscript)
    candidate_rows = _read_tsv(destination)
    audit_path = result / "rt-stop-statistics.tsv.gz"
    with gzip.open(audit_path, "rt", encoding="utf-8", newline="") as stream:
        audit_rows = list(csv.DictReader(stream, delimiter="\t"))
    method_counts = Counter(row["statistics_method"] for row in audit_rows)
    if method_counts.get("edgeR quasi-likelihood", 0) == 0:
        raise ValueError("The replicated RT-stop fixture did not exercise the edgeR model")
    if method_counts.get("Exact RT-stop rate test", 0) == 0:
        raise ValueError("The unreplicated RT-stop fixture did not exercise the exact model")

    def normalized_candidate(row: dict[str, str]) -> dict[str, object]:
        return {
            "candidate_id": row["candidate_id"],
            "group_id": row["group_id"],
            "rna_id": row["rna_id"],
            "chromosome": row["chromosome"],
            "start0": int(row["start0"]),
            "end0": int(row["end0"]),
            "strand": row["strand"],
            "coordinate_system": row["coordinate_system"],
            "model_log2fc": row["model_log2fc"],
            "p_value": row["p_value"],
            "fdr": row["fdr"],
            "statistics_method": row["statistics_method"],
            "statistics_status": row["statistics_status"],
            "tested_source_sites": int(row["tested_source_sites"]),
        }

    normalized_audit = [
        {
            "group_id": row["group_id"],
            "feature_id": row["feature_id"],
            "model_log2fc": row["model_log2fc"],
            "p_value": row["p_value"],
            "fdr": row["fdr"],
            "statistics_method": row["statistics_method"],
            "statistics_depth": row["statistics_depth"],
        }
        for row in audit_rows
    ]
    edge_r_version = subprocess.run(
        [str(rscript), "-e", 'cat(as.character(packageVersion("edgeR")))'],
        check=True,
        text=True,
        capture_output=True,
    ).stdout.strip()
    inputs = {
        "candidates.tsv": _file_record(result / "candidates.tsv"),
        "evidence-input.tsv": _file_record(result / "evidence.tsv"),
        "source-sites.tsv": _file_record(sites_path),
    }
    for sample in samples:
        prefix = f"samples/{sample['sample_id']}"
        inputs[f"{prefix}/counts.tsv"] = _file_record(
            native / "samples" / sample["sample_id"] / "counts.tsv"
        )
        inputs[f"{prefix}/quantification.json"] = _file_record(
            native / "samples" / sample["sample_id"] / "quantification.json"
        )
    return {
        "case_id": "site-level-rt-stop-replicated-and-exact",
        "kind": "site-workflow",
        "scope": (
            "GlycoRNA RT-stop mapping source-site count matrices through replicated edgeR or "
            "exact rate testing, within-group BH and evidence projection"
        ),
        "source": {
            "statistics": _file_record(source),
            "r_model": _file_record(r_source),
            "probability": _file_record(probability),
        },
        "inputs": inputs,
        "reference": {
            "reference_id": "synthetic-equivalence-ref",
            "coordinate_system": "0-based half-open",
            "source_site_coordinates": sites,
        },
        "parameters": {
            "design": {
                "A": {"Input": 2, "Enriched": 2},
                "C": {"Input": 1, "Enriched": 3},
            },
            "replicated_test": "edgeR quasi-likelihood",
            "fallback_test": "Exact RT-stop rate test",
            "multiple_testing": "Benjamini-Hochberg over all observed source sites in group",
            "source_site_feature": "branch|strand|reference_id:reference_position",
        },
        "candidates": [normalized_candidate(row) for row in candidate_rows if not row["sample_id"]],
        "audit": {
            "path": audit_path.name,
            "rows": len(normalized_audit),
            "records": normalized_audit,
            "method_counts": dict(sorted(method_counts.items())),
        },
        "tools": {
            "R": _command_version([str(rscript), "--version"]),
            "edgeR": edge_r_version,
        },
        "unit": "RT-stop source-site reads",
        "python": sys.version.split()[0],
    }


def _motif_inputs(directory: Path, resource: Path) -> None:
    rng = random.Random(731)
    fasta: list[str] = []
    sites = ["site_id\tsequence_id\tposition\tlabel"]
    motif = "ACGTACGT"
    for label in ("positive", "control"):
        for index in range(10):
            sequence = [rng.choice("ACGT") for _ in range(51)]
            if label == "positive":
                sequence[20:28] = motif
            identifier = f"{label}_{index + 1}"
            fasta.extend((f">{identifier}", "".join(sequence)))
            sites.append(f"site_{identifier}\t{identifier}\t26\t{label}")
    (directory / "sequences.fasta").write_text("\n".join(fasta) + "\n", encoding="utf-8")
    (directory / "sites.tsv").write_text("\n".join(sites) + "\n", encoding="utf-8")
    (directory / "request.json").write_text(
        json.dumps(
            {
                "methods": ["ame", "fimo", "streme"],
                "mode": "site",
                "species": "equivalence",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    library = resource / "libraries"
    library.mkdir(parents=True)
    matrix_rows = (
        "0.85 0.05 0.05 0.05\n0.05 0.85 0.05 0.05\n0.05 0.05 0.85 0.05\n0.05 0.05 0.05 0.85\n"
    )
    (library / "equivalence.meme").write_text(
        "MEME version 5\n\n"
        "ALPHABET= ACGT\n\n"
        "strands: + -\n\n"
        "MOTIF ACGT-repeat\n"
        "letter-probability matrix: alength= 4 w= 8 nsites= 10 E= 0\n" + matrix_rows * 2,
        encoding="utf-8",
    )
    (library / "equivalence.json").write_text(
        json.dumps({"ACGT-repeat": {"rbp": "Synthetic ACGT-binding protein"}}) + "\n",
        encoding="utf-8",
    )


def _motif_payload(source_root: Path, work_root: Path) -> dict[str, object]:
    source = source_root / "motif_analysis.py"
    module = _module(source, "isolated_motif_analysis")
    root = work_root / "motif"
    directory = root / "job"
    resource = root / "resources"
    directory.mkdir(parents=True)
    resource.mkdir(parents=True)
    _motif_inputs(directory, resource)
    result = module.run_analysis(directory, resource, lambda **kwargs: None)
    if not result["provenance"]["commands"]:
        raise ValueError("Full Motif execution ran no external commands")
    if not result["fimo"]:
        raise ValueError("Full Motif execution produced no FIMO scientific output")

    output_files = (
        "result.json",
        "windows.tsv",
        "ame.tsv",
        "ame-summary.tsv",
        "fimo-positive/fimo.tsv",
        "fimo-control/fimo.tsv",
        "fimo-summary.tsv",
        "streme/streme.xml",
        "streme-summary.tsv",
    )
    normalized_commands = []
    for command in result["provenance"]["commands"]:
        normalized_commands.append(
            [
                Path(argument).name
                if str(argument).startswith(str(root))
                else str(argument).replace(str(root), "<case>")
                for argument in command
            ]
        )
    return {
        "case_id": "downstream-motif-full-meme-suite",
        "kind": "downstream-tool",
        "scope": (
            "complete site-window preparation, CD-HIT clustering, AME, FIMO and STREME "
            "with scientific result parsing"
        ),
        "source": {"analysis": _file_record(source)},
        "inputs": {
            "sequences.fasta": _file_record(directory / "sequences.fasta"),
            "sites.tsv": _file_record(directory / "sites.tsv"),
            "request.json": _file_record(directory / "request.json"),
            "libraries/equivalence.meme": _file_record(resource / "libraries/equivalence.meme"),
            "libraries/equivalence.json": _file_record(resource / "libraries/equivalence.json"),
        },
        "reference": {
            "library": "synthetic ACGT-repeat matrix",
            "database": "test-only deterministic library",
            "release": "equivalence-v1",
        },
        "parameters": result["parameters"],
        "summary": result["summary"],
        "methods": result["methods"],
        "ame": result["ame"],
        "fimo": result["fimo"],
        "streme": result["streme"],
        "hits": result["hits"][:200],
        "hit_total": result["hit_total"],
        "provenance": {
            "commands": normalized_commands,
            "input_sha256": result["provenance"]["input_sha256"],
            "library_sha256": result["provenance"]["library_sha256"],
            "software": result["provenance"]["software"],
        },
        "output_inventory": [name for name in output_files if (directory / name).is_file()],
        "unit": "motif hits and per-sequence enrichment fractions",
        "python": sys.version.split()[0],
    }


def _atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    encoded = json.dumps(payload, ensure_ascii=True, indent=2, sort_keys=True) + "\n"
    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        stream.write(encoded)
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        required=True,
        choices=("rna", "rt-stop", "motif"),
    )
    parser.add_argument("--source-root", type=Path, required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--input-root", type=Path)
    parser.add_argument("--rscript", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    source_root = args.source_root.resolve()
    work_root = args.work_root.resolve()
    work_root.mkdir(parents=True, exist_ok=True)
    if args.case == "rna":
        if args.input_root is None:
            raise ValueError("--input-root is required for the RNA case")
        payload = _rna_payload(args.input_root.resolve(), source_root)
    elif args.case == "rt-stop":
        if args.rscript is None:
            raise ValueError("--rscript is required for the RT-stop case")
        payload = _rt_stop_payload(source_root, work_root, args.rscript.resolve())
    else:
        payload = _motif_payload(source_root, work_root)
    _atomic_json(args.output.resolve(), payload)
    print(
        f"completed {args.case} equivalence worker: "
        f"python={sys.version.split()[0]} source={source_root}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
