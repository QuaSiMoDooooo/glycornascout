"""Regression tests for Cell24 package-side annotation refresh."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from glycornascout.errors import WorkflowError
from glycornascout.result_annotation_compat import refresh_cell24_annotations
from glycornascout.runtime import RuntimePaths, activated_runtime

ROOT = Path(__file__).resolve().parents[1]


def _runtime(tmp_path: Path) -> RuntimePaths:
    root = ROOT / "src/glycornascout/resources/native-runtime"
    return RuntimePaths(
        project_root=tmp_path / "runtime-project",
        pipeline_root=tmp_path / "pipeline",
        webserver_root=root / "web",
        unified_root=root / "unified",
        registry_directory=root / "registry",
        python_executable=Path(sys.executable),
        environment_prefix=Path(sys.prefix),
        source="test",
    )


def _write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _cell24_fixture(tmp_path: Path) -> tuple[Path, dict[str, object], SimpleNamespace]:
    task = tmp_path / "task"
    task.mkdir(parents=True)
    sequence = "ACGTACGTTGCAAGCTTACGATCGTAGCTAGCTGATCGTACGTTAGCGATCGATGCTAGCTAGGCTAACCGTTAAGCACG"
    candidate_id = "SEQ_044d15a4b7177f698cc7689c"
    design = {
        "pipeline_id": "cell24",
        "species": "mouse",
        "reference_source": "custom",
        "samples": [
            {"sample_id": "syn_Input", "group_id": "Syn", "condition": "Input"},
            {"sample_id": "syn_WGA", "group_id": "Syn", "condition": "WGA"},
        ],
    }
    (task / "config.yaml").write_text(yaml.safe_dump({"web_design": design}), encoding="utf-8")
    _write_tsv(
        task / "analysis/result/candidates.tsv",
        [
            "candidate_id",
            "evidence_level",
            "locus",
            "rna_id",
            "rna_type",
            "evidence_state",
            "description",
            "sequence",
            "enriched_comparisons",
            "native_contrast_count",
            "native_method",
        ],
        [
            {
                "candidate_id": candidate_id,
                "evidence_level": "rna",
                "locus": "",
                "rna_id": candidate_id,
                "rna_type": "rRNA",
                "evidence_state": "rna_enrichment_candidate",
                "description": "rRNA__TX1",
                "sequence": sequence,
                "enriched_comparisons": "Syn:WGA",
                "native_contrast_count": "1",
                "native_method": "synthetic",
            }
        ],
    )
    _write_tsv(
        task / "analysis/result/evidence.tsv",
        ["candidate_id", "group_id", "native_result"],
        [
            {
                "candidate_id": candidate_id,
                "group_id": "Syn:WGA",
                "native_result": json.dumps({"cohort": "Syn", "comparison": "WGA"}),
            }
        ],
    )
    _write_tsv(
        task / "analysis/native/cohort/small-rna-annotations.tsv",
        ["species", "sequence", "RNAname", "RNAtype", "stage"],
        [
            {
                "species": "mouse",
                "sequence": sequence,
                "RNAname": "rRNA__TX1",
                "RNAtype": "rRNA",
                "stage": "ncrna",
            }
        ],
    )
    for sample in ("syn_Input", "syn_WGA"):
        _write_tsv(
            task / f"analysis/native/samples/{sample}/sequence-annotations.tsv",
            ["species", "sequence", "RNAname", "RNAtype", "stage", "start", "end", "strand"],
            [
                {
                    "species": "mouse",
                    "sequence": sequence,
                    "RNAname": "rRNA__TX1",
                    "RNAtype": "rRNA",
                    "stage": "ncrna",
                    "start": "0",
                    "end": "80",
                    "strand": "+",
                }
            ],
        )
    metadata = task / "reference/sources/ncrna_metadata.tsv"
    _write_tsv(
        metadata,
        [
            "reference_id",
            "RNAname",
            "type",
            "rna_name",
            "chrom",
            "start_0",
            "end_exclusive",
            "strand",
            "length",
            "sequence_sha256",
            "assembly",
            "location_kind",
            "location_scope",
            "reference_sha256",
            "reference_rank",
            "canonical_reference_id",
            "canonical_rna_name",
            "alternate_reference_ids",
        ],
        [
            {
                "reference_id": "rRNA__TX1",
                "RNAname": "rRNA__TX1",
                "type": "rRNA",
                "rna_name": "rRNA__TX1",
                "chrom": "chr1",
                "start_0": "0",
                "end_exclusive": "80",
                "strand": "+",
                "length": "80",
                "sequence_sha256": "synthetic",
                "assembly": "synthetic-cell24-v1",
                "location_kind": "genomic",
                "location_scope": "Reference RNA span including 50 nt flanks",
                "reference_sha256": "synthetic",
                "reference_rank": "0",
                "canonical_reference_id": "rRNA__TX1",
                "canonical_rna_name": "rRNA__TX1",
                "alternate_reference_ids": "[]",
            }
        ],
    )
    fasta = task / "reference/sources/ncrna_fasta.fa"
    fasta.parent.mkdir(parents=True, exist_ok=True)
    fasta.write_text(f">rRNA__TX1\n{sequence}\n", encoding="utf-8")
    sources = {"ncrna_metadata": metadata, "ncrna_fasta": fasta}
    bound = SimpleNamespace(annotations=lambda _design: sources)
    return task, design, bound


def test_refresh_cell24_annotations_uses_evidence_group_for_custom_reference(
    tmp_path: Path,
) -> None:
    task, design, bound = _cell24_fixture(tmp_path)
    with activated_runtime(_runtime(tmp_path)):
        refresh_cell24_annotations(task, design, bound)
    payload = json.loads(
        (task / "analysis/result/candidate-annotations.json").read_text(encoding="utf-8")
    )
    record = payload["candidates"]["SEQ_044d15a4b7177f698cc7689c"]
    assert record["reference_ids"] == ["TX1"]
    assert record["rna_name"] == "TX1"
    assert record["genomic_intervals"] == ["chr1:0-80(+)"]
    assert record["annotation_status"] == "available"
    assert record["location_status"] == "available"


def test_refresh_cell24_annotations_translates_source_failure(tmp_path: Path) -> None:
    task, design, _ = _cell24_fixture(tmp_path)
    bound = SimpleNamespace(
        annotations=lambda _design: (_ for _ in ()).throw(OSError("cell24 source unavailable"))
    )
    with (
        activated_runtime(_runtime(tmp_path)),
        pytest.raises(
            WorkflowError, match="WGA glycoRNA profiling annotation refresh failed"
        ) as caught,
    ):
        refresh_cell24_annotations(task, design, bound)
    assert "cell24" not in str(caught.value)
