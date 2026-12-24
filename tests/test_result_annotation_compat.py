"""Regression tests for Cell24 package-side annotation refresh."""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from glycornascout.errors import WorkflowError
from glycornascout.result_annotation_compat import (
    refresh_cell24_annotations,
    refresh_scoped_small_rna_annotations,
    scoped_small_rna_count_compatibility,
)
from glycornascout.results import ResultRepository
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


def _small_rna_fixture(tmp_path: Path) -> tuple[Path, dict[str, object], SimpleNamespace]:
    task = tmp_path / "task"
    task.mkdir(parents=True)
    direct = "ACGTTGCATGCAACGTTGCATGCA"
    reference_only = "GATTACAGATTACAGATTACA"
    design = {
        "pipeline_id": "spcgrna",
        "species": "human",
        "reference_source": "custom",
        "samples": [
            {"sample_id": "sample-a", "group_id": "colon-cancerous"},
            {"sample_id": "sample-b", "group_id": "colon-paracancerous"},
        ],
    }
    (task / "config.yaml").write_text(yaml.safe_dump({"web_design": design}), encoding="utf-8")
    _write_tsv(
        task / "analysis/result/candidates.tsv",
        ["candidate_id", "group_id", "rna_id", "rna_type", "description"],
        [
            {
                "candidate_id": "colon-cancerous:snoRNA|ENST_DIRECT",
                "group_id": "colon-cancerous",
                "rna_id": "colon-cancerous:snoRNA|ENST_DIRECT",
                "rna_type": "snoRNA",
                "description": "snoRNA|ENST_DIRECT",
            },
            {
                "candidate_id": "colon-paracancerous:snoRNA|ENST_DIRECT",
                "group_id": "colon-paracancerous",
                "rna_id": "colon-paracancerous:snoRNA|ENST_DIRECT",
                "rna_type": "snoRNA",
                "description": "snoRNA|ENST_DIRECT",
            },
            {
                "candidate_id": "colon-cancerous:rRNA|ENST_RNA",
                "group_id": "colon-cancerous",
                "rna_id": "colon-cancerous:rRNA|ENST_RNA",
                "rna_type": "rRNA",
                "description": "rRNA|ENST_RNA",
            },
            {
                "candidate_id": "colon-paracancerous:rRNA|ENST_RNA",
                "group_id": "colon-paracancerous",
                "rna_id": "colon-paracancerous:rRNA|ENST_RNA",
                "rna_type": "rRNA",
                "description": "rRNA|ENST_RNA",
            },
            {
                "candidate_id": "colon-cancerous:snoRNA|ENST_UNMATCHED",
                "group_id": "colon-cancerous",
                "rna_id": "snoRNA|ENST_UNMATCHED",
                "rna_type": "snoRNA",
                "description": "snoRNA|ENST_UNMATCHED",
            },
        ],
    )
    sources_dir = task / "reference/sources"
    sources_dir.mkdir(parents=True)
    metadata = sources_dir / "blast_metadata.tsv"
    _write_tsv(
        metadata,
        ["subject_id", "canonical_id", "rna_class", "source", "length"],
        [
            {
                "subject_id": "r0001",
                "canonical_id": "ENST_DIRECT",
                "rna_class": "snoRNA",
                "source": "Ensembl 116",
                "length": str(len(direct)),
            },
            {
                "subject_id": "r0002",
                "canonical_id": "ENST_RNA",
                "rna_class": "rRNA",
                "source": "Ensembl 116",
                "length": str(len(reference_only)),
            },
        ],
    )
    blast_fasta = sources_dir / "blast_fasta.fa"
    blast_fasta.write_text(f">r0001\n{direct}\n>r0002\n{reference_only}\n", encoding="utf-8")
    mature = sources_dir / "mature.fa"
    mature.write_text("", encoding="utf-8")
    coordinates = sources_dir / "rna_coordinates.tsv"
    _write_tsv(
        coordinates,
        [
            "reference_id",
            "reference_role",
            "reference_sha256",
            "chrom",
            "start_0",
            "end_exclusive",
            "strand",
            "assembly",
            "location_kind",
            "location_scope",
            "source",
            "reason",
        ],
        [
            {
                "reference_id": "ENST_DIRECT",
                "reference_role": "blast_fasta",
                "reference_sha256": hashlib.sha256(direct.encode("ascii")).hexdigest(),
                "chrom": "chr1",
                "start_0": "100",
                "end_exclusive": "124",
                "strand": "+",
                "assembly": "GRCh38.p14",
                "location_kind": "genomic",
                "location_scope": "Direct spliced transcript",
                "source": "Ensembl 116",
                "reason": "",
            },
            {
                "reference_id": "ENST_RNA",
                "reference_role": "blast_fasta",
                "reference_sha256": hashlib.sha256(reference_only.encode("ascii")).hexdigest(),
                "chrom": "ENST_RNA",
                "start_0": "0",
                "end_exclusive": "21",
                "strand": "+",
                "assembly": "GRCh38.p14",
                "location_kind": "rna_reference",
                "location_scope": "Full RNA reference sequence",
                "source": "Ensembl 116",
                "reason": "Direct RNA reference only; no verified genomic mapping",
            },
        ],
    )
    sources = {
        "blast_metadata": metadata,
        "blast_fasta": blast_fasta,
        "mature": mature,
        "rna_coordinates": coordinates,
    }
    bound = SimpleNamespace(annotations=lambda _design: sources)
    return task, design, bound


def test_refresh_scoped_small_rna_annotations_restores_direct_source_joins(
    tmp_path: Path,
) -> None:
    task, design, bound = _small_rna_fixture(tmp_path)
    with activated_runtime(_runtime(tmp_path)):
        refresh_scoped_small_rna_annotations(task, design, bound)
    payload = json.loads(
        (task / "analysis/result/candidate-annotations.json").read_text(encoding="utf-8")
    )
    records = payload["candidates"]
    assert set(records) == {
        "colon-cancerous:snoRNA|ENST_DIRECT",
        "colon-paracancerous:snoRNA|ENST_DIRECT",
        "colon-cancerous:rRNA|ENST_RNA",
        "colon-paracancerous:rRNA|ENST_RNA",
        "snoRNA|ENST_UNMATCHED",
    }
    for key in (
        "colon-cancerous:snoRNA|ENST_DIRECT",
        "colon-paracancerous:snoRNA|ENST_DIRECT",
    ):
        assert records[key]["rna_id"] == key
        assert records[key]["reference_ids"] == ["ENST_DIRECT"]
        assert records[key]["genomic_intervals"] == ["chr1:100-124(+)"]
        assert records[key]["annotation_status"] == "available"
        assert records[key]["location_status"] == "available"
    for key in (
        "colon-cancerous:rRNA|ENST_RNA",
        "colon-paracancerous:rRNA|ENST_RNA",
    ):
        assert records[key]["rna_id"] == key
        assert records[key]["reference_ids"] == ["ENST_RNA"]
        assert records[key]["genomic_intervals"] == []
        assert records[key]["reference_intervals"] == ["ENST_RNA:0-21(+)"]
        assert records[key]["location_status"] == "rna_reference"
        assert "no verified genomic mapping" in records[key]["location_reason"]
    unmatched = records["snoRNA|ENST_UNMATCHED"]
    assert unmatched["annotation_status"] == "unavailable"
    assert unmatched["genomic_intervals"] == []
    assert unmatched["reference_intervals"] == []
    assert unmatched["location_reason"]
    assert payload["annotation_quality"] == {
        "total": 5,
        "multiple_primary_ids": 0,
        "with_genomic_location": 2,
        "with_rna_reference_only": 2,
        "without_location": 1,
        "with_alternate_names": 0,
    }


def test_scoped_small_rna_count_compatibility_preserves_distribution(
    tmp_path: Path,
) -> None:
    task, _design, _ = _small_rna_fixture(tmp_path)
    for sample, counts in (
        (
            "sample-a",
            {"snoRNA|ENST_DIRECT": 4, "rRNA|ENST_RNA": 2, "snoRNA|ENST_UNMATCHED": 1},
        ),
        (
            "sample-b",
            {"snoRNA|ENST_DIRECT": 5, "rRNA|ENST_RNA": 3, "snoRNA|ENST_UNMATCHED": 0},
        ),
    ):
        _write_tsv(
            task / "analysis/native/samples" / sample / "counts.tsv",
            ["feature_id", "count"],
            [{"feature_id": key, "count": str(value)} for key, value in counts.items()],
        )
    (task / ".glycornascout-result-compatibility.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "kind": "legacy-result",
                "status": "committed",
                "candidate_namespace": "native",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    runtime = _runtime(tmp_path)
    repository = ResultRepository(task, runtime=runtime)
    data = repository.distribution()
    assert data["aligned_read_status"] == "available"
    assert data["selected_total"] == 15
    assert {sample["sample_id"]: sample["selected_total"] for sample in data["samples"]} == {
        "sample-a": 7,
        "sample-b": 8,
    }
    assert sum(item["value"] for item in data["final_rna_categories"]) == 5
    assert {item["name"]: item["value"] for item in data["aligned_read_categories"]} == {
        "snoRNA": 10,
        "rRNA": 5,
    }


def test_scoped_small_rna_count_compatibility_restores_rows(tmp_path: Path) -> None:
    task, design, _ = _small_rna_fixture(tmp_path)
    with activated_runtime(_runtime(tmp_path)):
        from glycoserver import result_distributions

        original = result_distributions._rows
        with scoped_small_rna_count_compatibility(task, design):
            assert result_distributions._rows is not original
        assert result_distributions._rows is original
