import json
from pathlib import Path

import pytest

from glycornascout.errors import ResultError
from glycornascout.examples import materialize_example
from glycornascout.result_contract import (
    COMPATIBILITY_MARKER,
    RUN_RECEIPT,
    RUN_STATE,
    build_artifact_inventory,
)
from glycornascout.results import ResultRepository


def _native_files(root: Path) -> Path:
    native = root / "analysis/result"
    native.mkdir(parents=True)
    (native / "candidates.tsv").write_text(
        "candidate_id\trna_id\trna_name\tsequence\n"
        "native-a\tURS1\tRNA one\tACGU\n"
        "native-b\tURS2\tRNA two\tUUAA\n",
        encoding="utf-8",
    )
    (native / "evidence.tsv").write_text(
        "candidate_id\tgroup_id\nnative-a\tA\nnative-b\tB\n",
        encoding="utf-8",
    )
    (native / "candidate-annotations.json").write_text(
        json.dumps(
            {
                "candidates": {
                    "URS1": {
                        "candidate_id": "native-a",
                        "reference_ids": ["URS1"],
                    },
                    "URS2": {
                        "candidate_id": "native-b",
                        "reference_ids": ["URS2"],
                    },
                }
            }
        ),
        encoding="utf-8",
    )
    return native


def _lifecycle(root: Path, status: str) -> None:
    (root / RUN_STATE).write_text(
        json.dumps(
            {
                "schema_version": 2,
                "status": status,
                "recoverable": status in {"staging", "failed"},
                "workflow": "WGA-glycoRNA-profiling",
            }
        )
        + "\n",
        encoding="utf-8",
    )


def _committed(root: Path) -> None:
    native = _native_files(root)
    public = root / "analysis/public"
    public.mkdir(parents=True)
    (public / "candidates.tsv").write_text(
        "candidate_id\trna_id\tsequence\n"
        "Candidate-000001\tURS1\tACGU\n"
        "Candidate-000002\tURS2\tUUAA\n",
        encoding="utf-8",
    )
    (public / "evidence.tsv").write_text(
        "candidate_id\tgroup_id\nCandidate-000001\tA\n",
        encoding="utf-8",
    )
    (public / "candidate-annotations.json").write_text(
        '{"candidates":{"Candidate-000001":{"reference_ids":["URS1"]}}}\n',
        encoding="utf-8",
    )
    artifacts, contract = build_artifact_inventory(public, public)
    (root / "glycornascout-run.json").write_text(
        json.dumps(
            {
                "schema_version": 2,
                "status": "committed",
                "artifacts": artifacts,
                "candidate_contract": contract,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    _lifecycle(root, "committed")
    assert native.is_dir()


@pytest.mark.parametrize("status", ["failed", "staging"])
def test_public_repository_rejects_non_committed_lifecycle(
    tmp_path: Path,
    status: str,
) -> None:
    _native_files(tmp_path)
    _lifecycle(tmp_path, status)
    output = tmp_path / "export.tsv"
    with pytest.raises(ResultError, match=status):
        ResultRepository(tmp_path)
    assert not output.exists()


def test_internal_staging_path_can_read_precommit_candidates(tmp_path: Path) -> None:
    _native_files(tmp_path)
    _lifecycle(tmp_path, "staging")
    with pytest.raises(ResultError, match="staging"):
        ResultRepository(tmp_path)
    repository = ResultRepository(tmp_path, allow_internal_staging=True)
    assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"


def test_committed_lifecycle_without_receipt_is_rejected(tmp_path: Path) -> None:
    _native_files(tmp_path)
    _lifecycle(tmp_path, "committed")
    with pytest.raises(ResultError, match="no committed run receipt"):
        ResultRepository(tmp_path)


def test_legacy_schema_one_committed_lifecycle_requires_an_explicit_marker(
    tmp_path: Path,
) -> None:
    _native_files(tmp_path)
    _lifecycle(tmp_path, "committed")
    (tmp_path / RUN_RECEIPT).write_text(
        json.dumps(
            {
                "schema_version": 1,
                "status": "committed",
                "workflow": "WGA-glycoRNA-profiling",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ResultError, match="explicit legacy-result compatibility marker"):
        ResultRepository(tmp_path)

    (tmp_path / COMPATIBILITY_MARKER).write_text(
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
    repository = ResultRepository(tmp_path)
    assert repository.result_dir == tmp_path / "analysis/result"
    assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"


def test_explicit_legacy_annotations_join_by_unique_reference_accession(
    tmp_path: Path,
) -> None:
    public = tmp_path / "analysis/public"
    public.mkdir(parents=True)
    (public / "candidates.tsv").write_text(
        "candidate_id\trna_id\tsequence\n"
        "Candidate-000001\tURS00027E1AA4_10090\tAAATCGGTCGTCCGACC\n",
        encoding="utf-8",
    )
    (public / "evidence.tsv").write_text(
        "candidate_id\tgroup_id\nCandidate-000001\tpMN\n",
        encoding="utf-8",
    )
    (public / "candidate-annotations.json").write_text(
        json.dumps(
            {
                "candidates": {
                    "SEQ_9b1a1ae8af798079ff2015d2": {
                        "candidate_id": "SEQ_9b1a1ae8af798079ff2015d2",
                        "rna_id": "SEQ_9b1a1ae8af798079ff2015d2",
                        "reference_ids": ["URS00027E1AA4_10090"],
                    }
                }
            }
        )
        + "\n",
        encoding="utf-8",
    )
    (tmp_path / RUN_RECEIPT).write_text(
        json.dumps(
            {
                "schema_version": 1,
                "status": "committed",
                "workflow": "WGA-glycoRNA-profiling",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    _lifecycle(tmp_path, "committed")
    (tmp_path / COMPATIBILITY_MARKER).write_text(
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

    repository = ResultRepository(tmp_path)
    annotation = repository.annotations()["Candidate-000001"]
    assert annotation["candidate_id"] == "Candidate-000001"
    assert annotation["reference_ids"] == ["URS00027E1AA4_10090"]


def test_inconsistent_receipt_is_rejected_before_export(tmp_path: Path) -> None:
    _committed(tmp_path)
    (tmp_path / "analysis/public/candidates.tsv").write_text(
        "candidate_id\trna_id\tsequence\n"
        "Candidate-000001\tURS1\tAAAA\n"
        "Candidate-000002\tURS2\tUUAA\n",
        encoding="utf-8",
    )
    with pytest.raises(ResultError, match=r"size|SHA-256"):
        ResultRepository(tmp_path)


def test_missing_receipt_with_candidates_requires_explicit_compatibility(
    tmp_path: Path,
) -> None:
    _native_files(tmp_path)
    with pytest.raises(ResultError, match="explicit compatibility marker"):
        ResultRepository(tmp_path)
    (tmp_path / COMPATIBILITY_MARKER).write_text(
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
    repository = ResultRepository(tmp_path)
    assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"


def test_packaged_example_is_an_explicit_supported_compatibility_path(
    tmp_path: Path,
) -> None:
    output = tmp_path / "example"
    materialize_example(output)
    repository = ResultRepository(output)
    assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"
    assert repository.find(rna_id="Candidate-000001")["rna_id"] == "URS00027E1AA4_10090"


def test_legacy_candidate_views_and_exports_share_public_ids(tmp_path: Path) -> None:
    _native_files(tmp_path)
    (tmp_path / COMPATIBILITY_MARKER).write_text(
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
    repository = ResultRepository(tmp_path)
    candidates = repository.candidates()
    assert [row["candidate_id"] for row in candidates] == [
        "Candidate-000001",
        "Candidate-000002",
    ]
    assert repository.find(rna_id="Candidate-000002")["candidate_id"] == ("Candidate-000002")
    assert repository.annotation(candidates[0])["candidate_id"] == "Candidate-000001"

    candidate_export = repository.export_table("candidates", tmp_path / "candidates.tsv")
    evidence_export = repository.export_table("evidence", tmp_path / "evidence.tsv")
    assert "native-a" not in candidate_export.read_text(encoding="utf-8")
    assert "Candidate-000001" in candidate_export.read_text(encoding="utf-8")
    assert "native-a" not in evidence_export.read_text(encoding="utf-8")
    assert "Candidate-000001" in evidence_export.read_text(encoding="utf-8")
