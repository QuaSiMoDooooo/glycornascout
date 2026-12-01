from pathlib import Path

import pytest

from glycornascout.errors import ResultError
from glycornascout.results import ResultRepository


def _result(tmp_path: Path) -> ResultRepository:
    result_dir = tmp_path / "analysis/result"
    result_dir.mkdir(parents=True)
    (result_dir / "candidates.tsv").write_text(
        "candidate_id\trna_id\trna_name\tdescription\tsequence\n"
        "c1\tURS1\tRNA one\tfirst RNA\tACGU\n"
        "c2\tURS2\tRNA two\tsecond RNA\tUUAA\n",
        encoding="utf-8",
    )
    (result_dir / "candidate-annotations.json").write_text(
        '{"candidates":{"URS1":{"reference_ids":["URS1"]}}}\n',
        encoding="utf-8",
    )
    return ResultRepository(tmp_path)


def test_find_by_public_id_and_name(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    assert repository.find(rna_id="URS2")["candidate_id"] == "c2"
    assert repository.find(rna_name="first RNA")["candidate_id"] == "c1"


def test_fasta_uses_exact_candidate_sequence(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    assert repository.fasta(rna_id="URS1") == ">URS1\nACGT\n"


def test_find_rejects_missing_selector(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    with pytest.raises(ResultError, match="Provide rna_id or rna_name"):
        repository.find()


def test_missing_sequence_has_actionable_error(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    path = repository.candidates_path
    path.write_text(
        "candidate_id\trna_id\trna_name\nc1\tURS1\tRNA one\n",
        encoding="utf-8",
    )
    with pytest.raises(ResultError, match="Site-level extraction"):
        repository.sequence(repository.find(rna_id="URS1"))
