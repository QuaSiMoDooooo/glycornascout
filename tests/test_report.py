import json
from pathlib import Path

from glycornascout.report import generate_result_report


def test_report_is_self_contained_and_uses_public_identifiers(tmp_path: Path) -> None:
    result = tmp_path / "analysis/result"
    result.mkdir(parents=True)
    (result / "candidates.tsv").write_text(
        "candidate_id\trna_id\trna_name\trna_type\tsequence\tevidence_state\n"
        "c1\tURS1\tRNA <one>\tsnoRNA\tACGT\trna_enrichment_candidate\n"
        "c2\tURS2\tRNA two\ttRNA\tTGCA\trna_enrichment_candidate\n",
        encoding="utf-8",
    )
    (result / "evidence.tsv").write_text(
        "candidate_id\tevidence_level\tcondition\tcount\nc1\trna\tWGA\t20\n",
        encoding="utf-8",
    )
    (result / "candidate-annotations.json").write_text(
        json.dumps(
            {
                "candidates": {
                    "URS1": {
                        "reference_ids": ["URS1"],
                        "rna_name": "RNA <one>",
                    },
                    "URS2": {
                        "reference_ids": ["URS2"],
                        "rna_name": "RNA two",
                    },
                }
            }
        ),
        encoding="utf-8",
    )
    report = generate_result_report(
        tmp_path,
        workflow_id="cell24",
        species="mouse",
    )
    text = report.read_text(encoding="utf-8")
    assert "GlycoRNAScout" in text
    assert "24-Cell-rerun-GSE224128" in text
    assert "RNA &lt;one&gt;" in text
    assert "snoRNA" in text
    assert "Candidate records" in text
    assert "sha256" not in text.lower()
    assert "ACGT" not in text
