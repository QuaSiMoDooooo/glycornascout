import json
from pathlib import Path

from glycornascout.report import generate_result_report


def test_report_is_self_contained_and_uses_public_identifiers(tmp_path: Path) -> None:
    result = tmp_path / "analysis/result"
    result.mkdir(parents=True)
    (result / "candidates.tsv").write_text(
        "candidate_id\trna_id\trna_name\trna_type\tsequence\tevidence_state\n"
        "c1\tURS1\tRNA <one>\tsnoRNA\tACGT\trna_enrichment_candidate\n"
        "SEQ_0123456789abcdef\tSEQ_0123456789abcdef\tRNA two\ttRNA\tTGCA\t"
        "rna_enrichment_candidate\n",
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
                }
            }
        ),
        encoding="utf-8",
    )
    report = generate_result_report(
        tmp_path,
        workflow_id="WGA-glycoRNA-profiling",
        species="mouse",
        project_evidence=lambda row: [dict(row, group_id="pMN")],
        public_text=lambda value, aliases: aliases[value] if value.startswith("SEQ_") else value,
        sections={
            "comparisons": {
                "rows": [
                    {
                        "group": "A <B>",
                        "name": "WGA vs Input",
                        "method": "Fisher",
                        "status": "read_level",
                    }
                ]
            }
        },
    )
    text = report.read_text(encoding="utf-8")
    assert "GlycoRNAScout" in text
    assert "WGA glycoRNA profiling" in text
    assert "RNA &lt;one&gt;" in text
    assert "snoRNA" in text
    assert "Candidate records" in text
    assert "A &lt;B&gt;" in text and "WGA vs Input" in text
    assert "<td>pMN</td><td><code>URS1</code>" in text
    assert "Candidate-000002" in text and "SEQ_" not in text
    assert "sha256" not in text.lower()
    assert "ACGT" not in text


def test_report_preserves_lexical_task_path_through_symlink(tmp_path: Path) -> None:
    physical = tmp_path / "tank" / "job"
    result = physical / "analysis/result"
    result.mkdir(parents=True)
    (result / "candidates.tsv").write_text(
        "candidate_id\trna_id\trna_name\trna_type\tsequence\tevidence_state\n",
        encoding="utf-8",
    )
    (result / "evidence.tsv").write_text(
        "candidate_id\tevidence_level\tcondition\tcount\n",
        encoding="utf-8",
    )
    (result / "candidate-annotations.json").write_text(
        json.dumps({"candidates": {}}),
        encoding="utf-8",
    )
    lexical = tmp_path / "mapped" / "job"
    lexical.parent.mkdir()
    lexical.symlink_to(physical, target_is_directory=True)

    report = generate_result_report(
        lexical,
        workflow_id="WGA-glycoRNA-profiling",
        species="mouse",
    )

    assert report == lexical / "report.html"
    assert report.relative_to(lexical) == Path("report.html")
    assert report.read_text(encoding="utf-8") == (physical / "report.html").read_text(
        encoding="utf-8"
    )
