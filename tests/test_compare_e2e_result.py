import csv
import gzip
import importlib.util
import json
from decimal import Decimal
from math import comb
from pathlib import Path
from types import ModuleType

import pytest


def _comparator() -> ModuleType:
    path = Path(__file__).parents[1] / "scripts/compare-e2e-result.py"
    spec = importlib.util.spec_from_file_location("compare_e2e_result", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _write_gzip_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _native_row(sequence: str, rna_type: str) -> dict[str, str]:
    return {
        "species": "mouse",
        "sequence": sequence,
        "cohort": "pMN",
        "comparison": "pMN_WGA",
        "input_sample": "pMN_Input",
        "purified_count": "10",
        "input_count": "1",
        "purified_mapped": "1000",
        "input_mapped": "1000",
        "purified_RPM": "10",
        "input_RPM": "1",
        "fold": "10",
        "pvalue": "0.01",
        "FDR": "0.02",
        "enriched": "True",
        "RNAname": f"name-{rna_type}",
        "RNAtype": rna_type,
        "stage": "genome" if rna_type == "Genome" else "ncrna",
    }


def test_cell24_audit_checks_tiny_tails_and_unbounded_fold(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    comparator = _comparator()
    probability = str(Decimal(1) / Decimal(comb(2000, 1000)))
    row = _native_row("AAAA", "rRNA") | {
        "purified_count": "1000",
        "input_count": "0",
        "purified_RPM": "1000000",
        "input_RPM": "0",
        "fold": "",
        "fold_change_status": "unbounded_increase",
        "pvalue": probability,
        "FDR": probability,
    }
    config = tmp_path / "effective.json"
    config.write_text("{}", encoding="utf-8")
    table = tmp_path / "tests.tsv"
    _write_tsv(table, list(row), [row])
    audit = comparator._cell24_statistics_audit(table, [row], config)
    assert float(probability) == 0.0
    assert audit["passed"] and audit["candidate_rows"] == 1

    row["FDR"] = "0"
    _write_tsv(table, list(row), [row])
    with pytest.raises(ValueError, match="unexpected zero probability in FDR"):
        comparator._cell24_statistics_audit(table, [row], config)


def test_cell24_unified_reference_accepts_annotation_reclassification(
    tmp_path: Path,
    monkeypatch,
) -> None:
    comparator = _comparator()
    monkeypatch.setattr(
        comparator,
        "_cell24_statistics_audit",
        lambda tests, candidates, effective: {
            "passed": True,
            "tested_rows": len(candidates),
            "candidate_rows": len(candidates),
        },
    )
    package = tmp_path / "package"
    baseline = tmp_path / "baseline"
    native_fields = list(_native_row("AAAA", "Genome"))
    baseline_native = [
        _native_row("AAAA", "Genome"),
        _native_row("CCCC", "rRNA"),
    ]
    package_native = [
        _native_row("AAAA", "circRNA"),
        _native_row("CCCC", "rRNA"),
    ]
    _write_tsv(
        baseline / "analysis/native/cohort/glycorna-candidates.tsv",
        native_fields,
        baseline_native,
    )
    _write_tsv(
        package / "analysis/native/cohort/glycorna-candidates.tsv",
        native_fields,
        package_native,
    )

    candidate_fields = [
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
    ]
    first_id = comparator._cell24_id("mouse", "AAAA")
    second_id = comparator._cell24_id("mouse", "CCCC")

    def candidate(candidate_id: str, rna_type: str, sequence: str) -> dict[str, str]:
        return {
            "candidate_id": candidate_id,
            "evidence_level": "rna",
            "locus": "",
            "rna_id": candidate_id,
            "rna_type": rna_type,
            "evidence_state": "rna_enrichment_candidate",
            "description": f"{rna_type}:{candidate_id}",
            "sequence": sequence,
            "enriched_comparisons": "pMN:pMN_WGA",
            "native_contrast_count": "1",
            "native_method": "native",
        }

    _write_tsv(
        baseline / "analysis/result/candidates.tsv",
        candidate_fields,
        [candidate(second_id, "rRNA", "CCCC")],
    )
    package_candidates = [
        candidate(first_id, "circRNA", "AAAA"),
        candidate(second_id, "rRNA", "CCCC"),
    ]
    _write_tsv(
        package / "analysis/result/candidates.tsv",
        candidate_fields,
        package_candidates,
    )
    evidence_fields = [
        "candidate_id",
        "evidence_level",
        "group_id",
        "sample_id",
        "run_id",
        "condition",
        "count",
        "rpm",
        "log2fc",
        "p_value",
        "fdr",
        "native_result",
        "evidence_state",
    ]
    _write_tsv(
        package / "analysis/result/evidence.tsv",
        evidence_fields,
        [
            {"candidate_id": first_id, "evidence_level": "rna"},
            {"candidate_id": second_id, "evidence_level": "rna"},
        ],
    )
    annotations = {
        "candidates": {
            first_id: {"rna_id": first_id},
            second_id: {"rna_id": second_id},
        },
        "annotation_quality": {
            "total": 2,
            "with_genomic_location": 2,
            "with_rna_reference_only": 0,
            "without_location": 0,
        },
    }
    annotations_path = package / "analysis/result/candidate-annotations.json"
    annotations_path.write_text(json.dumps(annotations), encoding="utf-8")

    receipt = comparator.compare_cell24_unified_reference(package, baseline)

    assert receipt["status"] == "matched"
    assert receipt["native_candidates"]["genome_reclassified"] == 1
    assert receipt["public_candidates"]["new_under_unified_reference"] == 1


def test_cell21_unified_reference_audits_annotation_expansion(
    tmp_path: Path,
) -> None:
    comparator = _comparator()
    package = tmp_path / "package"
    baseline = tmp_path / "baseline"
    native = package / "analysis/native/cohort"
    result = package / "analysis/result"
    human = native / "human"

    site_fields = [
        "site_id",
        "cohort",
        "branch",
        "reference_id",
        "reference_position",
        "strand",
        "reads_input",
        "RPM_input",
        "reads_enriched",
        "RPM_enriched",
        "log2FC",
        "site_enriched",
    ]
    site = {
        "site_id": "SITE_1",
        "cohort": "H9",
        "branch": "repeat",
        "reference_id": "REP_1",
        "reference_position": "10",
        "strand": "+",
        "reads_input": "1",
        "RPM_input": "0.1",
        "reads_enriched": "5",
        "RPM_enriched": "0.5",
        "log2FC": "2",
        "site_enriched": "True",
    }
    _write_tsv(human / "all-rtstop-sites.tsv", site_fields, [site])
    _write_tsv(human / "enriched-source-sites.tsv", site_fields, [site])
    _write_tsv(
        human / "source-site-assignment.tsv",
        [*site_fields, "assignment_status"],
        [{**site, "assignment_status": "annotated_candidate"}],
    )
    entity_fields = [
        "primary_rna_id",
        "annotation_coordinate",
        "chrom",
        "start",
        "end",
        "strand",
        "rna_type",
        "databases",
        "description",
        "entity_key",
        "enriched_source_sites",
        "cohorts",
        "candidate_sources",
    ]
    entity = {
        "primary_rna_id": "URS1",
        "annotation_coordinate": "1:100-110(+)",
        "chrom": "1",
        "start": "100",
        "end": "110",
        "strand": "+",
        "rna_type": "snoRNA",
        "databases": "RNAcentral",
        "description": "SNORD1",
        "entity_key": "URS1|1:100-110(+)",
        "enriched_source_sites": "1",
        "cohorts": "H9",
        "candidate_sources": "repeat",
    }
    _write_tsv(human / "rna-coordinate-entities.tsv", entity_fields, [entity])
    _write_tsv(
        human / "rna-stable-ids.tsv",
        ["primary_rna_id", "coordinate_entities", "rna_types"],
        [{"primary_rna_id": "URS1", "coordinate_entities": "1", "rna_types": "snoRNA"}],
    )
    projected_fields = [
        "projection_id",
        "site_id",
        "cohort",
        "branch",
        "reference_id",
        "chrom",
        "start",
        "end",
        "strand",
    ]
    projected = {
        "projection_id": "PROJ1",
        "site_id": "SITE_1",
        "cohort": "H9",
        "branch": "repeat",
        "reference_id": "REP_1",
        "chrom": "1",
        "start": "99",
        "end": "100",
        "strand": "+",
    }
    _write_tsv(human / "projected-enriched-sites.tsv", projected_fields, [projected])
    evidence_fields = [
        "projection_id",
        "site_id",
        "cohort",
        "branch",
        "reference_id",
        "chrom",
        "start",
        "end",
        "strand",
        "projection_locus_count",
        "projection_source",
        "primary_rna_id",
        "rna_type",
        "entity_key",
    ]
    annotation_evidence = {
        "projection_id": "PROJ1",
        "site_id": "SITE_1",
        "cohort": "H9",
        "branch": "repeat",
        "reference_id": "REP_1",
        "chrom": "1",
        "start": "99",
        "end": "100",
        "strand": "+",
        "projection_locus_count": "1",
        "projection_source": "selected-reference-map",
        "primary_rna_id": "URS1",
        "rna_type": "snoRNA",
        "entity_key": "URS1|1:100-110(+)",
    }
    _write_tsv(human / "annotation-evidence.tsv", evidence_fields, [annotation_evidence])

    candidate_fields = [
        "candidate_id",
        "evidence_level",
        "locus",
        "rna_id",
        "rna_type",
        "annotation_locus",
        "description",
        "evidence_state",
        "sources",
        "source_site_id",
        "source_reference",
        "source_position",
        "projection_locus_count",
        "projection_source",
    ]
    _write_tsv(baseline / "analysis/result/candidates.tsv", candidate_fields, [])
    candidate_id = comparator._cell21_candidate_id(
        "SITE_1",
        "PROJ1",
        "URS1|1:100-110(+)",
    )
    candidate = {
        "candidate_id": candidate_id,
        "evidence_level": "site",
        "locus": "1:99-100(+)",
        "rna_id": "URS1",
        "rna_type": "snoRNA",
        "annotation_locus": "1:100-110(+)",
        "description": "SNORD1",
        "evidence_state": "candidate_without_chemical_validation",
        "sources": "repeat",
        "source_site_id": "SITE_1",
        "source_reference": "REP_1",
        "source_position": "10",
        "projection_locus_count": "1",
        "projection_source": "selected-reference-map",
    }
    _write_tsv(result / "candidates.tsv", candidate_fields, [candidate])
    public_evidence_fields = [
        "candidate_id",
        "evidence_level",
        "group_id",
        "sample_id",
        "site",
        "log2fc",
        "fold_change_status",
        "p_value",
        "fdr",
        "reads_input",
        "reads_enriched",
        "rpm_input",
        "rpm_enriched",
        "branch",
        "evidence_state",
        "statistics_status",
        "statistics_method",
        "statistics_depth",
        "model_log2fc",
        "tested_source_sites",
    ]
    public_evidence = {
        "candidate_id": candidate_id,
        "evidence_level": "site",
        "group_id": "H9",
        "sample_id": "",
        "site": "1:99-100(+)",
        "log2fc": "2",
        "fold_change_status": "finite",
        "p_value": "0.02",
        "fdr": "0.03",
        "reads_input": "1",
        "reads_enriched": "5",
        "rpm_input": "0.1",
        "rpm_enriched": "0.5",
        "branch": "repeat",
        "evidence_state": "candidate_without_chemical_validation",
        "statistics_status": "tested",
        "statistics_method": "edgeR quasi-likelihood",
        "statistics_depth": "Stratum RT-stop counts",
        "model_log2fc": "1.5",
        "tested_source_sites": "1",
    }
    _write_tsv(result / "evidence.tsv", public_evidence_fields, [public_evidence])
    _write_gzip_tsv(
        result / "rt-stop-statistics.tsv.gz",
        [
            "group_id",
            "feature_id",
            "model_log2fc",
            "p_value",
            "fdr",
            "statistics_method",
            "statistics_depth",
        ],
        [
            {
                "group_id": "H9",
                "feature_id": "repeat|+|REP_1:10",
                "model_log2fc": "1.5",
                "p_value": "0.02",
                "fdr": "0.03",
                "statistics_method": "edgeR quasi-likelihood",
                "statistics_depth": "Stratum RT-stop counts",
            }
        ],
    )
    (result / "candidate-annotations.json").write_text(
        json.dumps(
            {
                "candidates": {"URS1": {"rna_id": "URS1"}},
                "annotation_quality": {
                    "total": 1,
                    "with_genomic_location": 1,
                    "with_rna_reference_only": 0,
                    "without_location": 0,
                },
            }
        ),
        encoding="utf-8",
    )
    (native / "identification-summary.json").write_text(
        json.dumps(
            {
                "species": [
                    {
                        "species": "human",
                        "source_sites": 1,
                        "enriched_source_sites": 1,
                        "coordinate_entities": 1,
                        "stable_ids": 1,
                        "projected_locus_rows": 1,
                        "assignment_counts": {"annotated_candidate": 1},
                    }
                ]
            }
        ),
        encoding="utf-8",
    )

    receipt = comparator.compare_cell21_unified_reference(package, baseline)

    assert receipt["status"] == "matched"
    assert receipt["public"]["candidate_rows"] == 1
    assert receipt["reference_delta"]["annotation_expansion_changed"] is True
