"""Regression checks for shared result contracts synchronized from the Web runtime."""

from __future__ import annotations

import csv
import importlib
import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from glycornascout.result_annotation_compat import scoped_small_rna_count_compatibility
from glycornascout.runtime import RuntimePaths, activated_runtime

ROOT = Path(__file__).resolve().parents[1]
RPAL_TEMPLATE = (
    ROOT
    / "src/glycornascout/resources/native-runtime/unified/03-workflow-templates"
    / "main/01-build-templates/result/templates/isolated-rpal-v4"
    / "25-biorixv-rPAL-seq/main/src/rpal-enrichment.R"
)


def _bundled_runtime(tmp_path: Path) -> RuntimePaths:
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


def test_native_group_view_replacement_preserves_reference_snapshot(tmp_path: Path) -> None:
    output = tmp_path / "task"
    snapshot = output / "analysis/reference-source/reference-root.zip"
    snapshot.parent.mkdir(parents=True)
    snapshot.write_bytes(b"verified snapshot")
    native = output / "analysis/native"
    native.mkdir(parents=True)
    (native / "stale.txt").write_text("stale\n", encoding="utf-8")
    with activated_runtime(_bundled_runtime(tmp_path)):
        group_runtime = importlib.import_module("glycoserver.group_runtime")
        destination = group_runtime.build_native_view(
            [], output, {"species": "human", "pipeline_id": None}
        )
    assert destination == (output / "analysis/native").resolve()
    assert snapshot.read_bytes() == b"verified snapshot"
    assert not (destination / "stale.txt").exists()


def test_public_metrics_keep_finite_decimals_and_reject_invalid_values(tmp_path: Path) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        alignment = importlib.import_module("glycoserver.result_alignment")

    assert alignment.measurement("1.25e-3") == 0.00125
    for invalid in ("NaN", "Infinity", "-1", "1e309", True):
        assert alignment.measurement(invalid) is None
    assert alignment.public_metrics(
        {
            "input_reads": "12",
            "estimated_molecules": "1.25e-3",
            "em_converged": "false",
            "em_grouping_basis": "read",
            "em_last_l1_change": "Infinity",
            "unknown": 1,
        }
    ) == {
        "input_reads": 12,
        "estimated_molecules": 0.00125,
        "em_converged": False,
        "em_grouping_basis": "read",
    }
    tsv = alignment.legacy_tsv(
        [{"sample": "a", "em_converged": True}, {"sample": "b", "em_converged": False}]
    )
    assert "\ttrue\n" in tsv
    assert "\tfalse\n" in tsv
    alignment_tsv = alignment.alignment_tsv(
        {
            "rows": [
                {
                    "sample_id": "s1",
                    "group_id": "g1",
                    "condition": "Input",
                    "stages": [],
                    "details": [
                        {
                            "stage": "Usable UMI groups",
                            "unit": "UMI groups",
                            "count": None,
                            "status": "not_applicable",
                        }
                    ],
                }
            ]
        }
    )
    rows = list(csv.DictReader(alignment_tsv.splitlines(), delimiter="\t"))
    assert rows[0]["status"] == "not_applicable"
    assert "value" in rows[0]


def _merge_group_candidates(tmp_path: Path, pipeline_id: str) -> dict[str, str]:
    with activated_runtime(_bundled_runtime(tmp_path)):
        group_runtime = importlib.import_module("glycoserver.group_runtime")
    root = tmp_path / pipeline_id
    executions = []
    for label, candidate_id in (("group-a", "candidate-a"), ("group-b", "candidate-b")):
        result = root / label
        result.mkdir(parents=True)
        with (result / "candidates.tsv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=["candidate_id", "rna_id"],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerow({"candidate_id": candidate_id, "rna_id": "URS-shared"})
        executions.append(
            SimpleNamespace(
                label=label,
                result=result,
                design={"pipeline_id": pipeline_id},
            )
        )
    destination = root / "merged"
    group_runtime._merge_candidates(executions, destination, root)
    with (destination / "candidates.tsv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    return {row["candidate_id"]: row["rna_id"] for row in rows}


def test_cell21_group_merge_keeps_duplicate_rna_identity(tmp_path: Path) -> None:
    cell21 = _merge_group_candidates(tmp_path, "cell21")
    other = _merge_group_candidates(tmp_path, "rpal")
    assert set(cell21.values()) == {"URS-shared"}
    assert all(candidate == rna_id for candidate, rna_id in other.items())


def _cell21_group_prepare_fixture(directory: Path) -> dict[str, object]:
    directory.mkdir()
    design = {
        "pipeline_id": "cell21",
        "samples": [{"sample_id": "S1", "group_id": "HeLa"}],
    }
    with (directory / "native-samples.tsv").open("w", encoding="utf-8") as stream:
        stream.write("sample\tgroup_id\nS1\tHeLa\n")
    root_config = {
        "samples": str(directory / "native-samples.tsv"),
        "files": {},
        "parameters": {"mapq_min": 30},
        "reference_schema": "cell21-paperlike-repeat-trna-v1",
        "adapter_contract": {"engine_key": "cell21"},
        "web_design": design,
    }
    (directory / "config.yaml").write_text(yaml.safe_dump(root_config), encoding="utf-8")
    return design


def test_cell21_group_prepare_backfills_legacy_effective_without_rewriting_config(
    tmp_path: Path,
) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        group_runtime = importlib.import_module("glycoserver.group_runtime")
    directory = tmp_path / "task"
    design = _cell21_group_prepare_fixture(directory)
    effective_path = directory / "analysis/groups/group-hela/analysis/native/config/effective.json"
    effective_path.parent.mkdir(parents=True)
    effective_path.write_text(json.dumps({"parameters": {"mapq_min": 30}}), encoding="utf-8")
    fixed = (1_700_000_000_000_000_000, 1_700_000_000_000_000_000)
    os.utime(effective_path, ns=fixed)
    group_runtime.prepare(directory, design)
    group_config = yaml.safe_load(
        (directory / "analysis/groups/group-hela/config.yaml").read_text(encoding="utf-8")
    )
    assert "cell21_rtstop_filters" not in group_config["parameters"]
    effective = json.loads(effective_path.read_text(encoding="utf-8"))
    assert effective["parameters"]["cell21_rtstop_filters"] == {
        "repeat": "30",
        "trna": "unique",
        "genome": "30",
    }
    assert effective_path.stat().st_mtime_ns == fixed[1]


def test_cell21_group_prepare_sets_fixed_filters_before_first_materialization(
    tmp_path: Path,
) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        group_runtime = importlib.import_module("glycoserver.group_runtime")
    directory = tmp_path / "task"
    design = _cell21_group_prepare_fixture(directory)
    group_runtime.prepare(directory, design)
    group_config = yaml.safe_load(
        (directory / "analysis/groups/group-hela/config.yaml").read_text(encoding="utf-8")
    )
    assert group_config["parameters"]["cell21_rtstop_filters"] == {
        "repeat": "30",
        "trna": "unique",
        "genome": "30",
    }
    effective_path = directory / "analysis/groups/group-hela/analysis/native/config/effective.json"
    assert not effective_path.exists()


def test_reference_identity_participates_in_result_cache_compatibility(tmp_path: Path) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        annotations = importlib.import_module("glycoserver.result_annotations")
        distributions = importlib.import_module("glycoserver.result_distributions")
    design = {
        "reference_snapshot": "snapshot-a",
        "reference_revision": "revision-a",
        "reference_variant": "paperlike",
        "reference_schema": "schema-v3",
    }
    annotation_signature = annotations._signature({}, design)
    assert annotation_signature["reference"] == {
        "reference_snapshot": "snapshot-a",
        "reference_revision": "revision-a",
        "reference_variant": "paperlike",
        "reference_schema": "schema-v3",
    }
    legacy_annotation = {
        key: value for key, value in annotation_signature.items() if key != "reference"
    }
    legacy_annotation["version"] = "candidate-annotations-v16"
    assert (
        annotations._compatible_signature(legacy_annotation, annotation_signature, design) is False
    )
    assert annotations._compatible_signature(legacy_annotation, annotation_signature, {}) is True

    distribution_signature = distributions._signature([], design)
    legacy_distribution = {
        key: value for key, value in distribution_signature.items() if key != "reference"
    }
    legacy_distribution["version"] = "native-candidate-counts-v4"
    assert (
        distributions._compatible_signature(legacy_distribution, distribution_signature, design)
        is False
    )
    assert (
        distributions._compatible_signature(legacy_distribution, distribution_signature, {}) is True
    )


def test_small_rna_group_distribution_joins_prefixed_candidates_to_native_counts(
    tmp_path: Path,
) -> None:
    directory = tmp_path / "task"
    result = directory / "analysis/result"
    result.mkdir(parents=True)
    with (result / "candidates.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=["candidate_id", "rna_id", "rna_type", "group_id"],
        )
        writer.writeheader()
        for group in ("colon-cancerous", "colon-paracancerous"):
            identity = f"{group}:miRNA|hsa-let-7d-3p"
            writer.writerow(
                {
                    "candidate_id": identity,
                    "rna_id": identity,
                    "rna_type": "miRNA",
                    "group_id": group,
                }
            )
    for sample_id, count in (("sample-a", 5), ("sample-b", 7)):
        sample = directory / "analysis/native/samples" / sample_id
        sample.mkdir(parents=True)
        (sample / "counts.tsv").write_text(
            "feature_id\tcount\nmiRNA|hsa-let-7d-3p\t" + str(count) + "\n",
            encoding="utf-8",
        )
    design = {
        "pipeline_id": "spcgrna",
        "species": "human",
        "samples": [
            {
                "sample_id": "sample-a",
                "group_id": "colon-cancerous",
                "condition": "cancerous",
            },
            {
                "sample_id": "sample-b",
                "group_id": "colon-paracancerous",
                "condition": "paracancerous",
            },
        ],
    }
    with activated_runtime(_bundled_runtime(tmp_path)):
        distributions = importlib.import_module("glycoserver.result_distributions")
        with pytest.raises(ValueError, match="Final candidate identities"):
            distributions.build_distribution(directory, design)
        with scoped_small_rna_count_compatibility(directory, design):
            summary = distributions.build_distribution(directory, design)
            (directory / "analysis/native/samples/sample-b/counts.tsv").write_text(
                "feature_id\tcount\nmiRNA|missing-feature\t7\n", encoding="utf-8"
            )
            with pytest.raises(ValueError, match="Final candidate identities"):
                distributions.build_distribution(directory, design)
    assert summary["selected_total"] == 12
    assert summary["aligned_read_categories"] == [{"name": "miRNA", "value": 12}]
    assert summary["sample_support"] == {
        "sample-a": ["colon-cancerous:miRNA|hsa-let-7d-3p"],
        "sample-b": ["colon-paracancerous:miRNA|hsa-let-7d-3p"],
    }


def test_rpal_binding_guards_estimability_before_deseq_fit(tmp_path: Path) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        bindings = importlib.import_module("glycoserver.replicate_bindings")
    target = tmp_path / "rpal-enrichment.R"
    target.write_text(RPAL_TEMPLATE.read_text(encoding="utf-8"), encoding="utf-8")
    bindings.bind_rpal_enrichment(target)
    bound = target.read_text(encoding="utf-8")
    assert "replicated <- nlevels(cc$replicate) > 1L" in bound
    assert "estimable <- replicated && rank == ncol(design) && nrow(cc) > rank" in bound
    assert bound.index("if (estimable) tryCatch({") < bound.index("DESeqDataSetFromMatrix")
    assert "if (is.null(fitted))" in bound
    assert "norm <- sweep(counts[, selected, drop = FALSE], 2L, sf[selected], '/')" in bound
    assert "counts(dds, normalized = TRUE)" not in bound
    assert "res$model_status <- 'descriptive'" in bound


def test_motif_site_and_rna_limits_are_independent_and_enforced(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    with activated_runtime(_bundled_runtime(tmp_path)):
        motif = importlib.import_module("glycoserver.motif_analysis")
    assert motif.MAX_SITES == 50000
    assert motif.MAX_RNA_RECORDS == 20000

    directory = tmp_path / "motif"
    directory.mkdir()
    (directory / "request.json").write_text(json.dumps({"mode": "site"}), encoding="utf-8")
    (directory / "sequences.fasta").write_text(">s1\n" + "A" * 51 + "\n", encoding="utf-8")
    (directory / "sites.tsv").write_text(
        "site_id\tsequence_id\tposition\tlabel\ns1\ts1\t26\tpositive\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="Upload at most 0 site rows"):
        motif.run_analysis(
            directory,
            tmp_path / "motif-resources",
            lambda **_: None,
            max_sites=0,
        )

    monkeypatch.setattr(motif, "MAX_RNA_RECORDS", 0)
    with pytest.raises(ValueError, match="Upload at most 0 RNA records"):
        motif.prepare_rnas(
            {
                "positive.fasta": ">p1\nACGUACGU\n",
                "control.fasta": ">c1\nUGCAUGCA\n",
            }
        )
