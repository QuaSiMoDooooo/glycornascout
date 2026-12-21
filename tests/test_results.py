import hashlib
import io
import json
import sys
import tarfile
from contextlib import nullcontext
from pathlib import Path
from types import ModuleType

import pytest

from glycornascout.errors import ResultError
from glycornascout.result_contract import (
    COMPATIBILITY_MARKER,
    annotation_record_count,
    build_artifact_inventory,
    migrate_result_receipt,
)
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
    return ResultRepository(tmp_path)


def test_result_repository_translates_path_resolution_failure(tmp_path: Path) -> None:
    loop = tmp_path / "loop"
    loop.symlink_to(loop)
    with pytest.raises(ResultError, match="Could not normalize result directory"):
        ResultRepository(loop)


def _committed_repository(tmp_path: Path) -> ResultRepository:
    public = tmp_path / "analysis/public"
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
    (tmp_path / "glycornascout-run.json").write_text(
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
    return ResultRepository(tmp_path)


def _schema3_repository(
    tmp_path: Path,
    *,
    recorded_root: Path | None = None,
) -> ResultRepository:
    public = tmp_path / "analysis/public"
    public.mkdir(parents=True)
    (public / "candidates.tsv").write_text(
        "candidate_id\trna_id\tsequence\n"
        "Candidate-000001\tURS1\tACGU\n"
        "Candidate-000002\tURS2\tUUAA\n",
        encoding="utf-8",
    )
    (public / "evidence.tsv").write_text(
        "candidate_id\tgroup_id\tcount\nCandidate-000001\tA\t7\nCandidate-000002\tA\t3\n",
        encoding="utf-8",
    )
    (public / "candidate-annotations.json").write_text(
        '{"candidates":{"Candidate-000001":{"reference_ids":["URS1"]},'
        '"Candidate-000002":{"reference_ids":["URS2"]}}}\n',
        encoding="utf-8",
    )
    (public / "result-sections.json").write_text(
        json.dumps(
            {
                "samples": None,
                "evidence": {"total": 2},
                "alignment": None,
                "sealed": True,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    (public / "rna-distribution.json").write_text(
        json.dumps(
            {
                "aligned_read_status": "available",
                "aligned_read_categories": [{"name": "snoRNA", "value": 10}],
                "sealed": True,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    artifacts, contract = build_artifact_inventory(
        public,
        public,
        derived_kinds={"sections", "distribution"},
    )
    if recorded_root is not None:
        for record in artifacts.values():
            path = Path(str(record["path"]))
            record["path"] = str(recorded_root / path)
    (tmp_path / "glycornascout-run.json").write_text(
        json.dumps(
            {
                "schema_version": 3,
                "status": "committed",
                "artifacts": artifacts,
                "candidate_contract": contract,
            }
        )
        + "\n",
        encoding="utf-8",
    )
    return ResultRepository(tmp_path)


def _rewrite_artifact_record(root: Path, kind: str, path: Path) -> None:
    receipt_path = root / "glycornascout-run.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    record = receipt["artifacts"][kind]
    record["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    record["bytes"] = path.stat().st_size
    if kind in {"candidates", "evidence", "samples", "alignment"}:
        record["rows"] = max(0, len(path.read_text(encoding="utf-8").splitlines()) - 1)
    elif kind == "annotations":
        record["records"] = annotation_record_count(path)
    receipt_path.write_text(json.dumps(receipt) + "\n", encoding="utf-8")


def test_committed_receipt_uses_and_validates_public_artifacts(tmp_path: Path) -> None:
    repository = _committed_repository(tmp_path)
    assert repository.result_dir == tmp_path / "analysis/public"
    assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"
    assert list(repository.annotations()) == ["Candidate-000001"]


def test_committed_receipt_rejects_tampered_artifact(tmp_path: Path) -> None:
    repository = _committed_repository(tmp_path)
    repository.candidates_path.write_text(
        "candidate_id\trna_id\tsequence\n"
        "Candidate-000001\tURS1\tAAAA\n"
        "Candidate-000002\tURS2\tUUAA\n",
        encoding="utf-8",
    )
    with pytest.raises(ResultError, match=r"size|SHA-256"):
        ResultRepository(tmp_path)


def test_schema3_public_reads_are_sealed_and_call_order_independent(tmp_path: Path) -> None:
    repository = _schema3_repository(tmp_path)
    native = tmp_path / "analysis/result"
    native.mkdir(parents=True)
    (native / "candidates.tsv").write_text(
        "candidate_id\trna_id\tsequence\nCandidate-000001\tMUTATED\tNNNN\n",
        encoding="utf-8",
    )
    (native / "evidence.tsv").write_text(
        "candidate_id\tgroup_id\tcount\nCandidate-000001\tMUTATED\t999\n",
        encoding="utf-8",
    )
    expected_candidates = (repository.result_dir / "candidates.tsv").read_bytes()
    expected_evidence = (repository.result_dir / "evidence.tsv").read_bytes()
    assert repository.sections()["sealed"] is True
    assert repository.distribution()["sealed"] is True
    first = repository.export_table("candidates", tmp_path / "first-candidates.tsv")
    second = repository.export_table("evidence", tmp_path / "first-evidence.tsv")
    (native / "candidates.tsv").unlink()
    (native / "evidence.tsv").unlink()
    repository.runtime = object()
    third = repository.export_table("candidates", tmp_path / "second-candidates.tsv")
    fourth = repository.export_table("evidence", tmp_path / "second-evidence.tsv")
    assert first.read_bytes() == third.read_bytes() == expected_candidates
    assert second.read_bytes() == fourth.read_bytes() == expected_evidence


def test_schema3_repository_revalidates_after_open(tmp_path: Path) -> None:
    repository = _schema3_repository(tmp_path)
    repository.candidates_path.write_bytes(b"changed after open\n")
    with pytest.raises(ResultError, match=r"size|SHA-256"):
        repository.candidates()


def test_schema3_native_export_reads_task_result_archive(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repository = _schema3_repository(tmp_path)
    native = tmp_path / "analysis/result"
    native.mkdir(parents=True)
    archive_path = native / "native-results.tar.gz"
    with tarfile.open(archive_path, "w:gz") as archive:
        data = b'{"workflow":"general"}\n'
        member = tarfile.TarInfo("summary.json")
        member.size = len(data)
        archive.addfile(member, io.BytesIO(data))
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda runtime: nullcontext())
    projection = ModuleType("glycoserver.public_results")
    projection.public_native_archive = lambda path, candidates: None
    monkeypatch.setitem(sys.modules, projection.__name__, projection)
    repository.runtime = object()
    exported = repository.export_artifact("native", tmp_path / "exported-native.tar.gz")
    with tarfile.open(exported, "r:gz") as archive:
        assert json.load(archive.extractfile("summary.json")) == {"workflow": "General Pipeline"}
    assert archive_path.is_file()


@pytest.mark.parametrize(
    ("kind", "filename", "payload", "message"),
    [
        (
            "evidence",
            "evidence.tsv",
            "candidate_id\tgroup_id\tcount\nCandidate-999999\tA\t7\n",
            "unknown public candidate",
        ),
        (
            "annotations",
            "candidate-annotations.json",
            '{"candidates":{"Candidate-999999":{"reference_ids":["URS1"]}}}\n',
            "unknown public candidates",
        ),
    ],
)
def test_schema3_rejects_orphan_result_ids(
    tmp_path: Path,
    kind: str,
    filename: str,
    payload: str,
    message: str,
) -> None:
    repository = _schema3_repository(tmp_path)
    changed = repository.result_dir / filename
    changed.write_text(payload, encoding="utf-8")
    _rewrite_artifact_record(tmp_path, kind, changed)
    with pytest.raises(ResultError, match=message):
        migrate_result_receipt(tmp_path, dry_run=True)


def test_moved_schema2_receipt_is_readable_and_migratable(tmp_path: Path) -> None:
    old_root = tmp_path / "old-task"
    current_root = tmp_path / "moved-task"
    current_root.mkdir()
    source = _schema3_repository(old_root, recorded_root=old_root)
    assert source.result_dir.is_dir()
    (old_root / "analysis").rename(current_root / "analysis")
    (old_root / "glycornascout-run.json").rename(current_root / "glycornascout-run.json")
    repository = ResultRepository(current_root)
    assert repository.candidates()[0]["candidate_id"] == "Candidate-000001"
    migrated = migrate_result_receipt(current_root)
    assert migrated["path_schema"] == "task-relative-v1"
    assert all(
        not Path(str(record["path"])).is_absolute() for record in migrated["artifacts"].values()
    )
    assert ResultRepository(current_root).candidates()[1]["candidate_id"] == "Candidate-000002"


def test_non_committed_receipt_is_rejected_before_result_access(tmp_path: Path) -> None:
    native = tmp_path / "analysis/result"
    native.mkdir(parents=True)
    (native / "candidates.tsv").write_text("candidate_id\n", encoding="utf-8")
    (tmp_path / "glycornascout-run.json").write_text(
        '{"schema_version": 2, "status": "staging"}\n',
        encoding="utf-8",
    )
    with pytest.raises(ResultError, match="not committed"):
        ResultRepository(tmp_path)


def test_public_results_without_receipt_are_rejected(tmp_path: Path) -> None:
    public = tmp_path / "analysis/public"
    public.mkdir(parents=True)
    (public / "candidates.tsv").write_text("candidate_id\n", encoding="utf-8")
    with pytest.raises(ResultError, match="without a committed"):
        ResultRepository(tmp_path)


def test_committed_receipt_wins_over_stale_staging_lifecycle(tmp_path: Path) -> None:
    repository = _schema3_repository(tmp_path)
    (tmp_path / ".glycornascout-run-state.json").write_text(
        json.dumps({"schema_version": 2, "status": "staging"}) + "\n",
        encoding="utf-8",
    )
    reopened = ResultRepository(tmp_path)
    assert reopened.candidates()[0]["candidate_id"] == "Candidate-000001"
    assert repository.sections()["sealed"] is True


def test_annotation_export_uses_the_candidate_receipt_namespace(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    repository.annotations_path.write_text(
        '{"candidates":{"rna-b":{"candidate_id":"rna-b"},"rna-a":{"candidate_id":"rna-a"}}}\n',
        encoding="utf-8",
    )
    output = repository.export_artifact(
        "annotations",
        tmp_path / "annotations.json",
        candidate_aliases={
            "rna-a": "Candidate-000001",
            "rna-b": "Candidate-000002",
        },
    )
    assert list(json.loads(output.read_text())["candidates"]) == [
        "Candidate-000002",
        "Candidate-000001",
    ]


def test_annotation_export_rejects_alias_collision(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    repository.annotations_path.write_text(
        '{"candidates":{"rna-b":{},"rna-a":{}}}\n',
        encoding="utf-8",
    )
    with pytest.raises(ResultError, match="map multiple records"):
        repository.export_artifact(
            "annotations",
            tmp_path / "annotations.json",
            candidate_aliases={
                "rna-a": "Candidate-000001",
                "rna-b": "Candidate-000001",
            },
        )
    assert not (tmp_path / "annotations.json").exists()


def test_native_to_public_candidate_alias_map_is_ordered(tmp_path: Path) -> None:
    from glycornascout.engine import _candidate_alias_map

    native = tmp_path / "native.tsv"
    public = tmp_path / "public.tsv"
    native.write_text(
        "candidate_id\trna_id\ngroup-a:SEQ1\tRNA-A\ngroup-b:SEQ2\tRNA-B\n",
        encoding="utf-8",
    )
    public.write_text(
        "candidate_id\trna_id\nCandidate-000001\tRNA-A\nCandidate-000002\tRNA-B\n",
        encoding="utf-8",
    )
    aliases = _candidate_alias_map(native, public)
    assert aliases["group-a:SEQ1"] == "Candidate-000001"
    assert aliases["group-b:SEQ2"] == "Candidate-000002"
    assert aliases["RNA-B"] == "Candidate-000002"


def test_find_by_public_id_and_name(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    assert repository.find(rna_id="URS2")["candidate_id"] == "Candidate-000002"
    assert repository.find(rna_name="first RNA")["candidate_id"] == "Candidate-000001"
    assert repository.find(rna_id="Candidate-000002")["rna_id"] == "URS2"


def test_site_rows_with_one_rna_identity_are_not_ambiguous(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    repository.candidates_path.write_text(
        "candidate_id\trna_id\trna_name\tdescription\n"
        "site-1\tURS1\tRNA one\tfirst\n"
        "site-2\tURS1\tRNA one\tsecond\n",
        encoding="utf-8",
    )
    repository = ResultRepository(tmp_path)
    assert repository.find(rna_id="URS1")["candidate_id"] == "Candidate-000001"


def test_site_rows_with_multiple_rna_occurrences_require_a_choice(tmp_path: Path) -> None:
    repo = _result(tmp_path)
    repo.candidates_path.write_text(
        "candidate_id\trna_id\tannotation_locus\n"
        "c1\tURS1\tchr1:10-20(+)\n"
        "c2\tURS1\tchr2:10-20(-)\n",
        encoding="utf-8",
    )
    repo = ResultRepository(tmp_path)
    with pytest.raises(ResultError, match="RNA occurrence"):
        repo.find(rna_id="URS1", scope="reference")
    assert repo.find(rna_id="URS1", interval="chr2:10-20(-)")["candidate_id"] == (
        "Candidate-000002"
    )


def test_legacy_context_uses_web_group_projection(tmp_path: Path, monkeypatch) -> None:
    repo = _result(tmp_path)
    (tmp_path / "config.yaml").write_text("web_design:\n  pipeline_id: cell24\n", encoding="utf-8")
    (repo.result_dir / "evidence.tsv").write_text(
        "candidate_id\tgroup_id\nc1\tpMN:pMN_WGA\nc2\tother:other_WGA\n", encoding="utf-8"
    )
    module = ModuleType("glycoserver.result_groups")

    class Grouping:
        def project_many(self, row):
            return [dict(row, group_id=row["group_id"].split(":")[0])]

    module.evidence_groups = lambda design: Grouping()
    monkeypatch.setitem(sys.modules, module.__name__, module)
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda runtime: nullcontext())
    repo.runtime = object()
    assert repo.fasta(rna_id="URS1", group="pMN") == ">Candidate-000001\nACGT\n"
    with pytest.raises(ResultError, match="No candidate"):
        repo.fasta(rna_id="URS2", group="pMN")


def test_fasta_uses_exact_candidate_sequence(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    assert repository.fasta(rna_id="URS1") == ">Candidate-000001\nACGT\n"


def test_candidates_use_public_ids_without_collapsing_groups_or_fragments(tmp_path: Path) -> None:
    repository = _result(tmp_path)
    repository.candidates_path.write_text(
        "candidate_id\trna_id\tgroup_id\tsequence\n"
        "x1\tgroup-a:SEQ1\tA\tACGU\n"
        "x2\tgroup-b:SEQ2\tB\tGGCA\n",
        encoding="utf-8",
    )
    repository.annotations_path.write_text(
        '{"candidates":{"group-a:SEQ1":{"reference_ids":["NR_1.1"],"rna_name":"RNA one"},'
        '"group-b:SEQ2":{"reference_ids":["NR_1.1"],"rna_name":"RNA one"}}}',
        encoding="utf-8",
    )
    repository = ResultRepository(tmp_path)
    with pytest.raises(ResultError, match="specify a group or a candidate ID"):
        repository.find(rna_id="NR_1.1")
    assert repository.find(rna_name="RNA one", group="B")["candidate_id"] == "Candidate-000002"
    assert repository.find(rna_id="Candidate-000001")["candidate_id"] == "Candidate-000001"
    assert repository.find(rna_id="NR_1.1", scope="reference")["candidate_id"] == (
        "Candidate-000001"
    )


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
    with pytest.raises(ResultError, match="task-bound reference"):
        repository.sequence(repository.find(rna_id="URS1"))


def test_web_result_sections_and_public_exports_preserve_native_files(
    tmp_path: Path, monkeypatch
) -> None:
    repo = _result(tmp_path)
    config = tmp_path / "config.yaml"
    config.write_text("web_design:\n  pipeline_id: cell24\n", encoding="utf-8")
    before = repo.candidates_path.read_bytes()
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda runtime: nullcontext())
    sections = ModuleType("glycoserver.result_sections")
    sections.payload = lambda job, root: {"design": job["design"], "alignment": None}
    sections.samples_tsv = lambda job, root: "sample_id\tspecies\nA\tmouse\n"
    projection = ModuleType("glycoserver.public_results")
    projection.public_result_table = lambda root, design, name: io.BytesIO((name + "\n").encode())
    alignment = ModuleType("glycoserver.result_alignment")
    alignment.payload = lambda root, design: None
    alignment.alignment_tsv = lambda data: "sample_id\tstage\nA\tTrim\n"
    for module in [sections, projection, alignment]:
        monkeypatch.setitem(sys.modules, module.__name__, module)
    with pytest.raises(ResultError, match="native runtime"):
        repo.sections()
    with pytest.raises(ResultError, match="native runtime"):
        repo.export_table("samples", tmp_path / "samples.tsv")
    repo.runtime = object()
    assert repo.sections()["design"]["workflow_id"] == "WGA-glycoRNA-profiling"
    assert (
        repo.export_table("evidence", tmp_path / "projection.tsv").read_bytes() == b"evidence.tsv\n"
    )
    assert repo.export_table("samples", tmp_path / "samples.tsv").read_text().endswith("A\tmouse\n")
    with pytest.raises(ResultError, match="already exists"):
        repo.export_table("candidates", repo.candidates_path)
    with pytest.raises(ResultError, match="does not provide"):
        repo.export_table("alignment", tmp_path / "alignment.tsv")
    alignment.payload = lambda root, design: {"rows": []}
    assert (
        repo.export_table("alignment", tmp_path / "alignment.tsv").read_text().endswith("A\tTrim\n")
    )
    assert repo.candidates_path.read_bytes() == before


def test_reproduction_retains_explicit_rna_type_selection(tmp_path: Path) -> None:
    candidates = tmp_path / "analysis/result/candidates.tsv"
    candidates.parent.mkdir(parents=True)
    candidates.write_text("candidate_id\n", encoding="utf-8")
    (tmp_path / "config.yaml").write_text(
        "web_design:\n  pipeline_id: cell24\n  species: mouse\n  target_rna_types: [snoRNA]\n",
        encoding="utf-8",
    )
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
    assert ResultRepository(tmp_path).reproduction()["target_rna_types"] == ["snoRNA"]


def test_cell24_reference_scope_uses_only_the_bound_parent(tmp_path: Path, monkeypatch) -> None:
    repo = _result(tmp_path)
    (tmp_path / "config.yaml").write_text("web_design:\n  pipeline_id: cell24\n", encoding="utf-8")
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda runtime: nullcontext())
    runtime = ModuleType("glycoserver.literature_results")
    runtime.sequence_for = lambda *args: pytest.fail(
        "Candidate fallback must not run for Cell24 parent"
    )
    cell24 = ModuleType("glycoserver.cell24_results")
    cell24.parent_sequence = lambda root, design, rna_id: (
        {"sequence": "AUACGUUA"} if rna_id == "URS1" else None
    )
    monkeypatch.setitem(sys.modules, runtime.__name__, runtime)
    monkeypatch.setitem(sys.modules, cell24.__name__, cell24)
    repo.runtime = object()
    assert repo.fasta(rna_id="URS1") == ">Candidate-000001\nACGT\n"
    assert repo.fasta(rna_id="URS1", scope="reference") == ">URS1\nATACGTTA\n"
    with pytest.raises(ResultError, match="No complete RNA sequence"):
        repo.fasta(rna_id="URS2", scope="reference")


def test_result_artifacts_reuse_public_projection(tmp_path: Path, monkeypatch) -> None:
    repo = _result(tmp_path)
    (tmp_path / "config.yaml").write_text("web_design:\n  pipeline_id: cell24\n", encoding="utf-8")
    original = repo.result_dir / "native-results.tar.gz"
    original.write_bytes(b"original native archive")
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda runtime: nullcontext())
    projection = ModuleType("glycoserver.public_results")
    projection.public_annotation_document = lambda data: data
    projection.public_json_document = dict
    public_archive = io.BytesIO()
    with tarfile.open(fileobj=public_archive, mode="w:gz") as archive:
        data = b'{"workflow":"cell24"}'
        member = tarfile.TarInfo("summary.json")
        member.size = len(data)
        archive.addfile(member, io.BytesIO(data))
    projection.public_native_archive = lambda path, candidates: io.BytesIO(
        public_archive.getvalue()
    )
    annotation = ModuleType("glycoserver.result_annotations")
    annotation.load_annotations = lambda path, design: {"candidates": {}}
    counts = ModuleType("glycoserver.result_distributions")
    counts.METRICS = {"cell24": ("weighted_reads", "Weighted reads by RNA category")}
    counts.load_distribution = lambda path, design: {
        "aligned_read_status": "available",
        "aligned_read_unit": "weighted_reads",
        "selected_total": 0,
        "input_signature": "private",
        "sample_support": {},
    }
    for module in (projection, annotation, counts):
        monkeypatch.setitem(sys.modules, module.__name__, module)
    repo.runtime = object()
    native = repo.export_artifact("native", tmp_path / "native.tar.gz")
    with tarfile.open(native) as archive:
        assert json.load(archive.extractfile("summary.json")) == {
            "workflow": "WGA-glycoRNA-profiling"
        }
    assert original.read_bytes() == b"original native archive"
    annotations = repo.export_artifact("annotations", tmp_path / "annotations.json")
    assert json.loads(annotations.read_text()) == {
        "candidates": {
            "Candidate-000001": {
                "candidate_id": "Candidate-000001",
                "rna_id": "Candidate-000001",
                "reference_ids": ["URS1"],
            }
        }
    }
    data = repo.distribution()
    assert data["selected_total"] == 0 and "input_signature" not in data

    def no_counts(path, design):
        raise ValueError("missing count table")

    counts.load_distribution = no_counts
    missing = repo.export_artifact("distribution", tmp_path / "distribution.json")
    data = json.loads(missing.read_text())
    assert data["aligned_read_status"] == "unavailable" and "selected_total" not in data


def test_export_table_bad_utf8_or_missing_source_leaves_no_output(
    tmp_path: Path,
    monkeypatch,
) -> None:
    repo = _result(tmp_path)
    (tmp_path / "config.yaml").write_text(
        "web_design:\n  pipeline_id: cell24\n",
        encoding="utf-8",
    )
    repo.runtime = object()
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda runtime: nullcontext())
    projection = ModuleType("glycoserver.public_results")
    monkeypatch.setitem(sys.modules, projection.__name__, projection)

    output = tmp_path / "missing-parent" / "candidates.tsv"
    projection.public_result_table = lambda *args: io.BytesIO(b"\xff\xfe\x00invalid")
    with pytest.raises(ResultError, match="Could not export") as captured:
        repo.export_table("candidates", output)
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()

    def missing_source(*args):
        raise FileNotFoundError("native candidates table is missing")

    projection.public_result_table = missing_source
    with pytest.raises(ResultError, match="Could not export") as captured:
        repo.export_table("candidates", output)
    assert "FileNotFoundError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


def test_artifact_bad_utf8_leaves_no_output(tmp_path: Path) -> None:
    repo = _result(tmp_path)
    (tmp_path / "config.yaml").write_text(
        "web_design:\n  pipeline_id: cell24\n",
        encoding="utf-8",
    )
    repo.annotations_path.write_bytes(b"\xff\xfe\x00invalid")
    output = tmp_path / "missing-parent" / "annotations.json"
    with pytest.raises(ResultError, match="Could not read candidate annotations") as captured:
        repo.export_artifact("annotations", output)
    assert "UnicodeDecodeError" not in str(captured.value)
    assert not output.exists()
    assert not output.parent.exists()


def test_candidate_bad_utf8_is_translated_without_private_exception_name(tmp_path: Path) -> None:
    repo = _result(tmp_path)
    repo.candidates_path.write_bytes(b"\xff\xfe\x00invalid")
    with pytest.raises(ResultError, match="Could not read candidates") as captured:
        repo.candidates()
    assert "UnicodeDecodeError" not in str(captured.value)
