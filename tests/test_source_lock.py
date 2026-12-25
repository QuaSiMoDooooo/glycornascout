"""Validate the immutable Auto Build source lock shipped with the wheel."""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import pytest

from glycornascout.runtime import activated_runtime, discover_runtime

SOURCE_LOCK_SHA256 = "afc769e4dddd686c4cfe54cf55cc9fa0412738dbaa4d3031c02e310fc83659b8"


def _source_contract():  # type: ignore[no-untyped-def]
    with activated_runtime(discover_runtime()):
        from glycoserver.source_compiler import source_contract

    return source_contract


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_source_lock_covers_every_static_source() -> None:
    contract = _source_contract()
    lock = contract.source_lock()
    sources = lock["sources"]

    assert lock["schema_version"] == 2
    assert lock["source_snapshot"] == "unified-2026-11-07-v1"
    assert lock["policy"] == {
        "dynamic_rpal": "immutable-pages+canonical-page-sha256",
        "missing_digest": "fail-closed",
        "static_sources": "sha256-fixed",
    }
    assert len(sources) == 4_346
    assert len(lock["rfam"]["families"]) == 4_227
    assert lock["rfam"]["release"] == "15.1"
    for identifier, record in sources.items():
        assert len(record["sha256"]) == 64, identifier
        path = Path(record["path"])
        assert not path.is_absolute(), identifier
        assert ".." not in path.parts, identifier


def test_source_lock_configuration_hashes_match_packaged_configuration() -> None:
    contract = _source_contract()
    configuration = contract.source_lock()["configuration"]
    assert set(configuration) == {
        "sources.json",
        "rfam-sources.json",
        "ncbi-gene-sources.json",
        "cell24-precursor-sources.json",
        "species.json",
        "cell21-reference-policy.json",
        "cell21-human-reference-policy.json",
        "cell21-repeat-filter-policy.json",
        "method-reference-sources.json",
        "cell21-human-reference/annotation-admission.tsv",
        "cell21-human-reference/repeat-segments.tsv",
        "cell21-human-reference/trna-sequences.tsv",
        "cell21-human-reference/reference-policy.json",
        "cell21-human-reference/complete.json",
    }
    for name, checksum in configuration.items():
        assert _sha256(contract.ROOT / "config" / name) == checksum


def test_source_lock_contains_complete_reusable_rpal_snapshots() -> None:
    contract = _source_contract()
    snapshots = contract.source_lock()["dynamic_sources"]["rnacentral-metadata-pages"]
    assert set(snapshots) == {
        "arabidopsis",
        "fruit-fly",
        "human",
        "mouse",
        "rat",
        "yeast",
        "zebrafish",
    }
    expected_pages = {
        "human": (80, 79_663),
        "mouse": (30, 29_311),
        "rat": (32, 31_396),
        "zebrafish": (19, 18_078),
        "fruit-fly": (6, 5_897),
        "yeast": (8, 7_358),
        "arabidopsis": (100, 99_910),
    }
    assert sum(item["page_count"] for item in snapshots.values()) == 275
    for species, (page_count, records) in expected_pages.items():
        snapshot = snapshots[species]
        assert snapshot["page_count"] == page_count
        assert len(snapshot["pages"]) == page_count
        assert snapshot["records"] == records
        assert snapshot["snapshot"] == "ebi-2026-11-07-v1"
        assert snapshot["revision"] == "ebi-2026-11-07-v1"
        assert "TAXONOMY:" in snapshot["query"]
        assert "fields=" in snapshot["pages"][0]["url"]
        assert all(len(page["canonical_sha256"]) == 64 for page in snapshot["pages"])
        archive = snapshot["archive"]
        assert archive["schema_version"] == 1
        assert archive["url"].endswith(f"/{species}.json.gz")
        assert len(archive["sha256"]) == 64
        assert archive["bytes"] > 0


def test_rpal_snapshot_archives_match_fixed_pages_root_urls() -> None:
    contract = _source_contract()
    snapshots = contract.source_lock()["dynamic_sources"]["rnacentral-metadata-pages"]
    root = Path(__file__).resolve().parents[1]
    asset_relative = Path("docs/assets/reference-snapshots/rpal/ebi-2026-11-07-v1")
    public_root = (
        "https://quasimodooooo.github.io/glycornascout/"
        "assets/reference-snapshots/rpal/ebi-2026-11-07-v1"
    )

    for species, snapshot in snapshots.items():
        archive = snapshot["archive"]
        filename = f"{species}.json.gz"
        assert archive["url"] == f"{public_root}/{filename}"
        local_archive = root / asset_relative / filename
        assert local_archive.is_file(), local_archive
        assert local_archive.stat().st_size == archive["bytes"]
        assert _sha256(local_archive) == archive["sha256"]

    docs_text = (root / ".github/workflows/docs.yml").read_text(encoding="utf-8")
    publish_text = (root / ".github/workflows/publish.yml").read_text(encoding="utf-8")
    assert "scripts/prepare-pages-transaction.py" in docs_text
    assert "--mode dev" in docs_text
    assert "--mode stable" in docs_text
    assert "scripts/dispatch-pages-release.py" in publish_text
    assert "--workflow docs.yml" in publish_text
    for text in (docs_text, publish_text):
        assert "scripts/publish-pages-root-assets.py" not in text
        assert "scripts/publish-release-pages-assets.py" not in text


def test_source_lock_rejects_malformed_static_digest() -> None:
    contract = _source_contract()
    payload = copy.deepcopy(contract.source_lock())
    first = next(iter(payload["sources"].values()))
    first["sha256"] = "0" * 64
    contract._validate_source_lock(payload)

    payload["sources"][next(iter(payload["sources"]))]["sha256"] = "invalid"
    with pytest.raises(ValueError, match="valid checksum"):
        contract._validate_source_lock(payload)


def test_source_lock_rejects_changed_configuration_or_snapshot_identity() -> None:
    contract = _source_contract()
    payload = copy.deepcopy(contract.source_lock())
    payload["configuration"]["sources.json"] = "invalid"
    with pytest.raises(ValueError, match="configuration checksum"):
        contract._validate_source_lock(payload)

    payload = copy.deepcopy(contract.source_lock())
    payload["dynamic_sources"]["rnacentral-metadata-pages"]["human"]["pages"][0][
        "canonical_sha256"
    ] = "invalid"
    with pytest.raises(ValueError, match="invalid page checksum"):
        contract._validate_source_lock(payload)


def test_public_source_requirement_uses_the_pinned_rpal_page_url() -> None:
    contract = _source_contract()
    row = next(
        item
        for item in contract.requirements("rpal", "human")
        if item["source_id"] == "rnacentral-metadata-pages"
    )
    snapshot = contract.source_lock()["dynamic_sources"]["rnacentral-metadata-pages"]["human"]
    assert row["source_url"] == snapshot["pages"][0]["url"]
    assert row["checksum_status"] == "snapshot"
    assert row["sha256_by_index"] == [page["canonical_sha256"] for page in snapshot["pages"]]
    assert row["expected_records"] == 79_663
    assert row["archive_schema_version"] == 1
    assert row["archive_url"] == snapshot["archive"]["url"]
    assert row["archive_sha256"] == snapshot["archive"]["sha256"]
    assert row["archive_bytes"] == snapshot["archive"]["bytes"]


def test_source_lock_is_valid_json_with_the_expected_release_metadata() -> None:
    contract = _source_contract()
    path = contract.LOCK
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert path.is_file()
    assert path.name == "source-lock.json"
    assert _sha256(path) == SOURCE_LOCK_SHA256
    assert payload["verification_date"]
    assert payload["rfam"]["index_sha256"]


def test_source_lock_pins_human_cell21_method_contract_and_resources() -> None:
    contract = _source_contract()
    lock = contract.source_lock()
    resources = lock["method_resources"]
    assert set(resources) == {"cell21-human-reference"}
    record = resources["cell21-human-reference"]
    assert record["reference_revision"] == "paperlike-unified-sources-v3"
    assert record["reference_schema"] == "cell21-paperlike-repeat-trna-v1"
    assert len(record["accepted_reference_manifest_sha256"]) == 64
    assert set(record["files"]) == {
        "annotation-admission.tsv",
        "repeat-segments.tsv",
        "trna-sequences.tsv",
        "reference-policy.json",
        "complete.json",
    }
    sources = lock["method_sources"]
    assert set(sources) == {
        "cell21-human-filter-DV",
        "cell21-human-filter-ZV",
        "cell21-human-filter-HCV_JFH1",
        "dfam-human-consensus",
    }
    shipped = (
        Path(__file__).resolve().parents[1]
        / "src/glycornascout/resources/native-runtime/web/runtime/method-reference-sources"
    )
    for identifier, item in sources.items():
        assert len(item["sha256"]) == 64
        if identifier == "dfam-human-consensus":
            continue
        path = shipped / item["path"]
        assert path.is_file(), path
        assert _sha256(path) == item["sha256"]
