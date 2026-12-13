import csv
import io
import json
import tarfile
from pathlib import Path

import pytest
import yaml

from glycornascout.site_evidence import (
    _padded_window,
    _selected_fasta,
    _stable_sample,
    prepare_site_motif_inputs,
)


def _row(
    index: int,
    enriched: bool,
    *,
    branch: str = "repeat",
    reference_position: str = "100",
) -> dict[str, str]:
    return {
        "site_id": f"SITE_{index:09d}",
        "cohort": "H9",
        "branch": branch,
        "reference_id": "Repeat_regions",
        "reference_position": reference_position,
        "strand": "+" if index % 2 else "-",
        "reads_input": "10",
        "RPM_input": "1.0",
        "reads_enriched": "20" if enriched else "1",
        "RPM_enriched": "4.0" if enriched else "0.2",
        "log2FC": "2.0" if enriched else "-2.0",
        "site_enriched": "True" if enriched else "False",
    }


def _task(
    tmp_path: Path,
    *,
    grouped: bool = False,
    branch: str = "repeat",
    reference_position: str = "100",
    assembly: str | None = None,
) -> Path:
    task = tmp_path / "task"
    task.mkdir()
    design = {
        "pipeline_id": "cell21",
        "species": "human",
        "reference_source": "literature",
    }
    if assembly is not None:
        design["assembly"] = assembly
    (task / "config.yaml").write_text(
        yaml.safe_dump({"web_design": design}),
        encoding="utf-8",
    )
    result = task / "analysis/result"
    result.mkdir(parents=True)
    with tarfile.open(result / "native-results.tar.gz", "w:gz") as archive:
        for group in ["H9", "Other group"] if grouped else ["H9"]:
            rows = [
                dict(
                    _row(
                        index,
                        index < 10,
                        branch=branch,
                        reference_position=reference_position,
                    ),
                    cohort=group,
                )
                for index in range(20)
            ]
            payload = io.StringIO()
            writer = csv.DictWriter(payload, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
            data = payload.getvalue().encode()
            prefix = (
                f"cohort/groups/group-{group.lower().replace(' ', '-')}" if grouped else "cohort"
            )
            member = tarfile.TarInfo(f"{prefix}/human/all-rtstop-sites.tsv")
            member.size = len(data)
            archive.addfile(member, io.BytesIO(data))
    return task


class NullContext:
    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def test_padded_window_handles_boundaries_and_reverse_strand() -> None:
    sequence = "ACGTACGT"
    assert _padded_window(sequence, position_1=1, flank=2, strand="+") == "NNACG"
    assert _padded_window(sequence, position_1=1, flank=2, strand="-") == "CGTNN"


def test_stable_sample_is_reproducible_and_sorted() -> None:
    rows = [_row(index, True) for index in range(10)]
    first = _stable_sample(rows, 5, "cohort:positive")
    second = _stable_sample(list(reversed(rows)), 5, "cohort:positive")
    assert first == second
    assert [row["site_id"] for row in first] == sorted(row["site_id"] for row in first)


def test_selected_fasta_requires_unique_requested_records(tmp_path: Path) -> None:
    path = tmp_path / "records.fa"
    path.write_text(
        ">wanted description\nACGT\n>wanted duplicate\nACGT\n>other\nTTTT\n",
        encoding="utf-8",
    )
    assert _selected_fasta(path, {"wanted"}) == {"wanted": "ACGT"}
    path.write_text(">wanted\nACGT\n>wanted\nTGCA\n", encoding="utf-8")
    with pytest.raises(Exception, match="conflicting duplicate"):
        _selected_fasta(path, {"wanted"})


@pytest.mark.parametrize("grouped", [False, True])
def test_prepare_site_motif_inputs_from_native_archive(
    tmp_path: Path, monkeypatch, grouped
) -> None:
    task = _task(tmp_path, grouped=grouped)
    reference = tmp_path / "repeat.fa"
    reference.write_text(">Repeat_regions\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    monkeypatch.setattr(
        "glycornascout.site_evidence._source_paths",
        lambda task, config, design, needed_roles: {"repeat_fasta": reference},
    )
    monkeypatch.setattr(
        "glycornascout.site_evidence.activated_runtime",
        lambda runtime: NullContext(),
    )

    prepared = prepare_site_motif_inputs(
        task,
        runtime=object(),
        output_dir=tmp_path / "motif",
        cohort="H9",
        flank=25,
    )
    assert prepared.positive_sites == 10
    assert prepared.control_sites == 10
    assert prepared.cohort == "H9"
    fasta = prepared.sequences.read_text(encoding="utf-8")
    assert fasta.count(">") == 20
    with prepared.sites.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert {row["label"] for row in rows} == {"positive", "control"}
    assert {row["position"] for row in rows} == {"26"}
    summary = json.loads(prepared.summary.read_text(encoding="utf-8"))
    assert summary["coordinate_system"]["genomic_interval"] == "0-based half-open"


def test_prepare_site_motif_inputs_adds_genome_assembly_and_interval(
    tmp_path: Path, monkeypatch
) -> None:
    task = _task(tmp_path, branch="genome", assembly="GRCh38.p14")
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    monkeypatch.setattr(
        "glycornascout.site_evidence._source_paths",
        lambda task, config, design, needed_roles: {"genome": genome},
    )
    monkeypatch.setattr(
        "glycornascout.site_evidence._genome_windows",
        lambda rows, genome, flank, runtime, cache: {
            row["site_id"]: "ACGT" * 12 + "A" for row in rows
        },
    )
    monkeypatch.setattr(
        "glycornascout.site_evidence.activated_runtime",
        lambda runtime: NullContext(),
    )

    prepared = prepare_site_motif_inputs(
        task,
        runtime=object(),
        output_dir=tmp_path / "motif-genome",
        cohort="H9",
        flank=25,
    )
    with prepared.sites.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == 20
    assert {row["assembly"] for row in rows} == {"GRCh38.p14"}
    assert {row["chrom"] for row in rows} == {"Repeat_regions"}
    assert {(row["start0"], row["end0"]) for row in rows} == {("99", "100")}


def test_prepare_site_motif_inputs_rejects_genome_without_assembly(
    tmp_path: Path, monkeypatch
) -> None:
    task = _task(tmp_path, branch="genome")
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    monkeypatch.setattr(
        "glycornascout.site_evidence._source_paths",
        lambda task, config, design, needed_roles: {"genome": genome},
    )
    monkeypatch.setattr(
        "glycornascout.site_evidence.activated_runtime",
        lambda runtime: NullContext(),
    )
    output = tmp_path / "motif-missing-assembly"

    with pytest.raises(Exception, match="assembly label"):
        prepare_site_motif_inputs(
            task,
            runtime=object(),
            output_dir=output,
            cohort="H9",
            flank=25,
        )
    assert not output.exists()


def test_prepare_site_motif_inputs_rejects_nonpositive_genome_position(
    tmp_path: Path, monkeypatch
) -> None:
    task = _task(
        tmp_path,
        branch="genome",
        reference_position="0",
        assembly="GRCh38.p14",
    )
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    monkeypatch.setattr(
        "glycornascout.site_evidence._source_paths",
        lambda task, config, design, needed_roles: {"genome": genome},
    )
    monkeypatch.setattr(
        "glycornascout.site_evidence.activated_runtime",
        lambda runtime: NullContext(),
    )
    output = tmp_path / "motif-bad-coordinate"

    with pytest.raises(Exception, match="positive 1-based reference position"):
        prepare_site_motif_inputs(
            task,
            runtime=object(),
            output_dir=output,
            cohort="H9",
            flank=25,
        )
    assert not output.exists()
