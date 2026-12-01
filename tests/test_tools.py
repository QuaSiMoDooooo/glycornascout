from pathlib import Path

from glycornascout.tools import _ensure_ame_header, _read_text_or_path


def test_read_text_or_path(tmp_path: Path) -> None:
    path = tmp_path / "query.fa"
    path.write_text(">q\nACGT\n", encoding="utf-8")
    assert _read_text_or_path(path).startswith(">q")
    assert _read_text_or_path(">q\nACGT\n").startswith(">q")


def test_ame_text_output_gets_the_documented_header(tmp_path: Path) -> None:
    path = tmp_path / "ame.tsv"
    row = "\t".join(
        [
            "1",
            "motifs.meme",
            "M00001_2_00",
            "",
            "ACGUG",
            "1e-5",
            "2e-4",
            "3e-3",
            "10",
            "20",
            "20",
            "30",
            "1",
            "5",
            "25",
            "2",
            "6.67",
        ]
    )
    path.write_text(row + "\n", encoding="utf-8")
    _ensure_ame_header(path)
    text = path.read_text(encoding="utf-8")
    assert text.startswith("rank\tmotif_DB\tmotif_ID\tmotif_alt_ID\tconsensus")
    assert text.count("motif_ID") == 1

    _ensure_ame_header(path)
    assert text == path.read_text(encoding="utf-8")
