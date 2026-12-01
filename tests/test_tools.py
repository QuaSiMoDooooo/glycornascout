from pathlib import Path

from glycornascout.tools import _read_text_or_path


def test_read_text_or_path(tmp_path: Path) -> None:
    path = tmp_path / "query.fa"
    path.write_text(">q\nACGT\n", encoding="utf-8")
    assert _read_text_or_path(path).startswith(">q")
    assert _read_text_or_path(">q\nACGT\n").startswith(">q")
