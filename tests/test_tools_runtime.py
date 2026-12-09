import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from glycornascout.errors import ToolError
from glycornascout.tools import (
    BlastOptions,
    BlastTool,
    MotifTool,
    SecondaryStructureTool,
)


def _runtime(tmp_path: Path, *, binary: Path | None = None) -> SimpleNamespace:
    return SimpleNamespace(
        binary=lambda name: binary,
        runtime_directory=tmp_path / "runtime",
        python_executable=Path("/usr/bin/python"),
    )


def _module(monkeypatch, name: str, **attributes) -> None:
    parent = ModuleType("glycoserver")
    parent.__path__ = []
    monkeypatch.setitem(sys.modules, "glycoserver", parent)
    module = ModuleType(name)
    for key, value in attributes.items():
        setattr(module, key, value)
    monkeypatch.setitem(sys.modules, name, module)
    monkeypatch.setattr("glycornascout.tools.activated_runtime", lambda runtime: _NullContext())


class _NullContext:
    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def test_blast_requires_binary(tmp_path: Path) -> None:
    with pytest.raises(ToolError, match="blastn"):
        BlastTool(_runtime(tmp_path)).run(
            query=">q\nACGT\n",
            target=">t\nACGT\n",
            output_dir=tmp_path / "out",
        )


def test_blast_and_secondary_delegate(tmp_path: Path, monkeypatch) -> None:
    binary = tmp_path / "blastn"
    binary.write_text("", encoding="utf-8")
    _module(monkeypatch, "glycoserver.blast_analysis", run_analysis=lambda *args: {"kind": "blast"})
    assert BlastTool(_runtime(tmp_path, binary=binary)).run(
        query=">q\nACGT\n",
        target=">t\nACGT\n",
        output_dir=tmp_path / "blast",
        options=BlastOptions(),
    ) == {"kind": "blast"}

    _module(
        monkeypatch,
        "glycoserver.secondary_analysis",
        run_analysis=lambda directory, callback: {"kind": "secondary"},
    )
    assert SecondaryStructureTool(_runtime(tmp_path)).run(
        query=">q\nACGTACGT\n",
        target=">t\nACGTACGT\n",
        output_dir=tmp_path / "secondary",
    ) == {"kind": "secondary"}


def test_motif_delegates_and_validates_route(tmp_path: Path, monkeypatch) -> None:
    sequences = tmp_path / "sequences.fa"
    sites = tmp_path / "sites.tsv"
    sequences.write_text(">s1\nACGTACGT\n", encoding="utf-8")
    sites.write_text("site\tstart\tend\tlabel\ns1\t0\t8\tpositive\n", encoding="utf-8")
    resource = tmp_path / "runtime/motif-resources"
    resource.mkdir(parents=True)
    _module(
        monkeypatch,
        "glycoserver.motif_analysis",
        run_analysis=lambda directory, resource, callback: {"kind": "motif"},
    )
    assert MotifTool(_runtime(tmp_path)).run(
        workflow="GlycoRNA RT-stop mapping",
        species="human",
        sequences=sequences,
        sites=sites,
        output_dir=tmp_path / "motif",
        methods=("ame",),
        resource_directory=resource,
    ) == {"kind": "motif"}
    with pytest.raises(ToolError, match="GlycoRNA RT-stop mapping"):
        MotifTool(_runtime(tmp_path)).run(
            workflow="WGA glycoRNA profiling",
            species="mouse",
            sequences=sequences,
            sites=sites,
            output_dir=tmp_path / "bad",
        )
