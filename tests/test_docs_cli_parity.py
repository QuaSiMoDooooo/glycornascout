"""Check executable documentation against the live CLI and configuration models."""

import json
import re
import shlex
import sys
import zipfile
from contextlib import nullcontext
from pathlib import Path
from types import ModuleType

import pytest
import yaml
from typer.main import get_command
from typer.testing import CliRunner

from glycornascout import cli as cli_module
from glycornascout.autobuild import AutoBuildManager, resolve_species
from glycornascout.catalog import get_workflow
from glycornascout.cli import _check_tool_options, _motif_methods, app
from glycornascout.config import AnalysisConfig, ReferenceConfig
from glycornascout.result_contract import COMPATIBILITY_MARKER

ROOT = Path(__file__).resolve().parents[1]
PAGES = sorted([*ROOT.glob("README*.md"), *(ROOT / "docs").rglob("*.md")])
FENCE = re.compile(r"^\s*```(\w*)[^\n]*\n(.*?)^\s*```[^\S\n]*$", re.M | re.S)
PRIVATE_DOC_KEYS = re.compile(
    r"(?<![A-Za-z0-9_-])(?:cell21|cell24|merr|spcgrna|tnorna|scoops|rpal)"
    r"(?![A-Za-z0-9_-])"
)
PRIVATE_WORKFLOW_KEY = re.compile(
    r"(?i:\b(?:workflow|template|pipeline(?:_id)?|engine[_ -]?key)"
    r"(?:\s+(?:id|key))?\s*(?:is|[:=])\s*`?)"
    r"(cell21|cell24|surface|merr|spcgrna|ont|rpal|tnorna|scoops|amour|ev|vegf)\b"
)
LEGACY_DOC_PAGE = re.compile(
    r"(?:^|/)(?:cell21|cell24|surface|merr|spcgrna|ont|rpal|tnorna|scoops|ev|vegf)"
    r"(?:\.zh)?\.md$",
    re.IGNORECASE,
)
DOCUMENTED_AUTO_BUILD_OUTPUT = "/path/to/generated-reference"
DOCUMENTED_AUTO_BUILD_SPEC = "/path/to/reference-sources.yml"


def _materialize_reference(reference: dict[str, object], tmp_path: Path) -> dict[str, object]:
    """Give a documented path contract a real temporary target without touching docs."""
    selected = dict(reference)
    auto_build = selected.get("auto_build")
    if isinstance(auto_build, dict):
        auto_build = dict(auto_build)
        if auto_build.get("spec_file") == DOCUMENTED_AUTO_BUILD_SPEC:
            spec = tmp_path / "reference-sources.yml"
            spec.write_text("sources: []\n", encoding="utf-8")
            auto_build["spec_file"] = str(spec)
        selected["auto_build"] = auto_build
    if selected.get("mode") != "custom":
        return selected

    for field in ("bundle", "zip"):
        value = selected.get(field)
        if not isinstance(value, str) or not value:
            continue
        path = Path(value)
        if not path.is_file():
            path = tmp_path / "documented-reference.zip"
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("web-reference.json", "{}\n")
                archive.writestr("reference.fa", ">reference\nACGT\n")
        selected[field] = str(path)
        return selected

    value = selected.get("root")
    if isinstance(value, str) and value:
        path = Path(value)
        if not path.is_dir():
            path = tmp_path / "documented-ready-reference"
            path.mkdir()
            (path / "web-reference.json").write_text("{}\n", encoding="utf-8")
            (path / "reference.fa").write_text(">reference\nACGT\n", encoding="utf-8")
        selected["root"] = str(path)
    return selected


def commands(page: Path) -> list[list[str]]:
    commands = []
    for block in FENCE.finditer(page.read_text(encoding="utf-8")):
        for line in block[2].replace("\\\n", " ").splitlines():
            if re.match(r"\s*(?:\$\s+)?glycornascout(?:\s|$)", line):
                commands.append(shlex.split(line.strip().removeprefix("$ "), comments=True)[1:])
    return commands


CLI_EXAMPLES = [(page, args) for page in PAGES for args in commands(page)]


@pytest.mark.parametrize(
    ("page", "args"),
    CLI_EXAMPLES,
    ids=[f"{page.relative_to(ROOT)}:{' '.join(args)}" for page, args in CLI_EXAMPLES],
)
def test_documented_command_parses(page, args, tmp_path):
    cli = get_command(app)
    if args == ["--help"]:
        assert CliRunner().invoke(app, args).exit_code == 0
        return
    assert args and args[0] in cli.commands, page
    command = cli.commands[args[0]]
    # Materialize only the documented file/directory prerequisites in isolation.
    inputs = {
        "--config",
        "--spec",
        "--result",
        "--site-result",
        "--query",
        "--target",
        "--sites",
        "--sequences",
        "--positive-fasta",
        "--control-fasta",
        "--motif-annotations",
        "--source-dir",
    }
    argv = args[1:]
    pending = None
    for index, token in enumerate(argv):
        flag, sep, value = token.partition("=")
        if pending and not token.startswith("--"):
            flag, value = pending, token
        if flag in inputs and value:
            path = tmp_path / f"input-{index}"
            if flag in {"--result", "--site-result"}:
                path.mkdir()
            else:
                path.touch()
            argv[index] = f"{flag}={path}" if sep else str(path)
        pending = flag if flag in inputs and not value else None
    with command.make_context(args[0], argv) as ctx:
        values = ctx.params
        if workflow := values.get("workflow"):
            assert get_workflow(workflow).public_id
        if args[0] == "tool":
            assert sum(values[name] for name in ("blast", "secondary_structure", "motif")) == 1
            _check_tool_options(ctx)
            if values["motif"]:
                _motif_methods(values["motif_methods"])
            if values["secondary_structure"] and values["result_dir"]:
                assert "--sequence-scope" in args
                if page.name in {"tools.md", "tools.zh.md"}:
                    assert values["sequence_scope"] == "reference"
        if args[0] == "identify" and values["motif"]:
            assert values["mode"] == "site"
            _motif_methods(values["motif_methods"])


CONFIG_EXAMPLES = [
    (page, text.count("\n", 0, block.start()) + 1, block[2])
    for page in PAGES
    for text in [page.read_text(encoding="utf-8")]
    for block in FENCE.finditer(text)
    if block[1] in {"yaml", "yml", "json"}
]
CONFIG_EXAMPLES.extend(
    (path, 1, path.read_text(encoding="utf-8"))
    for path in sorted((ROOT / "examples").glob("*.yml"))
)


@pytest.mark.parametrize(
    ("page", "line", "text"),
    CONFIG_EXAMPLES,
    ids=[f"{page.relative_to(ROOT)}:{line}" for page, line, _ in CONFIG_EXAMPLES],
)
def test_documented_configuration_parses(page, line, text, tmp_path):
    payload = yaml.safe_load(text)
    assert isinstance(payload, dict), (page, line)
    if "sources" in payload:
        path = tmp_path / "sources.yml"
        path.write_text(text, encoding="utf-8")
        manager = AutoBuildManager.__new__(AutoBuildManager)
        workflow = get_workflow(payload["workflow"])
        species = resolve_species(payload["species"])
        plan = manager._explicit_plan(workflow.public_id, species, tmp_path, path)
        assert plan.workflow == workflow.public_id
        assert plan.sources
    elif set(payload) == {"reference"}:
        reference = _materialize_reference(dict(payload["reference"]), tmp_path)
        auto_build = reference.get("auto_build")
        if isinstance(auto_build, dict):
            auto_build = dict(auto_build)
            if auto_build.get("output_dir") == DOCUMENTED_AUTO_BUILD_OUTPUT:
                auto_build["output_dir"] = tmp_path / "generated-reference"
            if auto_build.get("spec_file") == DOCUMENTED_AUTO_BUILD_SPEC:
                spec = tmp_path / "reference-sources.yml"
                spec.write_text("sources: []\n", encoding="utf-8")
                auto_build["spec_file"] = spec
            reference["auto_build"] = auto_build
        ReferenceConfig.model_validate(reference)
    elif set(payload) == {"execute"}:
        assert type(payload["execute"]) is bool
        sample = yaml.safe_load((ROOT / "examples/rna-analysis.yml").read_text(encoding="utf-8"))
        sample["reference"] = _materialize_reference(dict(sample["reference"]), tmp_path)
        assert AnalysisConfig.model_validate(dict(sample, **payload)).execute == payload["execute"]
    else:
        if isinstance(payload.get("reference"), dict):
            payload["reference"] = _materialize_reference(dict(payload["reference"]), tmp_path)
        AnalysisConfig.model_validate(payload)


@pytest.mark.parametrize("name", ["cli", "identify", "tools", "tutorials/tools", "quickstart"])
def test_bilingual_core_commands_are_identical(name):
    assert commands(ROOT / "docs" / f"{name}.md") == commands(ROOT / "docs" / f"{name}.zh.md")


def test_documentation_inventory_includes_both_structure_examples():
    sources = {page.name for page, args in CLI_EXAMPLES if "--secondary-structure" in args}
    assert {"tools.md", "tools.zh.md"} <= sources
    assert len(CLI_EXAMPLES) >= 40


def test_public_documentation_uses_no_private_workflow_keys():
    for page in PAGES:
        relative = page.relative_to(ROOT).as_posix()
        text = page.read_text(encoding="utf-8")
        assert LEGACY_DOC_PAGE.search(relative) is None, page
        assert PRIVATE_DOC_KEYS.search(text) is None, page
        assert PRIVATE_WORKFLOW_KEY.search(text) is None, page


@pytest.mark.parametrize("language", ["", ".zh"])
def test_tool_tutorial_full_length_structure_example_is_explicit(language):
    page = ROOT / "docs/tutorials" / f"tools{language}.md"
    examples = [args for candidate, args in CLI_EXAMPLES if candidate == page]
    full_length = [args for args in examples if "--secondary-structure" in args]
    assert full_length
    assert all(
        "--sequence-scope" in args and args[args.index("--sequence-scope") + 1] == "reference"
        for args in full_length
    )


@pytest.mark.parametrize("language", ["", ".zh"])
def test_tool_tutorial_rna_motif_example_is_explicit(language):
    page = ROOT / "docs/tutorials" / f"tools{language}.md"
    examples = [args for candidate, args in CLI_EXAMPLES if candidate == page]
    rna_motif = [args for args in examples if "--motif-mode" in args]
    assert rna_motif
    assert all(
        args[args.index("--motif-mode") + 1] == "rna"
        and "--positive-fasta" in args
        and "--control-fasta" in args
        for args in rna_motif
    )


def test_tool_tutorials_lock_same_directory_dry_run_reuse_contract():
    requirements = {
        "tools.md": (
            "reuse the same `--out`",
            "`execute` is the only field",
                "stops before execution",
            "`planned` task can become executable",
            "`bound` task",
            "`--rerun-incomplete`",
            "rejects `--dry-run`",
        ),
        "tools.zh.md": (
            "复用相同的 `--out`",
            "仅当 `execute` 发生变化",
                "在执行前停止",
            "`planned` 任务可在同一目录升级",
            "`bound` 任务",
            "`--rerun-incomplete`",
            "会拒绝 `--dry-run`",
        ),
    }
    for name, markers in requirements.items():
        text = (ROOT / "docs/tutorials" / name).read_text(encoding="utf-8")
        compact = re.sub(r"\s+", "", text)
        assert all(re.sub(r"\s+", "", marker) in compact for marker in markers), name


def test_output_layout_documents_plan_upgrade_and_commit_receipt():
    requirements = {
        "output-layout.md": (
            "`planned` directory can be upgraded",
            "`execute` is the only changed field",
            "`bound` directory can resume",
            "`glycornascout-run.json` marks the result as complete",
        ),
        "output-layout.zh.md": (
            "`planned` 目录",
            "仅 `execute` 改变",
            "`bound` 目录可按相同合同恢复",
            "`glycornascout-run.json` 表示结果完整",
        ),
    }
    for name, markers in requirements.items():
        text = (ROOT / "docs" / name).read_text(encoding="utf-8")
        compact = re.sub(r"\s+", "", text)
        assert all(re.sub(r"\s+", "", marker) in compact for marker in markers), name
        assert "Choose a new `output_dir` before replaying" not in text
        assert "再次执行前须选择新的 `output_dir`" not in text


@pytest.mark.parametrize("scope,sequence", [(None, "ACGT"), ("reference", "TTACGTAA")])
def test_structure_cli_selects_expected_sequence(scope, sequence, tmp_path, monkeypatch):
    result = tmp_path / "analysis/result"
    result.mkdir(parents=True)
    (result / "candidates.tsv").write_text("rna_id\tsequence\nURS1\tACGT\n", encoding="utf-8")
    (result / "candidate-annotations.json").write_text(
        '{"candidates":{"URS1":{"reference_ids":["URS1"]}}}', encoding="utf-8"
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
    (tmp_path / "config.yaml").write_text("web_design:\n  pipeline_id: cell24\n", encoding="utf-8")
    query = tmp_path / "query.fa"
    query.write_text(">query\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(cli_module, "_runtime", lambda _: object())
    monkeypatch.setattr("glycornascout.results.activated_runtime", lambda _: nullcontext())
    literature = ModuleType("glycoserver.literature_results")
    literature.sequence_for = lambda *_: pytest.fail("Expected the representative RNA")
    parent = ModuleType("glycoserver.cell24_results")
    parent.parent_sequence = lambda *_: {"sequence": "TTACGTAA"}
    for module in (literature, parent):
        monkeypatch.setitem(sys.modules, module.__name__, module)

    def structure(_self, *, query, target, output_dir):
        header = "Candidate-000001" if scope is None else "URS1"
        assert target.read_text(encoding="utf-8") == f">{header}\n{sequence}\n"
        return {"selected_length": len(sequence)}

    monkeypatch.setattr("glycornascout.tools.SecondaryStructureTool.run", structure)
    argv = [
        "tool",
        "--secondary-structure",
        "--result",
        str(tmp_path),
        "--rna-id",
        "URS1",
        "--query",
        str(query),
        "--out",
        str(tmp_path / "structure"),
    ]
    if scope:
        argv += ["--sequence-scope", scope]
    run = CliRunner().invoke(app, argv)
    assert run.exit_code == 0, run.exception
    assert f'"selected_length": {len(sequence)}' in run.stdout


@pytest.mark.parametrize(
    "options",
    [
        ["--blast", "--blast-task", "typo"],
        ["--blast", "--evalue", "101"],
        ["--blast", "--sequence-scope", "reference"],
        ["--secondary-structure", "--blast"],
        ["--secondary-structure", "--flank", "25"],
    ],
)
def test_invalid_tool_options_fail_before_writing_files(options, tmp_path, monkeypatch):
    fasta = tmp_path / "input.fa"
    fasta.touch()
    output = tmp_path / "not-created"
    monkeypatch.setattr(cli_module, "_runtime", lambda _: pytest.fail("Runtime was opened"))
    run = CliRunner().invoke(
        app, ["tool", "--query", str(fasta), "--target", str(fasta), "--out", str(output), *options]
    )
    assert run.exit_code == 2, run.exception
    assert not output.exists()
