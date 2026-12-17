"""Generate the package adapter contract from audited final task resources."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PACKAGE = ROOT / "src/glycornascout/resources"
ADAPTERS = PACKAGE / "adapters"
WORKFLOW_CONTRACT = json.loads((PACKAGE / "workflow-contract.json").read_text(encoding="utf-8"))

REPLICATE_MODES = {
    "cell21": "single_library_site_cascade",
    "cell24": "sequence_capture_vs_input_dynamic_library_count",
    "surface": "fishseq_pairwise_deseq2",
    "merr": "paired_small_and_total_rna_deseq2",
    "ont": "transcript_edger_nonzero_and_filter_by_expression",
    "amour": "cohort_single_end_kallisto",
    "scoops": "all_library_median_ratios_within_group_threshold",
    "rpal": "paired_site_umi_enrichment",
    "ev": "stranded_edgeR",
    "vegf": "three_condition_deseq2",
    "spcgrna": "library_wise_blast_and_normalization",
    "tnorna": "library_wise_blast_and_normalization",
}

ENGINE_TO_PUBLIC = {
    "cell21": "GlycoRNA-RT-stop-mapping",
    "cell24": "WGA-glycoRNA-profiling",
    "surface": "Surface-FISHseq",
    "merr": "MERR-HRP-seq",
    "ont": "GalNAz-ONT-glycoRNA-profiling",
    "amour": "AMOUR",
    "scoops": "SCOOPS-seq",
    "rpal": "rPAL-seq",
    "ev": "Large-EV-glycoRNA-profiling",
    "vegf": "VEGF-A165-RNA-capture",
    "spcgrna": "SPCgRNA-N-glycoRNA",
    "tnorna": "TnORNA-Tn-type-O-glycoRNA",
}
EXCLUDED_PARTS = {"__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache"}
EXCLUDED_SUFFIXES = {".pyc", ".pyo", ".part", ".tmp"}


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def common_resource(relative: str, target: str) -> dict[str, object]:
    data = (ADAPTERS / "common" / relative).read_bytes()
    return {
        "source": relative,
        "target": target,
        "sha256": digest(data),
        "template_sha256": None,
    }


def payload_files(root: Path) -> list[Path]:
    """Return only durable adapter payloads, never local cache or temporary files."""
    result: list[Path] = []
    for path in sorted(root.rglob("*")):
        relative = path.relative_to(root)
        if set(relative.parts) & EXCLUDED_PARTS or path.suffix in EXCLUDED_SUFFIXES:
            continue
        if path.is_symlink():
            raise SystemExit(f"Adapter payload must not be a symlink: {path}")
        if path.is_file():
            result.append(path)
    return result


workflows: dict[str, object] = {}
for engine_key in sorted(ADAPTERS.iterdir()):
    if not engine_key.is_dir() or engine_key.name == "common":
        continue
    receipt_path = ROOT / "audit-receipts" / f"{engine_key.name}-task-binding.json"
    if not receipt_path.is_file():
        raise SystemExit(f"Missing audited task receipt: {receipt_path}")
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    pid = receipt["pipeline_id"]
    if pid != engine_key.name:
        raise SystemExit(f"Receipt identity mismatch: {receipt_path}")
    template = receipt["template"]
    public_id = ENGINE_TO_PUBLIC[pid]
    public = WORKFLOW_CONTRACT["workflows"][public_id]
    changes = receipt.get("task_changes", {})
    resources = []
    for path in payload_files(engine_key):
        relative = path.relative_to(engine_key).as_posix()
        target = relative if relative.startswith(("main/", "source/")) else f"main/src/{relative}"
        before = (changes.get(target) or {}).get("before")
        if before is None and target not in changes:
            before = digest(path.read_bytes())
        resources.append(
            {
                "source": relative,
                "target": target,
                "sha256": digest(path.read_bytes()),
                "template_sha256": before,
            }
        )
    defaults = {name: spec["default"] for name, spec in public["parameters"].items()}
    workflows[pid] = {
        "public_id": public_id,
        "display_name": public["name"],
        "template_revision": template["revision"],
        "template_provenance_sha256": template["provenance_sha256"],
        "replicate_mode": REPLICATE_MODES[pid],
        "defaults": defaults,
        "resources": resources,
    }

payload = {
    "schema_version": 1,
    "contract_version": "unified-native-adapters-2026-12-10",
    "common_resources": [
        common_resource("web_adapter_config.py", "main/src/web_adapter_config.py"),
        common_resource("web_adapter_config.R", "main/src/web_adapter_config.R"),
    ],
    "workflows": workflows,
}
(PACKAGE / "adapter-contract.json").write_text(
    json.dumps(payload, indent=2, sort_keys=True) + "\n",
    encoding="utf-8",
)
