#!/usr/bin/env python3
"""Run the approved paired-end General abundance scenario through the Python API."""
from __future__ import annotations

import argparse
import json
import os
import resource
import sys
import time
from pathlib import Path

from glycornascout import GlycoRNAScout
from glycornascout.config import load_analysis_config


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("config", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--plan-only", action="store_true")
    args = parser.parse_args()

    scratch = args.scratch
    os.environ["TMPDIR"] = str(scratch / "tmp")
    os.environ["XDG_CACHE_HOME"] = str(scratch / "cache/xdg")
    os.environ["GLYCORNASCOUT_HOME"] = str(scratch / "runtime")
    os.environ["GLYCORNASCOUT_TOOL_PREFIX"] = str(scratch / "tools")
    os.environ["PYTHONNOUSERSITE"] = "1"
    os.environ.pop("PYTHONPATH", None)
    os.chdir("/tmp")

    client = GlycoRNAScout()
    output_dir = scratch / "scenarios/general-pe-abundance/full"
    if not output_dir.exists():
        planned_config = load_analysis_config(args.config).model_copy(
            update={"execute": False}
        )
        plan = client.identify(planned_config)
        print(json.dumps(plan.as_dict(), indent=2, sort_keys=True))
    if args.plan_only:
        return 0

    started = time.time()
    result = client.identify(str(args.config))
    elapsed = time.time() - started
    payload = {
        "result": result.as_dict(),
        "elapsed_seconds": elapsed,
        "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "child_max_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
    }
    destination = scratch / "logs/general-pe-abundance-python-result.json"
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
