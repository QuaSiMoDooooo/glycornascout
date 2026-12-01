#!/usr/bin/env python3
# Purpose: Start a long analysis in a detached process and record its PID and log
# Created: 2026-12-02
# Creator: Quasimodo
# Last modified: 2026-12-02
"""Launch a command in a new session with explicit PID and log files."""

from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path


def main() -> int:
    """Start the command and return after the child session is established."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cwd", required=True, type=Path)
    parser.add_argument("--pid-file", required=True, type=Path)
    parser.add_argument("--log", required=True, type=Path)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("provide a command after --")
    args.log.parent.mkdir(parents=True, exist_ok=True)
    args.pid_file.parent.mkdir(parents=True, exist_ok=True)
    environment = dict(os.environ)
    with args.log.open("ab") as log:
        process = subprocess.Popen(
            command,
            cwd=args.cwd,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=environment,
            start_new_session=True,
        )
    args.pid_file.write_text(f"{process.pid}\n", encoding="ascii")
    print(f"started pid={process.pid} cwd={args.cwd} log={args.log} command={' '.join(command)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
