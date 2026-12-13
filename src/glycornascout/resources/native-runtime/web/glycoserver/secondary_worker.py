#!/usr/bin/env python3
# Purpose: Execute bounded RNA secondary structure comparisons in the project environment
# Created: 2026-11-26
# Creator: Quasimodo
# Last modified: 2026-11-26
from __future__ import annotations

import json
import logging
from pathlib import Path
import signal
import sys

from .secondary_analysis import run_analysis, save_json


def main():
    directory = Path(sys.argv[1]).resolve()

    def update(**changes):
        path = directory / 'status.json'
        state = json.loads(path.read_text())
        state.update(changes)
        save_json(path, state)

    def interrupted(signum, frame):
        raise ValueError('The structure comparison worker was interrupted.')

    signal.signal(signal.SIGTERM, interrupted)
    try:
        update(state='running', stage='Predicting RNA secondary structures')
        run_analysis(directory, update)
        update(state='completed', stage='Structure comparison completed')
    except Exception as error:
        logging.exception('Secondary structure job failed')
        message = str(error) if isinstance(error, ValueError) else 'Structure comparison stopped before completion. Try shorter sequences.'
        update(state='failed', stage='Structure comparison failed', error=message)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
