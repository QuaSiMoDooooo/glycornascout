#!/usr/bin/env python3
# Purpose: Execute validated MEME Suite Motif jobs in the project environment
# Created: 2026-11-21
# Creator: Quasimodo
# Last modified: 2026-12-10
from __future__ import annotations

import json
import logging
from pathlib import Path
import signal
import sys

from .motif_analysis import MAX_SITES, run_analysis, save_json


def main():
    directory, resource = (Path(value).resolve() for value in sys.argv[1:])
    state_path = directory / 'status.json'

    def update(**changes):
        state = json.loads(state_path.read_text())
        state.update(changes)
        save_json(state_path, state)

    def interrupted(signum, frame):
        del signum, frame
        raise RuntimeError('The Motif worker was interrupted.')

    signal.signal(signal.SIGTERM, interrupted)
    try:
        update(state='running', stage='Preparing sequences')
        run_analysis(directory, resource, update, max_sites=MAX_SITES)
        update(state='completed', stage='Analysis completed')
    except Exception as error:
        logging.exception('Motif analysis failed')
        message = str(error) if isinstance(error, ValueError) else 'Motif analysis stopped. Download the run logs for details.'
        update(state='failed', stage='Analysis failed', error=message)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
