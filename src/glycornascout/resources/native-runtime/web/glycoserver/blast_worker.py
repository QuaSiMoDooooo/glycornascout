#!/usr/bin/env python3
# Purpose: Execute bounded BLAST jobs in the project environment
# Created: 2026-11-26
# Creator: Quasimodo
# Last modified: 2026-11-26
from __future__ import annotations

import json
import logging
from pathlib import Path
import signal
import sys

from .blast_analysis import run_analysis, save_json


def main():
    directory, binary = Path(sys.argv[1]).resolve(), sys.argv[2]
    def update(**changes):
        path=directory/'status.json'
        state=json.loads(path.read_text()); state.update(changes); save_json(path,state)
    def interrupted(signum, frame):
        raise ValueError('The BLAST worker was interrupted.')
    signal.signal(signal.SIGTERM, interrupted)
    try:
        update(state='running',stage='Aligning nucleotide sequences')
        run_analysis(directory,binary)
        update(state='completed',stage='Alignment completed')
    except Exception as error:
        logging.exception('BLAST job failed')
        message=str(error) if isinstance(error,ValueError) else 'BLAST stopped before completion. Try a shorter query or fewer targets.'
        update(state='failed',stage='Alignment failed',error=message)
        return 1
    return 0


if __name__=='__main__':
    raise SystemExit(main())
