#!/usr/bin/env python3
# Purpose: Build Results summaries from completed task artifacts
# Created: 2026-12-07
# Creator: Quasimodo
# Last modified: 2026-12-07
"""Run with PYTHONPATH pointing to the WebServer directory."""
import argparse
import logging
import os
from pathlib import Path
import sqlite3

from glycoserver.result_distributions import load_distribution
from glycoserver.result_locations import resolve_directory
from glycoserver.screening_overview import artifact, cache_artifact, publish, read
from glycoserver.store import JobStore


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime', type=Path, required=True)
    parser.add_argument('--demos-only', action='store_true')
    parser.add_argument('--refresh', action='store_true')
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO)
    store = JobStore(os.getenv('GLYCO_MONGO_URI', 'mongodb://127.0.0.1:27026/'),
                     os.getenv('GLYCO_MONGO_DB', 'glycorna_webserver'), initialize_email_indexes=False)
    query = {'state': 'completed', 'design.pipeline_id': {'$exists': True}}
    if args.demos_only:
        query.update(permanent=True, kind='example')
    for job in store.collection.find(query):
        job_id, design = job['_id'], job['design']
        try:
            directory = resolve_directory(args.runtime, job_id, job)
            if not artifact(directory).is_file():
                path = cache_artifact(args.runtime, directory)
                path.parent.mkdir(parents=True, exist_ok=True)
                if args.refresh or not path.is_file():
                    publish(directory, design, path)
            else:
                path = artifact(directory)
            summary = read(path)
            statuses = ', '.join(panel['status'] for panel in summary.get('panels', []))
            logging.info('%s screening: %s', job_id, statuses)
        except (OSError, ValueError, TypeError, KeyError, sqlite3.Error):
            logging.exception('%s screening unavailable', job_id)
            continue
        try:
            load_distribution(directory, design)
        except (OSError, ValueError, TypeError, KeyError):
            logging.warning('%s saved support counts unavailable', job_id)


if __name__ == '__main__':
    main()
