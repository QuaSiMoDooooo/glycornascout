#!/usr/bin/env python3
# Purpose: Derive alignment summaries from completed results without rerunning analyses
# Created: 2026-12-05
# Creator: Quasimodo
# Last modified: 2026-12-05
"""Backfill requested saved tasks in the Alignment cache."""
import argparse
import os
from pathlib import Path
import sys

from pymongo import MongoClient

SERVER_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SERVER_ROOT))
from glycoserver.result_alignment import save
from glycoserver.result_locations import resolve_directory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--demos', action='store_true', help='Include the twelve permanent workflow examples.')
    parser.add_argument('job_id', nargs='*', help='Completed task IDs to backfill.')
    args = parser.parse_args()
    if not args.demos and not args.job_id:
        parser.error('Select --demos or supply a completed task ID.')
    runtime = Path(os.environ.get('GLYCO_RUNTIME', SERVER_ROOT / 'runtime')).resolve()
    database = os.environ.get('GLYCO_MONGO_DB', 'glycorna_webserver')
    with MongoClient(os.environ.get('GLYCO_MONGO_URI', 'mongodb://127.0.0.1:27026/'),
                     serverSelectionTimeoutMS=5000) as client:
        collection = client[database].jobs
        ids = list(args.job_id)
        if args.demos:
            from glycoserver.literature import STUDIES, demo_job_id
            ids.extend(demo_job_id(pid) for pid in STUDIES)
        for job_id in dict.fromkeys(ids):
            job = collection.find_one({'_id': job_id, 'state': 'completed'})
            if job is None:
                parser.error(f'No completed task: {job_id}')
            data = save(resolve_directory(runtime, job_id, job), job['design'], frozen=True)
            if data is None:
                parser.error(f'No saved alignment report: {job_id}')
            counts = [row['status'] for sample in data['rows'] for row in sample['stages']]
            print(f'{job_id}: {data["total"]} samples, {counts.count("complete")}/{len(counts)} stages with complete counts', flush=True)


if __name__ == '__main__':
    main()
