#!/usr/bin/env python3
# Purpose: Precompute traceable structures for all bundled RNA reference species
# Created: 2026-10-15
# Creator: Quasimodo
# Last modified: 2026-10-16
"""Precompute structures with curated RNAcentral/Rfam, R2DT, then RNAfold."""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from glycoserver.reference_structures import (build_reference_structures,
                                                existing_structures,
                                                merge_exact_structures,
                                                rfam_seed_catalog)
from glycoserver.references import ASSEMBLIES
from glycoserver.store import JobStore


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species', choices=['all', *ASSEMBLIES], default='all')
    parser.add_argument('--route', choices=['both', 'rna', 'site'], default='both')
    parser.add_argument('--reference-source', choices=['all', 'catalog', 'archive'], default='all')
    parser.add_argument('--runtime', type=Path, default=Path(__file__).resolve().parents[1] / 'runtime')
    parser.add_argument('--existing-tsv', type=Path,
                        help='RNAcentral/Rfam sequence, dot_bracket, source, accession TSV')
    parser.add_argument('--batch-size', type=int, default=64)
    parser.add_argument('--r2dt-workers', type=int, default=1,
                        help='Parallel independent R2DT batches per reference bundle (1-16)')
    parser.add_argument('--fold-workers', type=int, default=1,
                        help='Parallel isolated RNAfold predictions per reference bundle (1-16)')
    parser.add_argument('--limit', type=int, help='Process only this many reference entries per bundle')
    parser.add_argument('--no-mongo', action='store_true', help='Local validation only')
    args = parser.parse_args()
    rfam, ambiguous_rfam = rfam_seed_catalog()
    known = merge_exact_structures(rfam, ambiguous_rfam, existing_structures(args.existing_tsv))
    store = None if args.no_mongo else JobStore(os.environ.get('GLYCO_MONGO_URI', 'mongodb://127.0.0.1:27026/'),
                                                os.environ.get('GLYCO_MONGO_DB', 'glycorna_webserver'))
    if store is not None:
        store.ping()
    species = list(ASSEMBLIES) if args.species == 'all' else [args.species]
    routes = ['rna', 'site'] if args.route == 'both' else [args.route]
    for name in species:
        for route in routes:
            sources = (['catalog', 'archive'] if (name, route) in {('human', 'site'), ('mouse', 'rna')}
                       else ['catalog'])
            for source in sources:
                if args.reference_source not in {'all', source}:
                    continue
                counts = build_reference_structures(name, route, source, args.runtime, store,
                                                    known, batch_size=args.batch_size,
                                                    limit=args.limit,
                                                    r2dt_workers=args.r2dt_workers,
                                                    fold_workers=args.fold_workers,
                                                    ambiguous_rfam=ambiguous_rfam)
                print(json.dumps(dict(species=name, route=route,
                                      reference_source=source, **counts), sort_keys=True), flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
