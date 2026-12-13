#!/usr/bin/env python3
# Purpose: Preserve VEGF best-score UMI deduplication without cross-species packed-key collisions
# Created: 2026-10-30
# Creator: Quasimodo
# Last modified: 2026-10-30

import argparse
import importlib.util
import sys
from pathlib import Path


from web_reproducibility import counter_class


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--seed',type=int,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    counter=counter_class(args.source)(args.seed)
    for line in sys.stdin:counter.feed(line)
    counter.finish()
    with args.out.open('w') as handle:
        for name,value in counter.counts.most_common():handle.write(f'{name}\t{value}\n')


if __name__=='__main__':main()
