#!/usr/bin/env python
"""UMI + alignment-position deduplication and transcript-level counting.

Implements the deduplication rule described in Chai et al., Nature 2026:

  "Aligned reads were deduplicated by UMI and position ... reads with the same
   UMI and alignment position were grouped; within each group, if one alignment
   had the highest score, it was retained, otherwise one of the tied top-scoring
   alignments was selected at random."

Operationally:
  * Bowtie2 is run with -k 10, so each read carries up to ten alignments.
  * Alignments belonging to one read are consecutive in the SAM stream. The
    highest AS:i alignment(s) are kept; one is chosen uniformly at random when
    several tie.
  * The chosen alignment contributes the key (UMI, reference, 5' position,
    strand). A key is counted once per sample; repeated keys are PCR duplicates.

The UMI is the suffix appended to the read name by cutadapt
(`--rename='{id}_{cut_prefix}'`).

Reads SAM from stdin, writes `reference<TAB>count` to stdout.
"""
from __future__ import annotations

import argparse
import random
import sys
from collections import Counter

_BASE5 = {"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}
_MAX_UMI_LEN = 12  # 5**12 = 244M, far beyond any observed UMI


def encode_umi(umi: str) -> int:
    code = 0
    for ch in umi.upper()[:_MAX_UMI_LEN]:
        code = code * 5 + _BASE5.get(ch, 4)
    return code


class DedupCounter:
    def __init__(self, seed: int, per_position: bool = False):
        self.per_position = per_position
        self.rng = random.Random(seed)
        self.seen: set[int] = set()
        self.counts: Counter[str] = Counter()
        self.ref_index: dict[str, int] = {}
        self.ref_names: list[str] = []
        self.cur_read: str | None = None
        self.best: list[tuple[int, int, int, int]] = []
        self.best_score: int | None = None

    def _ref_idx(self, name: str) -> int:
        idx = self.ref_index.get(name)
        if idx is None:
            idx = len(self.ref_names)
            self.ref_index[name] = idx
            self.ref_names.append(name)
        return idx

    def _flush(self) -> None:
        if not self.best:
            return
        umi, ref_i, pos, strand = self.rng.choice(self.best)
        # UMI (<=30 bits) | ref id (12 bits) | position (12 bits) | strand (1 bit)
        key = (((umi << 12) | ref_i) << 13) | (pos << 1) | strand
        if key not in self.seen:
            self.seen.add(key)
            self.counts[self.ref_names[ref_i]] += 1
        self.best = []
        self.best_score = None

    def feed(self, line: str) -> None:
        if not line or line[0] == "@":
            return
        if self.per_position:
            # Fast path: only QNAME, FLAG, RNAME and POS are needed.
            f = line.split("\t", 4)
            if len(f) < 4:
                return
            ref = f[2]
            if ref == "*":
                return
            umi = encode_umi(f[0].rsplit("_", 1)[-1])
            ref_i = self._ref_idx(ref)
            pos = int(f[3])
            flag = int(f[1])
            key = (((umi << 12) | ref_i) << 13) | (pos << 1) | (1 if flag & 16 else 0)
            if key not in self.seen:
                self.seen.add(key)
                self.counts[self.ref_names[ref_i]] += 1
            return
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            return
        qname, flag, ref = f[0], int(f[1]), f[2]
        if ref == "*":
            return
        umi = encode_umi(qname.rsplit("_", 1)[-1])
        rec = (umi, self._ref_idx(ref), int(f[3]), 1 if flag & 16 else 0)
        if qname != self.cur_read:
            self._flush()
            self.cur_read = qname
        score = 0
        for tag in f[11:]:
            if tag.startswith("AS:i:"):
                score = int(tag[5:])
                break
        if self.best_score is None or score > self.best_score:
            self.best_score = score
            self.best = [rec]
        elif score == self.best_score:
            self.best.append(rec)

    def finish(self) -> None:
        self._flush()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="-", help="output file (default stdout)")
    ap.add_argument("--seed", type=int, default=1, help="RNG seed for tied alignments")
    ap.add_argument("--dedup-mode", choices=["best", "per-position"], default="best",
                    help="best: one best-scoring alignment per read; per-position: count each distinct UMI+position key")
    args = ap.parse_args()

    c = DedupCounter(args.seed, per_position=(args.dedup_mode == "per-position"))
    for line in sys.stdin:
        c.feed(line)
    c.finish()

    out = sys.stdout if args.out == "-" else open(args.out, "w")
    for name, n in c.counts.most_common():
        out.write(f"{name}\t{n}\n")
    if out is not sys.stdout:
        out.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
