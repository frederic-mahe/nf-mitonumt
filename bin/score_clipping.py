#!/usr/bin/env python3
"""Clipped read ends per contig of a draft (ASM-10, D33).

A subsample of the reads is mapped to the draft's contigs, each written
twice end to end (POL-04), so that reads across a circular contig's
junction align whole. Every alignment has two ends on its target: at
tstart the read is clipped by qstart bases (qlen - qend on the minus
strand), at tend by qlen - qend (qstart on the minus strand). An end
counts as clipped when that is at least --clip bases. With --min-identity,
alignments below it (matches / alignment block length) are left out:
nuclear reads carrying a NUMT segment align on it and are clipped at its
edge (the platform's polish_min_identity, D33).

Ends within --window bp of the doubled sequence's ends are left out (the
sequence's end clips those reads), and so are, on a linear contig (no
circular mark in its header, ASM-02), ends within --window bp of the
contig's own ends; the others are folded onto the contig. Over windows of
--window bp on a --step grid (wrapping across the origin of a circular
contig) that hold at least --min-ends ends, the most clipped one gives the
contig's clip_fraction. A collapsed repeat shows as such a window: the
reads that cross it align on one side and are clipped on the other.

  score_clipping.py --fasta draft.fa --paf reads_vs_doubled.paf \\
      --out s.clipping.tsv

The selection's report shows the fraction (select_mito_contig.py
--clipping); it does not change the choice.
Positions are 1-based. Standard library only.
"""

import argparse
import math
import sys
from typing import Optional

from select_mito_contig import is_circular, read_fasta

COLUMNS = ["contig", "length", "circular", "ends", "window_start",
           "window_ends", "window_clipped", "clip_fraction"]


def read_ends(path: str, lengths: dict[str, int], circular: set[str],
              clip: int, window: int, min_identity: float
              ) -> dict[str, list[tuple[int, bool]]]:
    """Contig -> [(0-based position on the contig, clipped)]."""
    ends: dict[str, list[tuple[int, bool]]] = {name: [] for name in lengths}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12 or fields[5] not in lengths:
                continue
            block = int(fields[10])
            if block == 0 or int(fields[9]) / block < min_identity:
                continue
            qlen, qstart, qend = int(fields[1]), int(fields[2]), int(fields[3])
            name, tlen = fields[5], int(fields[6])
            tstart, tend = int(fields[7]), int(fields[8])
            if fields[4] == "+":
                clips = ((tstart, qstart), (tend, qlen - qend))
            else:
                clips = ((tstart, qlen - qend), (tend, qstart))
            length = lengths[name]
            for position, clipped in clips:
                if position < window or position > tlen - window:
                    continue
                folded = position % length
                if name not in circular and (
                        folded < window or folded > length - window):
                    continue
                ends[name].append((folded, clipped >= clip))
    return ends


def worst_window(ends: list[tuple[int, bool]], length: int, circular: bool,
                 window: int, step: int, min_ends: int
                 ) -> tuple[Optional[int], int, int, float]:
    """(0-based start, ends, clipped ends, fraction) of the most clipped
    window holding at least min_ends ends; (None, 0, 0, 0.0) if none."""
    n_bins = max(1, math.ceil(length / step))
    total = [0] * n_bins
    clipped = [0] * n_bins
    for position, is_clipped in ends:
        b = min(position // step, n_bins - 1)
        total[b] += 1
        clipped[b] += is_clipped
    width = max(1, window // step)
    best: tuple[Optional[int], int, int, float] = (None, 0, 0, 0.0)
    for start in range(n_bins):
        if circular:
            bins = [(start + k) % n_bins for k in range(min(width, n_bins))]
        else:
            bins = list(range(start, min(start + width, n_bins)))
        n = sum(total[b] for b in bins)
        c = sum(clipped[b] for b in bins)
        if n >= min_ends and c / n > best[3]:
            best = (start * step, n, c, c / n)
    return best


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--clip", type=int, default=20)
    parser.add_argument("--window", type=int, default=400)
    parser.add_argument("--step", type=int, default=100)
    parser.add_argument("--min-ends", type=int, default=20)
    parser.add_argument("--min-identity", type=float, default=0.0)
    args = parser.parse_args(argv)

    contigs = read_fasta(args.fasta)
    lengths = {c.name: len(c.sequence) for c in contigs}
    circular = {c.name for c in contigs if is_circular(c.header)}
    ends = read_ends(args.paf, lengths, circular, args.clip, args.window,
                     args.min_identity)

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for c in contigs:
            start, n, k, fraction = worst_window(
                ends[c.name], lengths[c.name], c.name in circular,
                args.window, args.step, args.min_ends)
            out.write(f"{c.name}\t{lengths[c.name]}\t"
                      f"{'yes' if c.name in circular else 'no'}\t"
                      f"{len(ends[c.name])}\t"
                      f"{'' if start is None else start + 1}\t{n}\t{k}\t"
                      f"{fraction:.3f}\n")
    worst = max((worst_window(ends[c.name], lengths[c.name],
                              c.name in circular, args.window, args.step,
                              args.min_ends)[3] for c in contigs),
                default=0.0)
    print(f"{len(contigs)} contigs; most clipped window {worst:.3f}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
