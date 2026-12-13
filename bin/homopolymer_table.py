#!/usr/bin/env python3
"""Homopolymer table of the final mitogenome (CUR-01).

For every run of at least --min-run identical bases, the run length each
spanning read supports, from the read's minimap2 alignment to the
mitogenome (PAF with a cs tag, short or long form). A read counts when it
covers the run and 2 bases on each side. Its run length is the run's
length, plus inserted bases of the run's base at the run (inside or at
either edge), minus deleted run bases, minus run bases read as another
base, plus a flanking base read as the run's base.

Flags (Magnan proposal §8c: ONT reads under-call long runs by one base in
15-30% of reads and over-call in 0.5-3%): `shorter` and `longer` are the
fractions of reads one base shorter / longer than the consensus; each site
is judged against the median of the other sites (the run-wide profile).
  reads_longer   longer >= 0.15 and >= 5 x the median of the others
  reads_shorter  shorter >= 0.5 and >= 2 x the median of the others
A flag is a site to look at, not an edit.

  homopolymer_table.py --fasta s.mitogenome.fa --paf reads.paf \\
      [--bed result.bed] --min-run 6 --out s.homopolymers.tsv

Positions are 1-based. Standard library only.
"""

import argparse
import re
import statistics
import sys
from typing import Optional

FLANK = 2
LONGER_MIN = 0.15
LONGER_FOLD = 5.0
SHORTER_MIN = 0.5
SHORTER_FOLD = 2.0
CS_OP = re.compile(r"(:\d+|=[A-Za-z]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+"
                   r"|~[a-z]{2}\d+[a-z]{2})")

Run = tuple[int, int, str]   # 0-based start, end (exclusive), base


def runs(sequence: str, min_run: int) -> list[Run]:
    result: list[Run] = []
    for m in re.finditer(r"A+|C+|G+|T+", sequence.upper()):
        if m.end() - m.start() >= min_run:
            result.append((m.start(), m.end(), m.group(0)[0]))
    return result


def read_length(cs: str, tstart: int, run: Run) -> int:
    """The run length one read supports; cs walks from target tstart."""
    start, end, base = run
    b = base.lower()
    length = end - start
    t = tstart
    for op in CS_OP.findall(cs):
        kind = op[0]
        if kind == ":":
            t += int(op[1:])
        elif kind == "=":
            t += len(op) - 1
        elif kind == "*":
            ref, read = op[1], op[2]
            if start <= t < end and ref == b and read != b:
                length -= 1
            elif (t == start - 1 or t == end) and read == b:
                length += 1
            t += 1
        elif kind == "+":
            if start <= t <= end:
                length += op[1:].count(b)
        elif kind == "-":
            for k, c in enumerate(op[1:]):
                if start <= t + k < end and c == b:
                    length -= 1
            t += len(op) - 1
        elif kind == "~":
            t += int(re.sub(r"[a-z]", "", op[1:]))
    return length


def genes(path: Optional[str]) -> list[tuple[int, int, str]]:
    result: list[tuple[int, int, str]] = []
    if not path:
        return result
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if (len(fields) >= 4 and fields[1].isdigit()
                    and fields[2].isdigit()):
                result.append((int(fields[1]), int(fields[2]), fields[3]))
    return result


def gene_at(annotation: list[tuple[int, int, str]], run: Run) -> str:
    names = sorted({name for s, e, name in annotation
                    if s < run[1] and run[0] < e})
    return ",".join(names)


def read_fasta(path: str) -> str:
    with open(path) as handle:
        return "".join(line.strip() for line in handle
                       if not line.startswith(">"))


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--bed")
    parser.add_argument("--min-run", type=int, default=6)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    sequence = read_fasta(args.fasta)
    sites = runs(sequence, args.min_run)
    counts: list[dict[int, int]] = [{} for _ in sites]
    with open(args.paf) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            cs = next((f[5:] for f in fields[12:] if f.startswith("cs:Z:")),
                      None)
            if cs is None:
                continue
            tstart, tend = int(fields[7]), int(fields[8])
            for i, run in enumerate(sites):
                if tstart <= run[0] - FLANK and tend >= run[1] + FLANK:
                    n = read_length(cs, tstart, run)
                    counts[i][n] = counts[i].get(n, 0) + 1

    def fraction(i: int, delta: int) -> float:
        total = sum(counts[i].values())
        length = sites[i][1] - sites[i][0]
        return counts[i].get(length + delta, 0) / total if total else 0.0

    shorter = [fraction(i, -1) for i in range(len(sites))]
    longer = [fraction(i, 1) for i in range(len(sites))]

    def median_others(values: list[float], i: int) -> float:
        others = values[:i] + values[i + 1:]
        return statistics.median(others) if others else 0.0

    annotation = genes(args.bed)
    with open(args.out, "w") as out:
        out.write("position\tbase\tlength\tgene\treads\tcounts\tshorter\t"
                  "longer\tflag\n")
        for i, run in enumerate(sites):
            flag = ""
            if (longer[i] >= LONGER_MIN
                    and longer[i] >= LONGER_FOLD * median_others(longer, i)):
                flag = "reads_longer"
            elif (shorter[i] >= SHORTER_MIN and shorter[i]
                    >= SHORTER_FOLD * median_others(shorter, i)):
                flag = "reads_shorter"
            hist = ",".join(f"{k}:{v}" for k, v in sorted(counts[i].items()))
            out.write(f"{run[0] + 1}\t{run[2]}\t{run[1] - run[0]}\t"
                      f"{gene_at(annotation, run)}\t"
                      f"{sum(counts[i].values())}\t"
                      f"{hist}\t{shorter[i]:.3f}\t{longer[i]:.3f}\t{flag}\n")
    flagged = sum(1 for i in range(len(sites))
                  if longer[i] >= LONGER_MIN or shorter[i] >= SHORTER_MIN)
    print(f"{len(sites)} homopolymers >= {args.min_run} bp; "
          f"{flagged} with a large one-base class", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
