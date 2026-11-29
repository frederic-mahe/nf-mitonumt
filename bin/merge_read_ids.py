#!/usr/bin/env python3
"""The candidate mito reads: the union of the reads the baits hit (RCR-03).

Each --bait NAME=FILE is a hit table whose first column is the read ID
(DIAMOND tabular, PAF, or a plain list). Writes the union, sorted and
unique, to --ids, and a count table to --counts: one row per bait (reads
it hit), one row per combination of baits a read was hit by exactly
(`protein+nucleotide`, `protein`, ...), and the union.

  merge_read_ids.py --bait protein=s.diamond.tsv --bait nucleotide=s.paf \\
      --ids s.candidates.ids --counts s.recruitment.tsv

The outputs do not depend on the order of the lines in the inputs, nor on
the order of the --bait options. Standard library only.
"""

import argparse
import sys
from typing import Optional


def bait(text: str) -> tuple[str, str]:
    name, sep, path = text.partition("=")
    if not sep or not name or not path:
        raise argparse.ArgumentTypeError(f"expected NAME=FILE, got '{text}'")
    return name, path


def read_ids(path: str) -> set[str]:
    ids = set()
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if fields and not fields[0].startswith("#"):
                ids.add(fields[0])
    return ids


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bait", type=bait, action="append", required=True)
    parser.add_argument("--ids", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args(argv)

    names = sorted(name for name, _ in args.bait)
    if len(set(names)) != len(names):
        print("ERROR: a bait name is given twice", file=sys.stderr)
        return 1
    hits = {name: read_ids(path) for name, path in args.bait}
    union = set().union(*hits.values())

    combinations: dict[str, int] = {}
    for read in union:
        key = "+".join(name for name in names if read in hits[name])
        combinations[key] = combinations.get(key, 0) + 1

    with open(args.ids, "w") as handle:
        handle.writelines(f"{read}\n" for read in sorted(union))
    with open(args.counts, "w") as handle:
        handle.write("set\treads\n")
        for name in names:
            handle.write(f"bait:{name}\t{len(hits[name])}\n")
        for key in sorted(combinations, key=lambda k: (-k.count("+"), k)):
            handle.write(f"only:{key}\t{combinations[key]}\n")
        handle.write(f"union\t{len(union)}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
