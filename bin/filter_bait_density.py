#!/usr/bin/env python3
"""Keep the reads whose protein-bait hits cover enough of their length
(RCR-06).

DIAMOND blastx on the reads recruits every read that carries a
mitochondrial protein segment, NUMT-carrying nuclear reads included. A
mito read carries genes along most of its length; a nuclear read with a
NUMT carries one short segment. Density = length of the union of the
read's hit spans (either strand) / read length. A read is kept when its
density >= --min-density (inclusive).

--out gets the hit lines of the kept reads (same columns as the input,
sorted); --table lists every read with a hit (read, length, covered_bp,
density, kept), sorted by read. Read lengths come from --reads (FASTQ,
gzipped or not).

  filter_bait_density.py --reads s.fastq.gz --hits s.reads.diamond.tsv \\
      --min-density 0.4 --table s.bait_density.tsv --out s.dense.tsv

Standard library only.
"""

import argparse
import gzip
import sys
from typing import Optional, TextIO


def open_text(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_lengths(path: str, wanted: set[str]) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with open_text(path) as handle:
        for number, line in enumerate(handle):
            if number % 4 == 0:
                name = line[1:].split(maxsplit=1)[0] if line.strip() else ""
            elif number % 4 == 1 and name in wanted:
                lengths[name] = len(line.rstrip("\n"))
    return lengths


def covered(spans: list[tuple[int, int]]) -> int:
    """Length of the union of half-open intervals."""
    total = 0
    end = -1
    start = -1
    for s, e in sorted(spans):
        if s > end:
            total += max(0, end - start)
            start, end = s, e
        else:
            end = max(end, e)
    return total + max(0, end - start)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--reads", required=True)
    parser.add_argument("--hits", required=True)
    parser.add_argument("--min-density", type=float, required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    lines: dict[str, list[str]] = {}
    spans: dict[str, list[tuple[int, int]]] = {}
    with open(args.hits) as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) < 6:
                continue
            a, b = int(fields[4]), int(fields[5])
            spans.setdefault(fields[0], []).append((min(a, b) - 1, max(a, b)))
            lines.setdefault(fields[0], []).append(line.rstrip("\n"))

    lengths = read_lengths(args.reads, set(spans))
    missing = sorted(set(spans) - set(lengths))
    if missing:
        print(f"ERROR: {len(missing)} hit read(s) not in {args.reads}: "
              f"{', '.join(missing[:5])}", file=sys.stderr)
        return 1

    kept_lines: list[str] = []
    kept = 0
    with open(args.table, "w") as table:
        table.write("read\tlength\tcovered_bp\tdensity\tkept\n")
        for read in sorted(spans):
            bp = covered(spans[read])
            density = bp / lengths[read]
            keep = density >= args.min_density
            if keep:
                kept += 1
                kept_lines.extend(lines[read])
            table.write(f"{read}\t{lengths[read]}\t{bp}\t{density:.4f}\t"
                        f"{'yes' if keep else 'no'}\n")
    with open(args.out, "w") as out:
        out.writelines(f"{line}\n" for line in sorted(kept_lines))
    print(f"{kept} of {len(spans)} bait-hit reads kept at density >= "
          f"{args.min_density}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
