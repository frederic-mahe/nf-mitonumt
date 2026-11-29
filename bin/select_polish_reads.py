#!/usr/bin/env python3
"""Select the reads that polish the draft: NUMT-like reads stay out.

Reads the PAF of the filtered reads against the doubled draft (POL-04)
and, per read, keeps the primary hit with the most matches (POL-01):

  identity         = matches / alignment block length (PAF columns 10/11)
  aligned fraction = (query end - query start) / read length

A read polishes when identity >= --min-identity and aligned fraction >=
--min-aligned-fraction. Every read of the PAF gets one row of --table
(POL-02); the polishing read IDs go to --ids. Both are sorted by read ID,
so the same PAF lines in any order give the same files (POL-03).

With --paired (short reads mapped as pairs: minimap2 names the mates
NAME/1 and NAME/2), a pair polishes only when both mates do, and --ids
lists NAME, the FASTQ ID of both mates (POL-07). The table stays per mate.

  select_polish_reads.py --paf reads.paf --min-identity 0.95 \\
      --min-aligned-fraction 0.8 --table s.polish_reads.tsv --ids s.ids

Standard library only.
"""

import argparse
import gzip
import sys
from fractions import Fraction
from typing import Iterator, NamedTuple, Optional, TextIO

TABLE_HEADER = ["read", "length", "aligned_bp", "aligned_fraction",
                "matches", "identity", "class"]


class Hit(NamedTuple):
    read: str
    length: int
    qstart: int
    qend: int
    strand: str
    target: str
    tstart: int
    matches: int
    block: int

    @property
    def aligned_bp(self) -> int:
        return self.qend - self.qstart

    def rank(self) -> tuple[int, int, int, str, str, int]:
        # Most matches first; ties broken on fields that do not depend on
        # the PAF line order, so the choice is deterministic (POL-03).
        return (self.matches, self.aligned_bp, -self.block,
                self.target, self.strand, -self.tstart)


def open_text(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_paf(handle: TextIO) -> Iterator[Hit]:
    """Primary hits of a PAF (lines without a tp tag count as primary)."""
    for number, line in enumerate(handle, start=1):
        if not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 12:
            raise ValueError(f"line {number}: {len(fields)} PAF columns, "
                             "expected at least 12")
        tags = fields[12:]
        if any(tag.startswith("tp:A:") and tag != "tp:A:P" for tag in tags):
            continue
        try:
            yield Hit(read=fields[0], length=int(fields[1]),
                      qstart=int(fields[2]), qend=int(fields[3]),
                      strand=fields[4], target=fields[5],
                      tstart=int(fields[7]), matches=int(fields[9]),
                      block=int(fields[10]))
        except ValueError:
            raise ValueError(f"line {number}: non-integer PAF coordinate")


def best_hits(hits: Iterator[Hit]) -> dict[str, Hit]:
    best: dict[str, Hit] = {}
    for hit in hits:
        if hit.length <= 0 or hit.block <= 0:
            continue
        current = best.get(hit.read)
        if current is None or hit.rank() > current.rank():
            best[hit.read] = hit
    return best


def classify(hit: Hit, min_identity: Fraction,
             min_fraction: Fraction) -> str:
    identity_ok = Fraction(hit.matches, hit.block) >= min_identity
    fraction_ok = Fraction(hit.aligned_bp, hit.length) >= min_fraction
    if identity_ok and fraction_ok:
        return "polish"
    if fraction_ok:
        return "low_identity"
    if identity_ok:
        return "partial"
    return "low_identity_partial"


def polishing_pairs(passed: list[str], mapped: list[str]) -> list[str]:
    """Pair names (NAME of NAME/1, NAME/2) whose two mates passed."""
    for read in mapped:
        if read[-2:] not in ("/1", "/2"):
            raise ValueError(f"{read}: no /1 or /2 mate suffix")
    mates: dict[str, set[str]] = {}
    for read in passed:
        mates.setdefault(read[:-2], set()).add(read[-1])
    return sorted(name for name, seen in mates.items() if seen == {"1", "2"})


def cutoff(text: str) -> Fraction:
    """A number in (0, 1], kept exact so 0.95 means 95/100."""
    try:
        value = Fraction(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not a number: '{text}'")
    if not 0 < value <= 1:
        raise argparse.ArgumentTypeError(f"not in (0, 1]: '{text}'")
    return value


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--paf", required=True)
    parser.add_argument("--min-identity", type=cutoff, required=True)
    parser.add_argument("--min-aligned-fraction", type=cutoff,
                        default=Fraction(4, 5))
    parser.add_argument("--table", required=True)
    parser.add_argument("--ids", required=True)
    parser.add_argument("--paired", action="store_true",
                        help="reads are mates NAME/1, NAME/2 (POL-07)")
    args = parser.parse_args(argv)

    try:
        with open_text(args.paf) as handle:
            best = best_hits(parse_paf(handle))
    except ValueError as error:
        print(f"ERROR: {args.paf}: {error}", file=sys.stderr)
        return 1

    kept = []
    with open(args.table, "w") as table:
        table.write("\t".join(TABLE_HEADER) + "\n")
        for read in sorted(best):
            hit = best[read]
            label = classify(hit, args.min_identity,
                             args.min_aligned_fraction)
            if label == "polish":
                kept.append(read)
            table.write(f"{read}\t{hit.length}\t{hit.aligned_bp}\t"
                        f"{hit.aligned_bp / hit.length:.4f}\t{hit.matches}\t"
                        f"{hit.matches / hit.block:.4f}\t{label}\n")
    if args.paired:
        try:
            pairs = polishing_pairs(kept, sorted(best))
        except ValueError as error:
            print(f"ERROR: {args.paf}: {error}", file=sys.stderr)
            return 1
        print(f"{len(kept)} of {len(best)} mapped mates pass; {len(pairs)} "
              "pairs with both mates selected for polishing", file=sys.stderr)
        kept = pairs
    else:
        print(f"{len(kept)} of {len(best)} mapped reads selected for "
              "polishing", file=sys.stderr)
    with open(args.ids, "w") as ids:
        ids.writelines(f"{read}\n" for read in kept)
    return 0


if __name__ == "__main__":
    sys.exit(main())
