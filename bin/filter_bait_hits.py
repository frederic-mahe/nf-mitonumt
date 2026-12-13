#!/usr/bin/env python3
"""Keep the nucleotide-bait hits that recruit a whole read (RCR-08).

A minimap2 hit of a read on the nucleotide bait (--bait_nucleotides, a
related mitogenome) recruits the read only when the read aligns over at
least --min-aligned-fraction of its length ((qend - qstart) / qlen) at
--min-identity or more (matches / alignment block, PAF columns 10/11). A
nuclear read carrying a short NUMT segment aligns over a small part of its
length and stays out (D18: on F193 with F192 as bait, every hit kept gave
16,576 candidates and a failed assembly; at 0.8 / 0.8, 10,863 candidates
and 99.2% of the mito reads).

The passing PAF lines go to --out, sorted; a read with several lines is
kept when one of them passes.

  filter_bait_hits.py --paf s.baits.paf --out kept.paf \\
      [--min-aligned-fraction 0.8] [--min-identity 0.8]

Standard library only.
"""

import argparse
import sys
from typing import Optional


def passes(fields: list[str], min_fraction: float,
           min_identity: float) -> bool:
    qlen, qstart, qend = int(fields[1]), int(fields[2]), int(fields[3])
    matches, block = int(fields[9]), int(fields[10])
    if qlen <= 0 or block <= 0:
        return False
    return ((qend - qstart) / qlen >= min_fraction
            and matches / block >= min_identity)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--paf", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--min-aligned-fraction", type=float, default=0.8)
    parser.add_argument("--min-identity", type=float, default=0.8)
    args = parser.parse_args(argv)

    kept: list[str] = []
    reads: set[str] = set()
    total: set[str] = set()
    with open(args.paf) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            total.add(fields[0])
            if passes(fields, args.min_aligned_fraction, args.min_identity):
                kept.append(line.rstrip("\n"))
                reads.add(fields[0])
    with open(args.out, "w") as out:
        out.writelines(f"{line}\n" for line in sorted(kept))
    print(f"{len(reads)} of {len(total)} reads hit by the nucleotide bait "
          f"kept (aligned >= {args.min_aligned_fraction}, identity >= "
          f"{args.min_identity})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
