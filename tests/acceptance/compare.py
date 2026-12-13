#!/usr/bin/env python3
"""Compare a mitogenome with its reference, for the acceptance tests.

Reads the PAF of `minimap2 -c --cs -x asm20 reference_x2.fa query.fa`
(the reference doubled, so any rotation aligns) on stdin and prints, for
the query's longest alignment: query and aligned lengths, identity
(matches / block length), gap-compressed identity (matches / (matches +
mismatches + indel events): an indel counts once, so a region the
reference lacks does not swamp it), mismatches, indel events and indel
bases, as key=value lines.

  minimap2 -c --cs -x asm20 ref_x2.fa query.fa | compare.py

Standard library only.
"""

import re
import sys


def main() -> int:
    best = None
    for line in sys.stdin:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 12:
            continue
        if best is None or int(fields[10]) > int(best[10]):
            best = fields
    if best is None:
        print("aligned=0")
        return 1
    cs = next(f[5:] for f in best[12:] if f.startswith("cs:Z:"))
    mismatches = len(re.findall(r"\*[a-z][a-z]", cs))
    indels = re.findall(r"[+-]([a-z]+)", cs)
    print(f"query_length={best[1]}")
    print(f"aligned={int(best[3]) - int(best[2])}")
    matches = int(best[9])
    print(f"identity={matches / int(best[10]):.4f}")
    print(f"gc_identity="
          f"{matches / (matches + mismatches + len(indels)):.4f}")
    print(f"mismatches={mismatches}")
    print(f"indel_events={len(indels)}")
    print(f"indel_bases={sum(len(i) for i in indels)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
