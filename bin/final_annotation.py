#!/usr/bin/env python3
"""Final annotation (CUR-09, D39).

The sample's last corrected BED (gene ends CUR-07, rRNA ends CUR-03,
short tRNAs CUR-08, tRNA rescue CUR-02 — whichever ran last — or MITOS2's
BED when none did) becomes <sample>.mitogenome.bed, next to the
mitogenome: MITOS2's origin calls (OH_*) are dropped, the rows are written
as BED6 sorted by start, then end, then name. Names keep the marks the
corrections gave them.

  final_annotation.py --bed s.gene_ends.bed --out-bed s.mitogenome.bed

Standard library only.
"""

import argparse
import sys
from typing import Optional


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bed", required=True)
    parser.add_argument("--out-bed", required=True)
    args = parser.parse_args(argv)

    rows: list[list[str]] = []
    with open(args.bed) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6 or not fields[1].isdigit():
                continue
            if fields[3].startswith("OH"):
                continue
            rows.append(fields[:6])
    rows.sort(key=lambda r: (int(r[1]), int(r[2]), r[3]))
    with open(args.out_bed, "w") as handle:
        for row in rows:
            handle.write("\t".join(row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
