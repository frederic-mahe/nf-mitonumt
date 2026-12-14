#!/usr/bin/env python3
"""Final annotation (CUR-09, D39).

The sample's last corrected BED (gene ends CUR-07, rRNA ends CUR-03,
short tRNAs CUR-08, tRNA rescue CUR-02 — whichever ran last — or MITOS2's
BED when none did) becomes <sample>.mitogenome.bed, next to the
mitogenome: MITOS2's origin calls (OH_*) are dropped, and a
`control_region` row (score 0, strand .) covers the longest stretch no
gene, rRNA or tRNA covers (origins ignored), as the NUMT landscape finds
it (NUM-03); a stretch that wraps around position 1 is written as two
rows. The rows are written as BED6 sorted by start, then end, then name;
names keep the marks the corrections gave them.

  final_annotation.py --fasta s.mitogenome.fa --bed s.gene_ends.bed \\
      --out-bed s.mitogenome.bed

Standard library only.
"""

import argparse
import sys
from typing import Optional

from numt_classes import mito_length
from numt_landscape import longest_gap

CONTROL = "control_region"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--out-bed", required=True)
    args = parser.parse_args(argv)

    length = mito_length(args.fasta)
    rows: list[list[str]] = []
    covered = [False] * length
    with open(args.bed) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6 or not fields[1].isdigit():
                continue
            if fields[3].startswith("OH"):
                continue
            if not fields[3].startswith(("OL", CONTROL)):
                for i in range(int(fields[1]), min(int(fields[2]), length)):
                    covered[i] = True
            rows.append(fields[:6])
    seqid = rows[0][0] if rows else "mitogenome"
    gap = longest_gap(covered)
    if gap is not None and not any(r[3] == CONTROL for r in rows):
        start, end = gap
        spans = ([(start, end)] if end <= length
                 else [(0, end - length), (start, length)])
        rows += [[seqid, str(s), str(e), CONTROL, "0", "."]
                 for s, e in spans]
    rows.sort(key=lambda r: (int(r[1]), int(r[2]), r[3]))
    with open(args.out_bed, "w") as handle:
        for row in rows:
            handle.write("\t".join(row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
