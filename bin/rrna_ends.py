#!/usr/bin/env python3
"""rRNA ends (CUR-03, Magnan proposal §11.3 module 3, first part).

MITOS2 often splits an rRNA into pieces (rrnL-a/rrnL-b, rrnS_0/1/2) with
AT-rich gaps between them. The pieces of each rRNA are merged into one
feature. Each end of it is then set at the boundary of the neighbouring
tRNA when that tRNA is at most --max-gap bases away (or overlaps), with no
other gene in between; origin features (OH, OL) and a control region do
not count as genes. An end with no tRNA next to it keeps MITOS2's
coordinate and is flagged approximate in the name ("rrnS (5' end
approx.)"; on +, the low end is 5', on - the high end). In F192 the
profile-HMM ends fell about 30 bp short of the tRNA boundaries, and the
congener poly(A) site sat at the boundary (§8c). With --nhmmer (an
nhmmer --tblout of rRNA profiles, CUR-04), a free end is set at the
envelope of the best hit of that rRNA overlapping it, and named "approx.,
HMM" (§8c: rrnS 5' end from the envelope).

Outputs: --out-bed, the BED with the merged rRNAs (sorted by start), and
--report: rrna, pieces, MITOS2 span and new span (1-based), strand, and
what sets each end (a tRNA name, or "approximate").

  rrna_ends.py --bed in.bed --out-bed out.bed --report s.rrna_ends.tsv

Standard library only.
"""

import argparse
import re
import sys
from typing import NamedTuple, Optional

MAX_GAP = 300


class Feature(NamedTuple):
    seqid: str
    start: int
    end: int
    name: str
    score: str
    strand: str


def rrna_base(name: str) -> Optional[str]:
    m = re.match(r"(rrn[LS])(?:[-_][0-9ab]+)*$", name)
    return m.group(1) if m else None


def is_gene(name: str) -> bool:
    return not re.match(r"(OH|OL)(_\d+)?$|control", name)


def envelopes(path: Optional[str]) -> dict[str, list[tuple[float, int, int]]]:
    """rRNA name -> [(E-value, 0-based start, end)] of the nhmmer hits'
    envelopes."""
    hits: dict[str, list[tuple[float, int, int]]] = {}
    if not path:
        return {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < 13:
                continue
            e1, e2 = int(f[8]), int(f[9])
            hits.setdefault(f[2], []).append(
                (float(f[12]), min(e1, e2) - 1, max(e1, e2)))
    return hits


def read_bed(path: str) -> list[Feature]:
    rows: list[Feature] = []
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[1].isdigit() and f[2].isdigit():
                rows.append(Feature(f[0], int(f[1]), int(f[2]), f[3], f[4],
                                    f[5]))
    return rows


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bed", required=True)
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--max-gap", type=int, default=MAX_GAP)
    parser.add_argument("--nhmmer")
    args = parser.parse_args(argv)
    profiles = envelopes(args.nhmmer)

    features = read_bed(args.bed)
    pieces: dict[str, list[Feature]] = {}
    others: list[Feature] = []
    for f in features:
        base = rrna_base(f.name)
        if base:
            pieces.setdefault(base, []).append(f)
        else:
            others.append(f)
    genes = sorted((f for f in others if is_gene(f.name)),
                   key=lambda f: (f.start, f.end))

    merged: list[Feature] = []
    report: list[list[str]] = []
    for base in sorted(pieces):
        parts = pieces[base]
        start = min(p.start for p in parts)
        end = max(p.end for p in parts)
        strand = parts[0].strand
        left = [g for g in genes if g.start < start]
        right = [g for g in genes if g.end > end]
        left_gene = max(left, key=lambda g: g.end) if left else None
        right_gene = min(right, key=lambda g: g.start) if right else None
        new_start, new_end = start, end
        start_by = end_by = "approximate"
        if (left_gene and left_gene.name.startswith("trn")
                and start - left_gene.end <= args.max_gap):
            new_start, start_by = left_gene.end, left_gene.name
        if (right_gene and right_gene.name.startswith("trn")
                and right_gene.start - end <= args.max_gap):
            new_end, end_by = right_gene.start, right_gene.name
        # a free end from the best overlapping profile envelope (CUR-04)
        overlapping = sorted(h for h in profiles.get(base, [])
                             if h[1] < end and start < h[2])
        if overlapping:
            _, env_start, env_end = overlapping[0]   # lowest E-value
            if start_by == "approximate":
                new_start, start_by = env_start, "HMM envelope"
            if end_by == "approximate":
                new_end, end_by = env_end, "HMM envelope"
        low_is_5 = strand == "+"
        end5 = start_by if low_is_5 else end_by
        end3 = end_by if low_is_5 else start_by
        suffix = {"approximate": "", "HMM envelope": ", HMM"}
        free_ends = [(side, by) for side, by in (("5'", end5), ("3'", end3))
                     if by in suffix]
        if len(free_ends) == 2 and end5 == end3:
            notes = [f"5' and 3' ends approx.{suffix[end5]}"]
        else:
            notes = [f"{side} end approx.{suffix[by]}"
                     for side, by in free_ends]
        name = base + (f" ({'; '.join(notes)})" if notes else "")
        merged.append(Feature(parts[0].seqid, new_start, new_end, name,
                              parts[0].score, strand))
        report.append([base, str(len(parts)), str(start + 1), str(end),
                       str(new_start + 1), str(new_end), strand, start_by,
                       end_by])

    rows = sorted(others + merged, key=lambda f: (f.start, f.end, f.name))
    with open(args.out_bed, "w") as out:
        for f in rows:
            out.write(f"{f.seqid}\t{f.start}\t{f.end}\t{f.name}\t{f.score}\t"
                      f"{f.strand}\n")
    with open(args.report, "w") as out:
        out.write("rrna\tpieces\tmitos2_start\tmitos2_end\tstart\tend\t"
                  "strand\tstart_end\tend_end\n")
        for r in report:
            out.write("\t".join(r) + "\n")
    print(f"{len(merged)} rRNA(s) merged from "
          f"{sum(len(p) for p in pieces.values())} piece(s)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
