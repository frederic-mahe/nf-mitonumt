#!/usr/bin/env python3
"""NUMT landscape: NUMT and mtDNA depth per region (NUM-03, D37).

From the reads mapped to the doubled final mitogenome (NUM-02) and their
classes: the depth of the `mt` reads (all their alignments) and of the
`numt_like` reads (their alignments below --min-identity with a block of
at least 100) is folded onto the circle. Per region: mean mt depth, mean
NUMT depth, their ratio (empty when no mt depth) and the median identity
of the NUMT alignments centred in it.

Regions: a first row `all` (the whole mitogenome); with --bed, the genes
of the final annotation, pieces merged by name (the name up to the first
`(`, `-` or `_`: cox3-a + cox3-b, `rrnS (5' end approx.)`), tRNAs and
origins (OH, OL) without a row; and `noncoding`, the longest stretch no
gene or tRNA covers (origins ignored; it may wrap around position 1).
The final annotation's `control_region` (CUR-09) is ignored like the
origins: the non-coding stretch then covers it.
Rows after `all` are sorted by start. Positions are 1-based.

  numt_landscape.py --fasta mito.fa --paf reads_vs_doubled.paf \\
      --classes s.read_classes.tsv --min-identity 0.95 [--bed curated.bed] \\
      --out s.numt_landscape.tsv

Standard library only.
"""

import argparse
import statistics
from typing import Optional

from numt_classes import mito_length, read_classes, read_paf

NUMT_MIN_ALIGNMENT = 100
COLUMNS = ["region", "start", "end", "mt_depth", "numt_depth", "ratio",
           "median_numt_identity"]


def folded_spans(tstart: int, tend: int, length: int
                 ) -> list[tuple[int, int]]:
    """[tstart, tend) on the doubled sequence as spans on the circle."""
    if tend - tstart >= length:
        return [(0, length)]
    start, end = tstart % length, tstart % length + (tend - tstart)
    if end <= length:
        return [(start, end)]
    return [(start, length), (0, end - length)]


def add_depth(diff: list[int], tstart: int, tend: int, length: int) -> None:
    for start, end in folded_spans(tstart, tend, length):
        diff[start] += 1
        diff[end] -= 1


def to_depth(diff: list[int], length: int) -> list[int]:
    depth = []
    running = 0
    for i in range(length):
        running += diff[i]
        depth.append(running)
    return depth


def depths(paf: str, classes: dict[str, str], length: int,
           min_identity: float
           ) -> tuple[list[int], list[int], dict[int, list[float]]]:
    """Folded mt depth, NUMT depth, and NUMT identities by centre."""
    mt_diff = [0] * (length + 1)
    numt_diff = [0] * (length + 1)
    identities: dict[int, list[float]] = {}
    for aln in read_paf(paf):
        kind = classes.get(aln.read)
        if kind == "mt":
            add_depth(mt_diff, aln.tstart, aln.tend, length)
        elif (kind == "numt_like" and aln.identity < min_identity
              and aln.block >= NUMT_MIN_ALIGNMENT):
            add_depth(numt_diff, aln.tstart, aln.tend, length)
            centre = ((aln.tstart + aln.tend) // 2) % length
            identities.setdefault(centre, []).append(aln.identity)
    return (to_depth(mt_diff, length), to_depth(numt_diff, length),
            identities)


def region_name(name: str) -> str:
    base = name.split("(")[0].strip()
    for sep in ("-", "_"):
        base = base.split(sep)[0]
    return base


def read_regions(bed: str, length: int
                 ) -> list[tuple[str, int, int]]:
    """(name, 0-based start, end) of the genes, merged by name, plus the
    noncoding stretch; end may exceed length when it wraps."""
    genes: dict[str, list[int]] = {}
    covered = [False] * length
    with open(bed) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or line.startswith(("#", "track")):
                continue
            start, end = int(fields[1]), int(fields[2])
            name = region_name(fields[3])
            if name.startswith(("OH", "OL")) \
                    or fields[3].startswith("control_region"):
                continue
            for i in range(start, min(end, length)):
                covered[i] = True
            if name.startswith("trn"):
                continue
            span = genes.setdefault(name, [start, end])
            span[0] = min(span[0], start)
            span[1] = max(span[1], end)
    regions = [(name, s, e) for name, (s, e) in genes.items()]
    gap = longest_gap(covered)
    if gap is not None:
        regions.append(("noncoding", gap[0], gap[1]))
    return sorted(regions, key=lambda r: (r[1], r[0]))


def longest_gap(covered: list[bool]) -> Optional[tuple[int, int]]:
    """Longest run of uncovered positions on the circle, as (start, end)
    with end possibly past the length (wrapping); None when none."""
    length = len(covered)
    if all(covered):
        return None
    if not any(covered):
        return (0, length)
    # start scanning just after a covered position, so no run is cut
    first = covered.index(True)
    best: Optional[tuple[int, int]] = None
    run_start: Optional[int] = None
    for k in range(first + 1, first + length + 1):
        i = k % length
        if not covered[i]:
            if run_start is None:
                run_start = k
        elif run_start is not None:
            if best is None or k - run_start > best[1] - best[0]:
                best = (run_start, k)
            run_start = None
    assert best is not None
    start = best[0] % length
    return (start, start + best[1] - best[0])


def mean_over(values: list[int], start: int, end: int) -> float:
    length = len(values)
    span = [values[i % length] for i in range(start, end)]
    return sum(span) / len(span) if span else 0.0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--classes", required=True)
    parser.add_argument("--min-identity", type=float, required=True)
    parser.add_argument("--bed")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    length = mito_length(args.fasta)
    mt, numt, identities = depths(args.paf, read_classes(args.classes),
                                  length, args.min_identity)
    regions = [("all", 0, length)]
    if args.bed:
        regions += read_regions(args.bed, length)
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for name, start, end in regions:
            mt_mean = mean_over(mt, start, end)
            numt_mean = mean_over(numt, start, end)
            ids = [x for i in range(start, end)
                   for x in identities.get(i % length, [])]
            row = [name, start + 1, (end - 1) % length + 1,
                   f"{mt_mean:.2f}", f"{numt_mean:.2f}",
                   f"{numt_mean / mt_mean:.3f}" if mt_mean else "",
                   f"{statistics.median(ids):.3f}" if ids else ""]
            out.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
