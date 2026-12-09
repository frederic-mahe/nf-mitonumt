#!/usr/bin/env python3
"""Haploid nuclear depth on the congener genome (NUM-08, D37).

The filtered reads are mapped to --nuclear_reference (PAF). The reads
with a mito alignment (listed in the read-classes table, NUM-02) are
left out; the others' primary and supplementary alignments (secondary
ones dropped) with MAPQ >= 20 add their aligned bases to the 100 kb
windows they cover. Windows: the full windows of the contigs of at least
1 Mb, or of every contig when none is that long; a window overlapping
the masked mito copy (NUM-04) is left out. The median window depth is d,
the haploid nuclear depth (COI-05), given with the quartiles.

  nuclear_depth.py --reference ref.fa.gz --paf reads_vs_ref.paf \\
      --classes s.read_classes.tsv --mask s.reference_mito_copy.tsv \\
      --out s.nuclear_depth.tsv

Standard library only.
"""

import argparse
import statistics

from mito_copy_mask import overlaps, read_mask
from numt_classes import read_classes, read_paf
from numt_flanks import open_text

WINDOW = 100_000
MIN_CONTIG = 1_000_000
MIN_MAPQ = 20
COLUMNS = ["windows", "window_size", "contigs", "median", "q1", "q3"]


def contig_lengths(path: str) -> dict[str, int]:
    lengths: dict[str, int] = {}
    name = None
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--reference", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--classes", required=True)
    parser.add_argument("--mask", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    lengths = contig_lengths(args.reference)
    long_contigs = [c for c, n in lengths.items() if n >= MIN_CONTIG]
    used = long_contigs or list(lengths)
    mito_reads = read_classes(args.classes)
    masked = read_mask(args.mask)

    bases: dict[tuple[str, int], int] = {}
    for aln in read_paf(args.paf):
        if aln.read in mito_reads or aln.mapq < MIN_MAPQ:
            continue
        for w in range(aln.tstart // WINDOW, (aln.tend - 1) // WINDOW + 1):
            low = max(aln.tstart, w * WINDOW)
            high = min(aln.tend, (w + 1) * WINDOW)
            key = (aln.target, w)
            bases[key] = bases.get(key, 0) + high - low

    depths = []
    for contig in used:
        for w in range(lengths[contig] // WINDOW):
            if overlaps(contig, w * WINDOW, (w + 1) * WINDOW, masked):
                continue
            depths.append(bases.get((contig, w), 0) / WINDOW)

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        if not depths:
            out.write(f"0\t{WINDOW}\t\t\t\t\n")
            return
        median = statistics.median(depths)
        if len(depths) >= 2:
            q1, _, q3 = statistics.quantiles(depths, n=4)
        else:
            q1 = q3 = median
        label = f">={MIN_CONTIG // 1_000_000}Mb" if long_contigs else "all"
        out.write(f"{len(depths)}\t{WINDOW}\t{label}\t{median:.2f}\t"
                  f"{q1:.2f}\t{q3:.2f}\n")


if __name__ == "__main__":
    main()
