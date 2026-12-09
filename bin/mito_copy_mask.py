#!/usr/bin/env python3
"""The mito copy of the congener genome, and its NUMTs (NUM-04, D37).

The final mitogenome is mapped onto --nuclear_reference (PAF). A region
is a run of alignments on one contig less than a mitogenome length apart
(a copy whose start differs aligns in two pieces). Of the regions whose
alignments cover at least 50% of the mitogenome, the one with the most
matched bases is the mito copy, whatever its identity: a congener's own
mitogenome differs from the sample's (M25 vs D. orientalis: 85%;
developer, 2026-12-09). Its alignments are the masked intervals, left
out of the junctions (NUM-06) and of the nuclear depth (NUM-08).

The BLAST dc-megablast hits of the mitogenome against the reference
(tabular, the 12 standard columns) lose those overlapping a masked
interval: the rest are the reference's NUMTs (NUM-06 `in_reference`).

  mito_copy_mask.py --fasta mito.fa --paf mito_vs_ref.paf \\
      --blast mito_vs_ref.blast.tsv --out-mask s.reference_mito_copy.tsv \\
      --out-numts s.reference_numts.tsv

Masked intervals: 1-based, sorted by contig and start. Hits sorted by
contig, lower subject coordinate, query start. Standard library only.
"""

import argparse

from numt_classes import mito_length, read_paf

MIN_FRACTION = 0.5
MASK_COLUMNS = ["contig", "start", "end", "identity"]
BLAST_COLUMNS = ["qseqid", "sseqid", "pident", "length", "mismatch",
                 "gapopen", "qstart", "qend", "sstart", "send", "evalue",
                 "bitscore"]

Interval = tuple[str, int, int]


def covered(spans: list[tuple[int, int]]) -> int:
    total = 0
    reach = -1
    for start, end in sorted(spans):
        start = max(start, reach)
        if end > start:
            total += end - start
        reach = max(reach, end)
    return total


def mito_copies(paf: str, length: int
                ) -> list[tuple[str, int, int, float]]:
    """(contig, 0-based start, end, identity) of the masked alignments:
    those of the region chosen as the mito copy (none when no region
    covers MIN_FRACTION of the mitogenome)."""
    by_contig: dict[str, list] = {}
    for aln in read_paf(paf):
        by_contig.setdefault(aln.target, []).append(aln)
    best = None
    for contig in sorted(by_contig):
        alns = sorted(by_contig[contig], key=lambda a: (a.tstart, a.tend))
        regions = [[alns[0]]]
        for aln in alns[1:]:
            if aln.tstart - max(a.tend for a in regions[-1]) <= length:
                regions[-1].append(aln)
            else:
                regions.append([aln])
        for region in regions:
            spans = [(a.qstart, a.qend) for a in region]
            if covered(spans) < MIN_FRACTION * length:
                continue
            matched = sum(a.matches for a in region)
            if best is None or matched > best[0]:
                best = (matched, contig, region)
    if best is None:
        return []
    return sorted((best[1], a.tstart, a.tend, a.identity) for a in best[2])


def overlaps(contig: str, start: int, end: int,
             intervals: list[tuple[str, int, int, float]]) -> bool:
    """[start, end), 0-based, against the masked intervals."""
    return any(c == contig and start < e and s < end
               for c, s, e, _ in intervals)


def read_mask(path: str) -> list[tuple[str, int, int, float]]:
    """Masked intervals from a published table, back to 0-based."""
    intervals = []
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) == len(MASK_COLUMNS):
                intervals.append((fields[0], int(fields[1]) - 1,
                                  int(fields[2]), float(fields[3])))
    return intervals


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--blast", required=True)
    parser.add_argument("--out-mask", required=True)
    parser.add_argument("--out-numts", required=True)
    args = parser.parse_args()

    masked = mito_copies(args.paf, mito_length(args.fasta))
    with open(args.out_mask, "w") as out:
        out.write("\t".join(MASK_COLUMNS) + "\n")
        for contig, start, end, identity in masked:
            out.write(f"{contig}\t{start + 1}\t{end}\t{identity:.3f}\n")

    hits = []
    with open(args.blast) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(BLAST_COLUMNS):
                continue
            low, high = sorted((int(fields[8]), int(fields[9])))
            if not overlaps(fields[1], low - 1, high, masked):
                hits.append(((fields[1], low, int(fields[6])), fields))
    with open(args.out_numts, "w") as out:
        out.write("\t".join(BLAST_COLUMNS) + "\n")
        for _, fields in sorted(hits, key=lambda h: h[0]):
            out.write("\t".join(fields[:len(BLAST_COLUMNS)]) + "\n")


if __name__ == "__main__":
    main()
