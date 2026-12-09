#!/usr/bin/env python3
"""Read classes against the final mitogenome (NUM-02, D37).

The sample's filtered reads are mapped to the final mitogenome doubled end
to end (POL-04), so reads across the junction align whole. Per read, the
alignment with the longest block (ties: more matches, then the first in
the sorted PAF) gives its class; identity = matches / block length:

  mt         identity >= --min-identity (the platform's
             polish_min_identity) and block >= 500
  numt_like  identity below it and block >= 300
  other      anything else

  numt_classes.py --fasta mito.fa --paf reads_vs_doubled.paf \\
      --min-identity 0.95 --out s.read_classes.tsv

Target positions are folded onto the circle, 1-based. Rows sorted by
read. The PAF helpers here are shared by the other NUM scripts.
Standard library only.
"""

import argparse
import sys
from typing import Iterator, NamedTuple

from select_mito_contig import read_fasta

MT_MIN_BLOCK = 500
NUMT_MIN_BLOCK = 300
COLUMNS = ["read", "read_length", "query_span", "identity", "block_length",
           "target_start", "target_end", "class"]


class Alignment(NamedTuple):
    read: str
    qlen: int
    qstart: int
    qend: int
    strand: str
    target: str
    tlen: int
    tstart: int
    tend: int
    matches: int
    block: int
    mapq: int
    tags: dict[str, str]

    @property
    def identity(self) -> float:
        return self.matches / self.block if self.block else 0.0


def parse_paf_line(line: str) -> Alignment:
    fields = line.rstrip("\n").split("\t")
    tags = {}
    for tag in fields[12:]:
        parts = tag.split(":", 2)
        if len(parts) == 3:
            tags[parts[0]] = parts[2]
    return Alignment(fields[0], int(fields[1]), int(fields[2]),
                     int(fields[3]), fields[4], fields[5], int(fields[6]),
                     int(fields[7]), int(fields[8]), int(fields[9]),
                     int(fields[10]), int(fields[11]), tags)


def read_paf(path: str) -> Iterator[Alignment]:
    """Every alignment of a PAF file, secondary ones left out."""
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            aln = parse_paf_line(line)
            if aln.tags.get("tp") == "S":
                continue
            yield aln


def alignments_by_read(path: str) -> dict[str, list[Alignment]]:
    by_read: dict[str, list[Alignment]] = {}
    for aln in read_paf(path):
        by_read.setdefault(aln.read, []).append(aln)
    return by_read


def mito_length(path: str) -> int:
    contigs = read_fasta(path)
    if len(contigs) != 1:
        sys.exit(f"{path}: expected one sequence, got {len(contigs)}")
    return len(contigs[0].sequence)


def best_alignment(alns: list[Alignment]) -> Alignment:
    """Longest block, then more matches, then the first one."""
    best = alns[0]
    for aln in alns[1:]:
        if (aln.block, aln.matches) > (best.block, best.matches):
            best = aln
    return best


def classify(aln: Alignment, min_identity: float) -> str:
    if aln.identity >= min_identity and aln.block >= MT_MIN_BLOCK:
        return "mt"
    if aln.identity < min_identity and aln.block >= NUMT_MIN_BLOCK:
        return "numt_like"
    return "other"


def read_classes(path: str) -> dict[str, str]:
    """read -> class, from a published read-classes table."""
    classes = {}
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) == len(COLUMNS):
                classes[fields[0]] = fields[-1]
    return classes


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--min-identity", type=float, required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    length = mito_length(args.fasta)
    by_read = alignments_by_read(args.paf)
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for read in sorted(by_read):
            aln = best_alignment(by_read[read])
            row = [read, aln.qlen, aln.qend - aln.qstart,
                   f"{aln.identity:.4f}", aln.block,
                   aln.tstart % length + 1, (aln.tend - 1) % length + 1,
                   classify(aln, args.min_identity)]
            out.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
