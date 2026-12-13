#!/usr/bin/env python3
"""Nuclear flanks of the reads that carry a mito-like segment (NUM-05).

From the reads mapped to the doubled final mitogenome (NUM-02): a read
whose alignments cover at least 300 read bases in all, and which is not
an mt-identity read (identity over all its alignments >= --min-identity)
with fewer than 500 aligned bases, gives a flank on each side of its
outermost alignments that is at least 300 bp long:

  L  read start to the first aligned base; junction at the left
     alignment's low end on the mitogenome (+), or high end (-)
  R  last aligned base to read end; junction at the right alignment's
     high end (+), or low end (-)

Per flank: id (`<read>|L`, `<read>|R`), the edge alignment's strand, the
junction position (folded, 1-based), the read's identity over all its
alignments (matches / block length), its aligned read bases, and the
read's Dorado/MinKNOW header tags ch (channel), st (start time), du
(duration, s), pi (parent of a split read), empty when absent (NUM-07).

  numt_flanks.py --fasta mito.fa --paf reads_vs_doubled.paf \\
      --min-identity 0.95 --reads reads.fastq.gz [...] \\
      --out-tsv s.flanks.tsv --out-fasta s.flanks.fa

Both outputs sorted by flank id. Standard library only.
"""

import argparse
import gzip
from typing import IO, Iterator

from numt_classes import Alignment, alignments_by_read, mito_length

MIN_ALIGNED = 300
MT_MIN_ALIGNED = 500
MIN_FLANK = 300
TAGS = {"ch": "channel", "st": "start_time", "du": "duration",
        "pi": "parent"}
COLUMNS = ["flank", "read", "read_length", "side", "flank_length",
           "mito_strand",
           "mito_junction", "read_identity", "mito_aligned", "channel",
           "start_time", "duration", "parent"]


def open_text(path: str) -> IO[str]:
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path)


def read_fastq(path: str) -> Iterator[tuple[str, str]]:
    """(header without '@', sequence) of each record."""
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().strip()
            handle.readline()
            handle.readline()
            yield header[1:].rstrip("\n"), sequence


def header_tags(header: str) -> dict[str, str]:
    """The ch, st, du, pi tags (SAM style, `ch:i:96`) of a read header."""
    found = {}
    for token in header.split()[1:]:
        parts = token.split(":", 2)
        if len(parts) == 3 and parts[0] in TAGS:
            found[TAGS[parts[0]]] = parts[2]
    return found


def flank_plan(alns: list[Alignment], length: int, min_identity: float
               ) -> list[tuple[str, int, int, str, int, float, int]]:
    """(side, read start, read end, strand, junction 0-based, identity,
    aligned bases) of the flanks of one read; [] when none."""
    matches = sum(a.matches for a in alns)
    block = sum(a.block for a in alns)
    identity = matches / block if block else 0.0
    aligned = sum(a.qend - a.qstart for a in alns)
    if aligned < MIN_ALIGNED or (identity >= min_identity
                                 and aligned < MT_MIN_ALIGNED):
        return []
    left = min(alns, key=lambda a: (a.qstart, a.qend))
    right = max(alns, key=lambda a: (a.qend, a.qstart))
    qlen = alns[0].qlen
    flanks = []
    if left.qstart >= MIN_FLANK:
        junction = left.tstart if left.strand == "+" else left.tend - 1
        flanks.append(("L", 0, left.qstart, left.strand, junction % length,
                       identity, aligned))
    if qlen - right.qend >= MIN_FLANK:
        junction = right.tend - 1 if right.strand == "+" else right.tstart
        flanks.append(("R", right.qend, qlen, right.strand,
                       junction % length, identity, aligned))
    return flanks


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--min-identity", type=float, required=True)
    parser.add_argument("--reads", nargs="+", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-fasta", required=True)
    args = parser.parse_args()

    length = mito_length(args.fasta)
    plans = {}
    for read, alns in alignments_by_read(args.paf).items():
        plan = flank_plan(alns, length, args.min_identity)
        if plan:
            plans[read] = plan

    rows = []
    for path in args.reads:
        for header, sequence in read_fastq(path):
            read = header.split()[0]
            if read not in plans:
                continue
            tags = header_tags(header)
            for side, start, end, strand, junction, identity, aligned \
                    in plans.pop(read):
                rows.append(([
                    f"{read}|{side}", read, len(sequence), side,
                    end - start, strand,
                    junction + 1, f"{identity:.4f}", aligned,
                    tags.get("channel", ""), tags.get("start_time", ""),
                    tags.get("duration", ""), tags.get("parent", "")],
                    sequence[start:end]))
    rows.sort(key=lambda r: r[0][0])
    with open(args.out_tsv, "w") as tsv, open(args.out_fasta, "w") as fasta:
        tsv.write("\t".join(COLUMNS) + "\n")
        for row, sequence in rows:
            tsv.write("\t".join(str(x) for x in row) + "\n")
            fasta.write(f">{row[0]}\n{sequence}\n")


if __name__ == "__main__":
    main()
