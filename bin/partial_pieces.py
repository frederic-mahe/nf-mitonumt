#!/usr/bin/env python3
"""Partial result of a sample whose selection found no mitogenome (ASM-12).

When no contig passes the mito-contig selection (ASM-02), the sample
fails; this script publishes what the draft holds. The pieces are the
draft's contigs carrying at least one PCG (DIAMOND hits on the bait
proteins), most PCGs first, then longer, then by name. For each piece the
report gives its length, circular mark, PCG count and names, and the mean
read depth over its first and last --end bp. The links table counts, per
pair of piece ends, the reads aligned within --link-distance bp of both
ends: the two mates of a pair (NAME/1, NAME/2) count once, and so does a
long read split across two pieces. In a pool (ASM-06) each assembler gives
its own copy of the pieces and a read lands on either copy, so links are
counted only between pieces of the same assembler (the ASSEMBLER: prefix;
a draft without prefixes is one assembler). A pair of ends with reads says the
pieces meet there; the gap between them may hold sequence no read covers
(D. braunsi: two AT-rich dropouts).

The summary row has the sample summary's columns (RPT-01): source is
`partial`, pcgs the distinct PCGs over the pieces, the rest empty.

  partial_pieces.py --sample s --fasta draft.fa --hits draft.diamond.tsv \\
      --paf reads_vs_draft.paf --out-fasta s.partial.fasta \\
      --report s.partial.tsv --links s.partial_links.tsv \\
      --summary s.summary.tsv

Standard library only.
"""

import argparse
import collections
import re
import sys
from typing import Optional

from sample_summary import COLUMNS
from select_mito_contig import is_circular, pcgs_per_contig, read_fasta

REPORT = ["contig", "length", "circular", "pcgs", "genes", "depth_start",
          "depth_end"]
LINKS = ["contig_a", "end_a", "contig_b", "end_b", "reads"]
MATE = re.compile(r"/[12]$")

End = tuple[str, str]   # contig, 'start' or 'end'


def assembler(contig: str) -> str:
    """The pool's ASSEMBLER: prefix of a contig name ('' without one)."""
    return contig.split(":", 1)[0] if ":" in contig else ""


def near_end(tstart: int, tend: int, length: int,
             distance: int) -> Optional[str]:
    """'start' or 'end' when the alignment lies within distance bp of that
    end of its contig (the closer one if both), else None."""
    to_start = tstart
    to_end = length - tend
    if min(to_start, to_end) > distance:
        return None
    return "start" if to_start <= to_end else "end"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sample", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--hits", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--out-fasta", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--links", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--end", type=int, default=100)
    parser.add_argument("--link-distance", type=int, default=1000)
    args = parser.parse_args(argv)

    genes = pcgs_per_contig(args.hits)
    pieces = sorted((c for c in read_fasta(args.fasta) if genes.get(c.name)),
                    key=lambda c: (-len(genes[c.name]), -len(c.sequence),
                                   c.name))
    lengths = {c.name: len(c.sequence) for c in pieces}

    depth = {name: [0] * length for name, length in lengths.items()}
    reads: dict[str, set[End]] = collections.defaultdict(set)
    with open(args.paf) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12 or fields[5] not in lengths:
                continue
            name = fields[5]
            tstart, tend = int(fields[7]), int(fields[8])
            cover = depth[name]
            for i in range(max(0, tstart), min(tend, len(cover))):
                cover[i] += 1
            side = near_end(tstart, tend, lengths[name], args.link_distance)
            if side:
                reads[MATE.sub("", fields[0])].add((name, side))

    links: collections.Counter = collections.Counter()
    for ends in reads.values():
        contigs = {contig for contig, _ in ends}
        if len(contigs) < 2:
            continue
        for a in ends:
            for b in ends:
                if (a < b and a[0] != b[0]
                        and assembler(a[0]) == assembler(b[0])):
                    links[(a, b)] += 1

    with open(args.out_fasta, "w") as out:
        for c in pieces:
            out.write(f">{c.header}\n")
            for i in range(0, len(c.sequence), 60):
                out.write(c.sequence[i:i + 60] + "\n")

    def mean(values: list[int]) -> str:
        return f"{sum(values) / len(values):.1f}" if values else "0.0"

    with open(args.report, "w") as out:
        out.write("\t".join(REPORT) + "\n")
        for c in pieces:
            cover = depth[c.name]
            out.write(f"{c.name}\t{len(c.sequence)}\t"
                      f"{'yes' if is_circular(c.header) else 'no'}\t"
                      f"{len(genes[c.name])}\t"
                      f"{','.join(sorted(genes[c.name]))}\t"
                      f"{mean(cover[:args.end])}\t"
                      f"{mean(cover[-args.end:])}\n")

    with open(args.links, "w") as out:
        out.write("\t".join(LINKS) + "\n")
        for (a, b), n in sorted(links.items(), key=lambda kv: (-kv[1], kv[0])):
            out.write(f"{a[0]}\t{a[1]}\t{b[0]}\t{b[1]}\t{n}\n")

    row = dict.fromkeys(COLUMNS, "")
    row.update(sample=args.sample, source="partial",
               pcgs=str(len(set().union(*(genes[c.name] for c in pieces)))))
    with open(args.summary, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        out.write("\t".join(row[c] for c in COLUMNS) + "\n")

    print(f"{args.sample}: no mitogenome; {len(pieces)} pieces with PCGs, "
          f"{sum(links.values())} read links between piece ends",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
