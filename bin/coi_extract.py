#!/usr/bin/env python3
"""The marker amplicon and primer sites of each spanning read (COI-03).

The reads mapped to the doubled final mitogenome (NUM-02, with the cs
tag): a read whose alignment covers both primer sites (COI-02), on
either copy, is used, through its first such alignment in the sorted
PAF. Walking the cs tag gives, for each mitogenome position, the read
bases aligned to it (none for a deletion; an insertion goes with the
position before it), on the mitogenome's strand (a minus-strand read is
reverse-complemented). The amplicon is the read bases of the positions
between the sites.

Per primer: mismatches at its site, comparing the read with the primer
itself (IUPAC codes, the reverse primer reverse-complemented): a
substituted or deleted position counts one, each inserted base one; and
the distance, in primer positions, of the mismatch closest to the
primer's 3' end (the site's high end for the forward primer, its low end
for the reverse one on this strand), empty when none.

  coi_extract.py --fasta mito.fa --region s.coi_region.tsv \\
      --primers primers.fa --paf reads_vs_doubled.paf \\
      --reads reads.fastq.gz [...] --out-tsv s.coi_reads.tsv \\
      --out-fasta s.coi_reads.fa

Both outputs sorted by read. Standard library only.
"""

import argparse
import re
from typing import Optional

from coi_region import matches, read_primers, revcomp
from numt_classes import Alignment, mito_length, read_paf
from numt_flanks import read_fastq

COLUMNS = ["read", "strand", "amplicon_length", "forward_mismatches",
           "forward_3prime_distance", "reverse_mismatches",
           "reverse_3prime_distance"]
CS_OP = re.compile(r"(:\d+|\*[a-z][a-z]|[+-][a-z]+|~[a-z]{2}\d+[a-z]{2})")


def read_region(path: str) -> dict[str, tuple[int, int]]:
    """feature -> (0-based start, end) of the found features."""
    found = {}
    with open(path) as handle:
        columns = next(handle).rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(columns, line.rstrip("\n").split("\t")))
            if row["status"] == "found":
                found[row["feature"]] = (int(row["start"]) - 1,
                                         int(row["end"]))
    return found


def query_per_target(aln: Alignment) -> list[tuple[int, int]]:
    """For each target position of the alignment, the [start, end) of the
    query bases (oriented to the target's strand) that go with it."""
    q = aln.qlen - aln.qend if aln.strand == "-" else aln.qstart
    spans: list[tuple[int, int]] = []
    for op in CS_OP.findall(aln.tags.get("cs", "")):
        if op[0] == ":":
            for _ in range(int(op[1:])):
                spans.append((q, q + 1))
                q += 1
        elif op[0] == "*":
            spans.append((q, q + 1))
            q += 1
        elif op[0] == "+":
            n = len(op) - 1
            if spans:
                start, end = spans[-1]
                spans[-1] = (start, end + n)
            q += n
        elif op[0] == "-":
            spans.extend((q, q) for _ in range(len(op) - 1))
    return spans


def primer_mismatches(primer: str, read: str, spans: list[tuple[int, int]],
                      three_prime_high: bool) -> tuple[int, Optional[int]]:
    """Mismatches of the read at a primer site, and the distance of the
    closest one to the primer's 3' end."""
    count = 0
    distances = []
    last = len(primer) - 1
    for j, (start, end) in enumerate(spans):
        bases = read[start:end]
        wrong = 0 if bases and matches(primer[j], bases[0]) else 1
        wrong += max(0, len(bases) - 1)
        if wrong:
            count += wrong
            distances.append(last - j if three_prime_high else j)
    return count, (min(distances) if distances else None)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--region", required=True)
    parser.add_argument("--primers", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--reads", nargs="+", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-fasta", required=True)
    args = parser.parse_args()

    length = mito_length(args.fasta)
    region = read_region(args.region)
    (_, fwd), (_, rev) = read_primers(args.primers)
    rev_site = revcomp(rev)
    if "amplicon" not in region:
        with open(args.out_tsv, "w") as tsv:
            tsv.write("\t".join(COLUMNS) + "\n")
        with open(args.out_fasta, "w"):
            pass
        return
    f_start = region["forward"][0]
    r_start = region["reverse"][0]
    span = (r_start + len(rev) - f_start) % length

    chosen: dict[str, tuple[Alignment, int]] = {}
    for aln in read_paf(args.paf):
        if aln.read in chosen:
            continue
        for begin in (f_start, f_start + length):
            if aln.tstart <= begin and begin + span <= aln.tend:
                chosen[aln.read] = (aln, begin)
                break

    rows = []
    for path in args.reads:
        for header, sequence in read_fastq(path):
            read = header.split()[0]
            if read not in chosen:
                continue
            aln, begin = chosen.pop(read)
            oriented = revcomp(sequence) if aln.strand == "-" else sequence
            spans = query_per_target(aln)
            offset = begin - aln.tstart
            fwd_spans = spans[offset:offset + len(fwd)]
            rev_from = offset + span - len(rev)
            rev_spans = spans[rev_from:rev_from + len(rev)]
            inner = spans[offset + len(fwd):rev_from]
            amplicon = "".join(oriented[s:e] for s, e in inner)
            f_n, f_d = primer_mismatches(fwd, oriented, fwd_spans, True)
            r_n, r_d = primer_mismatches(rev_site, oriented, rev_spans,
                                         False)
            rows.append(([read, aln.strand, len(amplicon), f_n,
                          "" if f_d is None else f_d, r_n,
                          "" if r_d is None else r_d], amplicon))
    rows.sort(key=lambda r: r[0][0])
    with open(args.out_tsv, "w") as tsv, open(args.out_fasta, "w") as fasta:
        tsv.write("\t".join(COLUMNS) + "\n")
        for row, amplicon in rows:
            tsv.write("\t".join(str(x) for x in row) + "\n")
            fasta.write(f">{row[0]}\n{amplicon}\n")


if __name__ == "__main__":
    main()
