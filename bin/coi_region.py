#!/usr/bin/env python3
"""The marker region on the final mitogenome, from a primer pair (COI-02).

--primers holds two primers, forward then reverse, 5'->3', IUPAC codes
allowed (inosine written N). The forward primer is searched on the plus
strand, the reverse primer's reverse complement too, on the circle; at
each, the best match (fewest mismatches, IUPAC-aware, no indels; ties:
the lowest position) with at most 3 mismatches. The amplicon is the
sequence between the two sites, primers excluded; it may wrap around
position 1.

Table rows: forward, reverse, amplicon; positions 1-based; status found
or not_found (then the positions are empty, the amplicon not_found and
the amplicon FASTA empty: the COI module stops for that sample).

  coi_region.py --fasta mito.fa --primers primers.fa --sample s1 \\
      --out-tsv s1.coi_region.tsv --out-fasta s1.coi_amplicon.fa

Standard library only.
"""

import argparse
import sys
from typing import Optional

from select_mito_contig import read_fasta

MAX_MISMATCHES = 3
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG",
         "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
         "I": "ACGT"}
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "R": "Y",
              "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K", "B": "V",
              "V": "B", "D": "H", "H": "D", "N": "N", "I": "N"}
COLUMNS = ["feature", "name", "start", "end", "strand", "mismatches",
           "status"]


def revcomp(seq: str) -> str:
    return "".join(COMPLEMENT.get(b, "N") for b in reversed(seq.upper()))


def matches(code: str, base: str) -> bool:
    return base.upper() in IUPAC.get(code.upper(), "")


def mismatches(primer: str, site: str) -> int:
    return sum(not matches(p, b) for p, b in zip(primer, site))


def best_site(primer: str, sequence: str) -> Optional[tuple[int, int]]:
    """(0-based start, mismatches) of the best match on the circle."""
    length = len(sequence)
    circle = sequence + sequence[:len(primer)]
    best: Optional[tuple[int, int]] = None
    for start in range(length):
        n = mismatches(primer, circle[start:start + len(primer)])
        if n <= MAX_MISMATCHES and (best is None or n < best[1]):
            best = (start, n)
            if n == 0:
                break
    return best


def read_primers(path: str) -> list[tuple[str, str]]:
    primers = [(c.name, c.sequence.upper()) for c in read_fasta(path)]
    if len(primers) != 2:
        sys.exit(f"{path}: expected two primers, got {len(primers)}")
    return primers


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--primers", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-fasta", required=True)
    args = parser.parse_args()

    sequence = read_fasta(args.fasta)[0].sequence.upper()
    length = len(sequence)
    (fwd_name, fwd), (rev_name, rev) = read_primers(args.primers)
    rev_site = revcomp(rev)
    hits = [("forward", fwd_name, "+", len(fwd), best_site(fwd, sequence)),
            ("reverse", rev_name, "-", len(rev),
             best_site(rev_site, sequence))]

    rows = []
    for feature, name, strand, size, hit in hits:
        if hit is None:
            rows.append([feature, name, "", "", strand, "", "not_found"])
        else:
            start, n = hit
            rows.append([feature, name, start + 1,
                         (start + size - 1) % length + 1, strand, n,
                         "found"])
    amplicon = ""
    if hits[0][4] is not None and hits[1][4] is not None:
        begin = (hits[0][4][0] + len(fwd)) % length
        size = (hits[1][4][0] - begin) % length
        amplicon = (sequence + sequence)[begin:begin + size]
        rows.append(["amplicon", f"{args.sample}_mito", begin + 1,
                     (begin + size - 1) % length + 1, "+", "", "found"])
    else:
        rows.append(["amplicon", f"{args.sample}_mito", "", "", "+", "",
                     "not_found"])

    with open(args.out_tsv, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            out.write("\t".join(str(x) for x in row) + "\n")
    with open(args.out_fasta, "w") as out:
        if amplicon:
            out.write(f">{args.sample}_mito\n{amplicon}\n")


if __name__ == "__main__":
    main()
