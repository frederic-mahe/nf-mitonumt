#!/usr/bin/env python3
"""Rotate a circular mitogenome so that cox1 starts at position 1, on the
forward strand (FIN-01).

Reads the sequence (one FASTA record) and the DIAMOND blastx table of the
sequence against the bait proteins, with the columns

  qseqid sseqid pident length qstart qend sstart send evalue bitscore

Bait IDs are ACCESSION|gene|PROTEIN_ID. The best cox1 hit (highest
bitscore, then lowest e-value, then a fixed order on the remaining
fields) gives the gene start: the hit's query start, moved back by the
protein N-terminus the hit leaves out (3 x (sstart - 1)). A hit on the
minus strand (qstart > qend) reverse-complements the sequence first.

With no cox1 hit, the sequence is written unrotated and a warning goes to
stderr (FIN-03). Rotation only rotates and reverse-complements (FIN-02).
The output header records the rotation and the input record's name
(source=...).

  rotate_mitogenome.py --fasta polished.fa --hits polished.diamond.tsv \\
      --name SAMPLE > SAMPLE.rotated.fa

Standard library only.
"""

import argparse
import sys
from typing import NamedTuple, Optional

COMPLEMENT = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn",
                           "TGCAYRMKVHDBNtgcayrmkvhdbn")


class Hit(NamedTuple):
    subject: str
    qstart: int
    qend: int
    sstart: int
    evalue: float
    bitscore: float

    def rank(self) -> tuple[float, float, int, int, int, str]:
        return (self.bitscore, -self.evalue, -min(self.qstart, self.qend),
                -self.qend, -self.sstart, self.subject)


def read_single_fasta(path: str) -> tuple[str, str]:
    name: Optional[str] = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    raise ValueError("more than one FASTA record")
                fields = line[1:].split()
                name = fields[0] if fields else ""
            elif line:
                chunks.append(line)
    if name is None or not chunks:
        raise ValueError("no FASTA record")
    return name, "".join(chunks)


def cox1_hits(path: str) -> list[Hit]:
    hits = []
    with open(path) as handle:
        for number, line in enumerate(handle, start=1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) < 10:
                raise ValueError(f"line {number}: expected 10 columns")
            parts = fields[1].split("|")
            if len(parts) < 2 or parts[1] != "cox1":
                continue
            hits.append(Hit(subject=fields[1], qstart=int(fields[4]),
                            qend=int(fields[5]), sstart=int(fields[6]),
                            evalue=float(fields[8]),
                            bitscore=float(fields[9])))
    return hits


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def rotate(sequence: str, hit: Hit) -> tuple[str, str, int]:
    """Return (rotated sequence, strand, 1-based start in the input)."""
    length = len(sequence)
    back = 3 * (hit.sstart - 1)
    if hit.qstart <= hit.qend:
        start = (hit.qstart - back - 1) % length + 1
        return sequence[start - 1:] + sequence[:start - 1], "+", start
    # minus strand: the gene's 5' end is at qstart, read leftwards
    start = (hit.qstart + back - 1) % length + 1
    flipped = revcomp(sequence)
    offset = length - start          # 0-based position of `start` once flipped
    return flipped[offset:] + flipped[:offset], "-", start


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--hits", required=True)
    parser.add_argument("--name", required=True,
                        help="record name of the output sequence")
    args = parser.parse_args(argv)
    try:
        source, sequence = read_single_fasta(args.fasta)
        hits = cox1_hits(args.hits)
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    if hits:
        best = max(hits, key=Hit.rank)
        sequence, strand, start = rotate(sequence, best)
        note = f"rotated=cox1 strand={strand} start={start}"
    else:
        note = "rotated=no"
        print(f"WARNING: {args.name}: no cox1 hit, sequence left unrotated",
              file=sys.stderr)
    sys.stdout.write(f">{args.name} {note} length={len(sequence)} "
                     f"source={source}\n")
    for i in range(0, len(sequence), 60):
        sys.stdout.write(sequence[i:i + 60] + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
