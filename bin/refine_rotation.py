#!/usr/bin/env python3
"""Move the start of a cox1-rotated mitogenome onto MITOS2's cox1 start
(FIN-04).

rotate_mitogenome.py starts the sequence where the best DIAMOND hit puts
the cox1 start codon, i.e. where the bait protein starts. Insect cox1
start codons vary (ATA, TTG, CGA, ...) and MITOS2 may call one a few
codons away (on the demo: ATA TTT, two codons upstream of ATG). When the
MITOS2 annotation of the rotated sequence has cox1 on the forward strand
starting within --max-shift bp of position 1, the sequence is rotated
again to start there.

One move is refused: MITOS2 may also start cox1 too late (M25, a Dorylus
ant: 12 codons after the ATG where the bait proteins start). When the
MITOS2 start is a whole number of codons downstream of position 1,
position 1 is a start codon of the genetic code (--code, default 5; the
workflow passes the sample's) and
no stop codon lies between the two, following MITOS2 would only cut the
5' end of the gene off: the DIAMOND-based start is kept.

The header of rotate_mitogenome.py is kept, with start= updated (1-based,
in the polished input) and, before length=, either
"refined=mitos2 shift=N" (N bp, negative = upstream) or "refined=no" and
a warning on stderr (no forward-strand cox1, too far, or inside the
reading frame that opens at position 1). A record with
rotated=no (FIN-03) is copied unchanged.

  refine_rotation.py --fasta s.rotated.fa --bed result.bed > s.refined.fa
  refine_rotation.py --fasta s.rotated.fa --bed result.bed --code 2 > ...

Standard library only.
"""

import argparse
import re
import sys
from typing import Optional

from frame_check import STOPS

COX1 = re.compile(r"cox1(?:[_-]\d+)?")
# Start codons of the NCBI genetic codes the samplesheet accepts (SS-*),
# as in the NCBI translation tables.
STARTS: dict[int, frozenset[str]] = {
    1: frozenset(["ATG", "CTG", "TTG"]),
    2: frozenset(["ATA", "ATC", "ATG", "ATT", "GTG"]),
    3: frozenset(["ATA", "ATG", "GTG"]),
    4: frozenset(["ATA", "ATC", "ATG", "ATT", "CTG", "GTG", "TTA", "TTG"]),
    5: frozenset(["ATA", "ATC", "ATG", "ATT", "GTG", "TTG"]),
    6: frozenset(["ATG"]),
    9: frozenset(["ATG", "GTG"]),
    10: frozenset(["ATG"]),
    11: frozenset(["ATA", "ATC", "ATG", "ATT", "CTG", "GTG", "TTG"]),
    12: frozenset(["ATG", "CTG"]),
    13: frozenset(["ATA", "ATG", "GTG", "TTG"]),
    14: frozenset(["ATG"]),
    15: frozenset(["ATG"]),
    16: frozenset(["ATG"]),
    21: frozenset(["ATG", "GTG"]),
    22: frozenset(["ATG"]),
    23: frozenset(["ATG", "ATT", "GTG"]),
    24: frozenset(["ATG", "CTG", "GTG", "TTG"]),
    25: frozenset(["ATG", "GTG", "TTG"]),
    26: frozenset(["ATG", "CTG"]),
    27: frozenset(["ATG"]),
    28: frozenset(["ATG"]),
    29: frozenset(["ATG"]),
    30: frozenset(["ATG"]),
    31: frozenset(["ATG"]),
    32: frozenset(["ATA", "ATC", "ATG", "ATT", "CTG", "GTG", "TTG"]),
    33: frozenset(["ATG", "CTG", "GTG", "TTG"]),
}


def is_cox1(name: str) -> bool:
    return COX1.fullmatch(name) is not None


def read_record(path: str) -> tuple[list[str], str]:
    """Return (header fields without '>', sequence) of a one-record FASTA."""
    header: Optional[list[str]] = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    raise ValueError("more than one FASTA record")
                header = line[1:].split()
            elif line:
                chunks.append(line)
    if not header or not chunks:
        raise ValueError("no FASTA record")
    return header, "".join(chunks)


def cox1_starts(path: str) -> list[int]:
    """0-based starts of the forward-strand cox1 features in a MITOS2 BED."""
    starts = []
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 6 and is_cox1(fields[3]) and fields[5] == "+":
                starts.append(int(fields[1]))
    return starts


def signed_shift(start: int, length: int) -> int:
    """A 0-based start as a shift from position 1: negative when it lies
    in the second half of the circle (upstream of the origin)."""
    return start if start <= length // 2 else start - length


def opens_a_frame(sequence: str, shift: int, starts: frozenset[str],
                  stops: frozenset[str]) -> bool:
    """True when position 1 is a start codon and `shift` bp downstream is
    the same reading frame, with no stop codon in between: a cox1 that
    starts there has only lost its first codons."""
    if shift <= 0 or shift % 3:
        return False
    codons = [sequence[i:i + 3].upper() for i in range(0, shift, 3)]
    return codons[0] in starts and not any(c in stops for c in codons)


def with_refinement(header: list[str], note: list[str],
                    start: Optional[int]) -> str:
    fields = []
    for field in header:
        if field.startswith("length="):
            fields.extend(note)
        if start is not None and field.startswith("start="):
            field = f"start={start}"
        fields.append(field)
    return " ".join(fields)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--max-shift", type=int, default=300,
                        help="largest move accepted, in bp (default 300)")
    parser.add_argument("--code", type=int, default=5,
                        help="NCBI genetic code (default 5)")
    args = parser.parse_args(argv)
    if args.code not in STARTS or args.code not in STOPS:
        print(f"refine_rotation.py: no start codons known for genetic code "
              f"{args.code}", file=sys.stderr)
        return 1
    try:
        header, sequence = read_record(args.fasta)
        starts = cox1_starts(args.bed)
    except ValueError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    name = header[0]
    length = len(sequence)
    if "rotated=cox1" in header:
        shifts = [signed_shift(s, length) for s in starts]
        if not shifts:
            print(f"WARNING: {name}: no cox1 on the forward strand in the "
                  "MITOS2 annotation, rotation not refined", file=sys.stderr)
            text = with_refinement(header, ["refined=no"], None)
        else:
            shift = min(shifts, key=lambda s: (abs(s), s))
            if abs(shift) > args.max_shift:
                print(f"WARNING: {name}: MITOS2 puts the cox1 start "
                      f"{abs(shift)} bp from position 1 (more than "
                      f"{args.max_shift}), rotation not refined",
                      file=sys.stderr)
                text = with_refinement(header, ["refined=no"], None)
            elif opens_a_frame(sequence, shift, STARTS[args.code],
                               STOPS[args.code]):
                print(f"WARNING: {name}: MITOS2 starts cox1 {shift} bp "
                      "inside the reading frame that opens at position 1 "
                      f"({sequence[:3].upper()}, no stop codon), rotation "
                      "not refined", file=sys.stderr)
                text = with_refinement(header, ["refined=no"], None)
            else:
                cut = shift % length
                sequence = sequence[cut:] + sequence[:cut]
                old = next(int(f[6:]) for f in header
                           if f.startswith("start="))
                start = (old - 1 + shift) % length + 1
                text = with_refinement(
                    header, ["refined=mitos2", f"shift={shift}"], start)
    else:
        text = " ".join(header)

    sys.stdout.write(f">{text}\n")
    for i in range(0, length, 60):
        sys.stdout.write(sequence[i:i + 60] + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
