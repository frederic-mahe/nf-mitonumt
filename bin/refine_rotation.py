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

The header of rotate_mitogenome.py is kept, with start= updated (1-based,
in the polished input) and, before length=, either
"refined=mitos2 shift=N" (N bp, negative = upstream) or "refined=no" and
a warning on stderr (no forward-strand cox1, or too far). A record with
rotated=no (FIN-03) is copied unchanged.

  refine_rotation.py --fasta s.rotated.fa --bed result.bed > s.refined.fa

Standard library only.
"""

import argparse
import re
import sys
from typing import Optional

COX1 = re.compile(r"cox1(?:[_-]\d+)?")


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
    args = parser.parse_args(argv)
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
