#!/usr/bin/env python3
"""Build the demo's nuclear-like background with NUMT-like insertions.

Writes, from a mitogenome FASTA and a seed:

  nuclear.fasta  one AT-rich random "nuclear" contig carrying NUMT-like
                 copies of mitogenome segments, mutated to ~88% identity
  numts.tsv      where each copy sits (nuclear and mitogenome coordinates,
                 0-based, half-open), its strand and its realised identity

Used by make_demo.sh (DEM-02); the reads are then simulated by badread.
Only random.Random.random() is drawn from: its stream is stable across
Python releases, unlike choice() or randrange(), so the files are
byte-identical on any Python >= 3.10 (DEM-03). Standard library only.
"""

import argparse
import random
from pathlib import Path

NUCLEAR_LENGTH = 200_000
NUCLEAR_AT = 0.62

# Mitogenome segments copied into the background (0-based, half-open) and
# where each copy is inserted. Lengths 1.5 to 4 kb, one reverse-complement:
# long enough that a read can carry NUMT sequence plus a nuclear flank.
NUMTS = [
    # (mito start, mito end, nuclear position, reverse-complement)
    (1_200, 2_700, 30_000, False),
    (5_000, 8_000, 80_000, True),
    (9_500, 11_500, 120_000, False),
    (13_000, 17_000, 165_000, False),
]

# Per-base mutation rates of a NUMT copy: about 10% substitutions and 2%
# indels, i.e. ~88% identity to the mitogenome.
SUBSTITUTION = 0.10
INSERTION = 0.01
DELETION = 0.01

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def read_fasta(path: Path) -> str:
    lines = path.read_text().splitlines()
    return "".join(line.strip() for line in lines
                   if not line.startswith(">")).upper()


def random_base(rng: random.Random, at: float) -> str:
    x = rng.random()
    if x < at:
        return "A" if x < at / 2 else "T"
    return "C" if x < (1 + at) / 2 else "G"


def other_base(rng: random.Random, base: str) -> str:
    choices = [b for b in "ACGT" if b != base]
    return choices[min(int(rng.random() * 3), 2)]


def mutate(rng: random.Random, seq: str) -> tuple[str, int]:
    """Return the mutated copy and the number of matching positions.

    Matches are counted along the copy, so identity = matches / max(len).
    """
    out = []
    matches = 0
    for base in seq:
        x = rng.random()
        if x < DELETION:
            continue
        if x < DELETION + INSERTION:
            out.append(random_base(rng, 0.5))
            out.append(base)
            matches += 1
            continue
        if x < DELETION + INSERTION + SUBSTITUTION:
            out.append(other_base(rng, base))
            continue
        out.append(base)
        matches += 1
    return "".join(out), matches


def build(mito: str, seed: int) -> tuple[str, list[str]]:
    rng = random.Random(seed)
    background = [random_base(rng, NUCLEAR_AT)
                  for _ in range(NUCLEAR_LENGTH)]
    pieces = []
    rows = ["nuclear_start\tnuclear_end\tmito_start\tmito_end\tstrand"
            "\tidentity"]
    previous = 0
    shift = 0
    for start, end, position, reverse in NUMTS:
        copy, matches = mutate(rng, mito[start:end])
        if reverse:
            copy = copy.translate(COMPLEMENT)[::-1]
        pieces.append("".join(background[previous:position]))
        pieces.append(copy)
        previous = position
        nuclear_start = position + shift
        shift += len(copy)
        identity = matches / max(len(copy), end - start)
        rows.append(f"{nuclear_start}\t{nuclear_start + len(copy)}\t{start}"
                    f"\t{end}\t{'-' if reverse else '+'}\t{identity:.3f}")
    pieces.append("".join(background[previous:]))
    return "".join(pieces), rows


def write_fasta(path: Path, name: str, seq: str) -> None:
    lines = [f">{name}"] + [seq[i:i + 70] for i in range(0, len(seq), 70)]
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("mitogenome", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    args = parser.parse_args()
    nuclear, rows = build(read_fasta(args.mitogenome), args.seed)
    write_fasta(args.outdir / "nuclear.fasta", "nuclear", nuclear)
    (args.outdir / "numts.tsv").write_text("\n".join(rows) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
