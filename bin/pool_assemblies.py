#!/usr/bin/env python3
"""Pool a sample's whole-set assemblies into one FASTA (ASM-06).

For platforms whose consensus is 'select' (PacBio CLR), each assembler
runs once on all candidate reads; the mito-contig selection (ASM-02) then
picks among all their contigs. Each contig is renamed ASSEMBLER:NAME (the
rest of its header kept: circular=true, suggestCircular=...), so names do
not collide and the report says where the chosen contig comes from.
Assemblers are written in name order; sequences on one line each. Empty
assemblies add nothing; no contig at all exits 1.

  pool_assemblies.py flye=s.all.flye.fasta canu=s.all.canu.fasta > pool.fa

Standard library only.
"""

import argparse
import sys
from typing import Optional


def name_and_path(text: str) -> tuple[str, str]:
    name, sep, path = text.partition("=")
    if not sep or not name or not path:
        raise argparse.ArgumentTypeError(f"expected NAME=PATH: '{text}'")
    return name, path


def records(path: str) -> list[tuple[str, str]]:
    result: list[tuple[str, str]] = []
    header: Optional[str] = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    result.append((header, "".join(chunks)))
                header = line[1:]
                chunks = []
            elif line:
                chunks.append(line)
    if header is not None:
        result.append((header, "".join(chunks)))
    return result


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("assemblies", nargs="+", type=name_and_path,
                        help="ASSEMBLER=FASTA")
    args = parser.parse_args(argv)
    written = 0
    for name, path in sorted(args.assemblies):
        for header, sequence in records(path):
            if not sequence:
                continue
            sys.stdout.write(f">{name}:{header}\n{sequence}\n")
            written += 1
    if not written:
        print("ERROR: no contig in any assembly", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
