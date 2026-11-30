#!/usr/bin/env python3
"""Keep the mitogenome among the contigs of a draft assembly (ASM-02).

A consensus can hold more than the mitogenome: recruitment also pulls
NUMT reads and their nuclear flanks, which can assemble into contigs of
their own. A contig is a candidate when its length is within
[--min-length, --max-length] and it carries at least --min-pcgs distinct
mitochondrial protein-coding genes (DIAMOND blastx hits on the bait
proteins, whose IDs are ACCESSION|gene|PROTEIN_ID). Among the candidates:
circular first, then more PCGs, then longer, then by name. Defaults from
the Magnan proposal §4.2: 14-25 kb, 10 PCGs (ASM-03).

The chosen contig goes to stdout unchanged (sequence on 60-column lines);
--report lists every contig. No candidate: exit 1, the sample fails. A
linear choice is kept with a warning.

With --clipping (the per-contig table of score_clipping.py, ASM-10), a
candidate whose clip_fraction reaches --max-clip-fraction is flagged and
ranks below every unflagged candidate (a collapsed repeat, D33); the
report gains clip_fraction and clip_flag columns.

  select_mito_contig.py --fasta draft.fa --hits draft.diamond.tsv \\
      --report s.contigs.tsv > s.mito.fa

Standard library only.
"""

import argparse
import re
import sys
from typing import NamedTuple, Optional

PCGS = {"atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
        "nad3", "nad4", "nad4l", "nad5", "nad6"}
CIRCULAR = re.compile(r"circular[=:](true|yes|y)\b|\(circular\)",
                      re.IGNORECASE)


class Contig(NamedTuple):
    name: str
    header: str
    sequence: str


def is_circular(header: str) -> bool:
    return CIRCULAR.search(header) is not None


def read_fasta(path: str) -> list[Contig]:
    contigs: list[Contig] = []
    header: Optional[str] = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    contigs.append(Contig(header.split()[0], header,
                                          "".join(chunks)))
                header = line[1:] or "unnamed"
                chunks = []
            elif line:
                chunks.append(line)
    if header is not None:
        contigs.append(Contig(header.split()[0], header, "".join(chunks)))
    return contigs


def pcgs_per_contig(path: str) -> dict[str, set[str]]:
    genes: dict[str, set[str]] = {}
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2:
                continue
            parts = fields[1].split("|")
            if len(parts) >= 2 and parts[1] in PCGS:
                genes.setdefault(fields[0], set()).add(parts[1])
    return genes


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--hits", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--min-length", type=int, default=14000)
    parser.add_argument("--max-length", type=int, default=25000)
    parser.add_argument("--min-pcgs", type=int, default=10)
    parser.add_argument("--clipping")
    parser.add_argument("--max-clip-fraction", type=float, default=0.2)
    return parser.parse_args(argv)


def clip_fractions(path: Optional[str]) -> dict[str, str]:
    """Contig -> clip_fraction (as written) from a score_clipping table."""
    fractions: dict[str, str] = {}
    if not path:
        return fractions
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            fractions[row["contig"]] = row["clip_fraction"]
    return fractions


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    contigs = read_fasta(args.fasta)
    genes = pcgs_per_contig(args.hits)
    fractions = clip_fractions(args.clipping)

    def flagged(c: Contig) -> bool:
        text = fractions.get(c.name, "")
        return bool(text) and float(text) >= args.max_clip_fraction

    def eligible(c: Contig) -> bool:
        return (args.min_length <= len(c.sequence) <= args.max_length
                and len(genes.get(c.name, set())) >= args.min_pcgs)

    def rank(c: Contig) -> tuple[bool, bool, int, int]:
        return (not flagged(c), is_circular(c.header),
                len(genes.get(c.name, set())), len(c.sequence))

    # Sorted by name first, so that on a tie the first name wins.
    candidates = sorted((c for c in contigs if eligible(c)),
                        key=lambda c: c.name)
    chosen: Optional[Contig] = None
    if candidates:
        best = max(rank(c) for c in candidates)
        chosen = next(c for c in candidates if rank(c) == best)

    with open(args.report, "w") as report:
        clip_header = "\tclip_fraction\tclip_flag" if args.clipping else ""
        report.write(f"contig\tlength\tcircular\tpcgs\tselected"
                     f"{clip_header}\n")
        for c in contigs:
            clip = (f"\t{fractions.get(c.name, '')}\t"
                    f"{'yes' if flagged(c) else 'no'}"
                    if args.clipping else "")
            report.write(f"{c.name}\t{len(c.sequence)}\t"
                         f"{'yes' if is_circular(c.header) else 'no'}\t"
                         f"{len(genes.get(c.name, set()))}\t"
                         f"{'yes' if c is chosen else 'no'}{clip}\n")

    if chosen is None:
        print(f"ERROR: no contig of {args.min_length}-{args.max_length} bp "
              f"with >= {args.min_pcgs} PCGs among {len(contigs)} "
              "(see the report)", file=sys.stderr)
        return 1
    if not is_circular(chosen.header):
        print(f"WARNING: {chosen.name} is not circular", file=sys.stderr)
    sys.stdout.write(f">{chosen.header}\n")
    for i in range(0, len(chosen.sequence), 60):
        sys.stdout.write(chosen.sequence[i:i + 60] + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
