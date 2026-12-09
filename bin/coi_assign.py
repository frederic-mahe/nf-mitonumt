#!/usr/bin/env python3
"""Assignment of the marker amplicons (COI-04, D38).

The amplicons (COI-03) were searched with vsearch --usearch_global
against the sample's own amplicon (`<sample>_mito`, COI-02) and the
optional --coi_references; --hits is the userout (query, target, %id).
Per read:

  mito       the best hit is the sample's amplicon, at >= --mito-identity
  reference  else the best hit among the references, at >= --min-identity
  (else)     the read goes to clustering (--out-unassigned, FASTA)

Best: highest identity; ties: the sample's amplicon, then the target's
name. Assigned reads sorted by read; unassigned ones in input order.

  coi_assign.py --hits s.coi_hits.tsv --reads s.coi_reads.fa --sample s \\
      --mito-identity 0.95 --min-identity 0.93 --out s.coi_assign.tsv \\
      --out-unassigned s.coi_unassigned.fa

Standard library only.
"""

import argparse

from select_mito_contig import read_fasta

COLUMNS = ["read", "group", "kind", "identity"]


def ranked(hits: list[tuple[str, float]], mito: str
           ) -> list[tuple[str, float]]:
    return sorted(hits, key=lambda h: (-h[1], h[0] != mito, h[0]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--hits", required=True)
    parser.add_argument("--reads", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--mito-identity", type=float, required=True)
    parser.add_argument("--min-identity", type=float, required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--out-unassigned", required=True)
    args = parser.parse_args()

    mito = f"{args.sample}_mito"
    hits: dict[str, list[tuple[str, float]]] = {}
    with open(args.hits) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 3 and fields[1] not in ("", "*"):
                hits.setdefault(fields[0], []).append(
                    (fields[1], float(fields[2]) / 100))

    assigned = {}
    for read, found in hits.items():
        order = ranked(found, mito)
        target, identity = order[0]
        if target == mito and identity >= args.mito_identity:
            assigned[read] = (mito, "mito", identity)
            continue
        refs = [h for h in order if h[0] != mito]
        if refs and refs[0][1] >= args.min_identity:
            assigned[read] = (refs[0][0], "reference", refs[0][1])

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for read in sorted(assigned):
            group, kind, identity = assigned[read]
            out.write(f"{read}\t{group}\t{kind}\t{identity:.3f}\n")
    with open(args.out_unassigned, "w") as out:
        for contig in read_fasta(args.reads):
            if contig.name not in assigned:
                out.write(f">{contig.name}\n{contig.sequence}\n")


if __name__ == "__main__":
    main()
