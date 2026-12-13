#!/usr/bin/env python3
"""Frame check of the protein-coding genes (CUR-05, D32).

MITOS2's pieces of each protein-coding gene (name up to the first `-` or
`_`: cox3-a + cox3-b, nad1_0-a + nad1_1) are merged into one span, lowest
start to highest end. The span is read in frame from the gene's start
(its low end on +, its high end on -) and its stop codons are counted for
the genetic code, the last codon excepted (MITOS2 ends genes on incomplete
stops). For a gene with such stops, the smallest set (1, 2, then 3) of
homopolymers of at least --min-run bases inside the span whose lengths,
each changed by one base (+1 or -1), leave no stop is searched. A set is
reported (`restored`) when each change is supported by at least 2 reads in
one read table (CUR-01 tables: the long polishing reads, and the short
ones of a long+short sample); otherwise one `no_supported_set` row gives
the number of sets the frame alone allows. Intact genes get no row.
`weakest` is the set's lowest support: per change, the best fraction of
spanning reads that carry the changed length in one table. A gene's sets
are listed by weakest, highest first (at high depth a set reached by two
noisy reads shows a low weakest).

  frame_check.py --fasta s.mitogenome.fa --bed result.bed --code 5 \\
      [--long-table s.homopolymers.tsv] \\
      [--short-table s.homopolymers_sr.tsv] --min-run 6 --out s.frame.tsv

A report, not an edit. Positions are 1-based. Standard library only.
"""

import argparse
import itertools
import re
import sys
from typing import Optional

MIN_READS = 2
MAX_CHANGES = 3
PCGS = frozenset(["atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1",
                  "nad2", "nad3", "nad4", "nad4l", "nad5", "nad6"])
# Stop codons of the NCBI genetic codes the samplesheet accepts (SS-*).
STOPS: dict[int, frozenset[str]] = {
    1: frozenset(["TAA", "TAG", "TGA"]),
    2: frozenset(["TAA", "TAG", "AGA", "AGG"]),
    3: frozenset(["TAA", "TAG"]),
    4: frozenset(["TAA", "TAG"]),
    5: frozenset(["TAA", "TAG"]),
    6: frozenset(["TGA"]),
    9: frozenset(["TAA", "TAG"]),
    10: frozenset(["TAA", "TAG"]),
    11: frozenset(["TAA", "TAG", "TGA"]),
    12: frozenset(["TAA", "TAG", "TGA"]),
    13: frozenset(["TAA", "TAG"]),
    14: frozenset(["TAG"]),
    15: frozenset(["TAA", "TGA"]),
    16: frozenset(["TAA", "TGA"]),
    21: frozenset(["TAA", "TAG"]),
    22: frozenset(["TCA", "TAA", "TGA"]),
    23: frozenset(["TTA", "TAA", "TAG", "TGA"]),
    24: frozenset(["TAA", "TAG"]),
    25: frozenset(["TAA", "TAG"]),
    26: frozenset(["TAA", "TAG", "TGA"]),
    27: frozenset(["TGA"]),
    28: frozenset(["TAA", "TAG", "TGA"]),
    29: frozenset(["TGA"]),
    30: frozenset(["TGA"]),
    31: frozenset(["TAA", "TAG"]),
    32: frozenset(["TAA", "TGA"]),
    33: frozenset(["TAG"]),
}
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
COLUMNS = ["gene", "strand", "start", "end", "pieces", "stops", "status",
           "sets", "changes", "weakest", "long_counts", "short_counts"]

# name, start, end (0-based, end exclusive), strand, pieces
Gene = tuple[str, int, int, str, int]
Run = tuple[int, int, str]               # 0-based start, length, base
Change = tuple[int, int, str, int]       # 0-based start, length, base, delta


def read_fasta(path: str) -> str:
    with open(path) as handle:
        return "".join(line.strip() for line in handle
                       if not line.startswith(">")).upper()


def read_genes(path: str) -> list[Gene]:
    """Protein-coding genes of a MITOS2 BED, pieces merged by name."""
    spans: dict[str, list] = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6 or not fields[1].isdigit():
                continue
            name = re.split(r"[-_]", fields[3], maxsplit=1)[0]
            if name not in PCGS:
                continue
            start, end, strand = int(fields[1]), int(fields[2]), fields[5]
            if name in spans:
                span = spans[name]
                span[0] = min(span[0], start)
                span[1] = max(span[1], end)
                span[3] += 1
            else:
                spans[name] = [start, end, strand, 1]
    return sorted((name, s, e, strand, n)
                  for name, (s, e, strand, n) in spans.items())


def read_table(path: Optional[str]) -> dict[tuple[int, int], dict[int, int]]:
    """Homopolymer table (CUR-01) -> {(1-based position, length): counts}."""
    result: dict[tuple[int, int], dict[int, int]] = {}
    if not path:
        return result
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            counts: dict[int, int] = {}
            for item in row.get("counts", "").split(","):
                if ":" in item:
                    length, reads = item.split(":")
                    counts[int(length)] = int(reads)
            result[(int(row["position"]), int(row["length"]))] = counts
    return result


def runs(sequence: str, start: int, end: int, min_run: int) -> list[Run]:
    """Homopolymers of at least min_run bases inside [start, end)."""
    result: list[Run] = []
    for m in re.finditer(r"A+|C+|G+|T+", sequence):
        length = m.end() - m.start()
        if length >= min_run and start <= m.start() and m.end() <= end:
            result.append((m.start(), length, m.group(0)[0]))
    return result


def count_stops(sequence: str, start: int, end: int, strand: str,
                stops: frozenset[str]) -> int:
    """Stop codons in frame from the gene's start, last codon excepted."""
    region = sequence[start:end]
    if strand == "-":
        region = region.translate(COMPLEMENT)[::-1]
    codons = [region[i:i + 3] for i in range(0, len(region) - 2, 3)]
    return sum(1 for codon in codons[:-1] if codon in stops)


def apply(sequence: str, end: int, changes: list[Change]) -> tuple[str, int]:
    """The sequence with each run resized by its delta, and the new end."""
    for start, length, base, delta in sorted(changes, reverse=True):
        sequence = (sequence[:start] + base * (length + delta)
                    + sequence[start + length:])
    return sequence, end + sum(change[3] for change in changes)


def restoring_sets(sequence: str, gene: Gene, candidates: list[Run],
                   stops: frozenset[str]) -> list[list[Change]]:
    """The smallest sets of one-base changes that leave no stop."""
    _, start, end, strand, _ = gene
    for size in range(1, MAX_CHANGES + 1):
        found: list[list[Change]] = []
        for combo in itertools.combinations(candidates, size):
            for deltas in itertools.product((1, -1), repeat=size):
                changes = [(s, n, b, d) for (s, n, b), d in zip(combo, deltas)]
                changed, new_end = apply(sequence, end, changes)
                if count_stops(changed, start, new_end, strand, stops) == 0:
                    found.append(changes)
        if found:
            return found
    return []


def counts_text(counts: Optional[dict[int, int]]) -> str:
    if not counts:
        return ""
    return ",".join(f"{k}:{v}" for k, v in sorted(counts.items()))


def support(change: Change,
            tables: list[dict[tuple[int, int], dict[int, int]]]) -> float:
    """Best fraction, over the tables, of spanning reads with the changed
    length."""
    start, length, _, delta = change
    best = 0.0
    for table in tables:
        counts = table.get((start + 1, length), {})
        total = sum(counts.values())
        if total:
            best = max(best, counts.get(length + delta, 0) / total)
    return best


def supported(change: Change,
              tables: list[dict[tuple[int, int], dict[int, int]]]) -> bool:
    start, length, _, delta = change
    return any(table.get((start + 1, length), {}).get(length + delta, 0)
               >= MIN_READS for table in tables)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--code", type=int, required=True)
    parser.add_argument("--long-table")
    parser.add_argument("--short-table")
    parser.add_argument("--min-run", type=int, default=6)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    if args.code not in STOPS:
        print(f"frame_check.py: no stop codons known for genetic code "
              f"{args.code}", file=sys.stderr)
        return 1
    stops = STOPS[args.code]
    sequence = read_fasta(args.fasta)
    long_table = read_table(args.long_table)
    short_table = read_table(args.short_table)
    tables = [long_table, short_table]

    rows: list[list[str]] = []
    for gene in read_genes(args.bed):
        name, start, end, strand, pieces = gene
        n_stops = count_stops(sequence, start, end, strand, stops)
        if n_stops == 0:
            continue
        sets = restoring_sets(sequence, gene,
                              runs(sequence, start, end, args.min_run), stops)
        base_row = [name, strand, str(start + 1), str(end), str(pieces),
                    str(n_stops)]
        kept = [s for s in sets if all(supported(c, tables) for c in s)]
        weakest = {id(s): min(support(c, tables) for c in s) for s in kept}
        kept.sort(key=lambda s: (-weakest[id(s)], sorted(s)))
        for changes in kept:
            ordered = sorted(changes)
            keys = [(c[0] + 1, c[1]) for c in ordered]
            rows.append(base_row + [
                "restored", str(len(sets)),
                ";".join(f"{c[0] + 1}:{c[2]}{c[1]}>{c[1] + c[3]}"
                         for c in ordered),
                f"{weakest[id(changes)]:.3f}",
                ";".join(counts_text(long_table.get(k)) for k in keys)
                if long_table else "",
                ";".join(counts_text(short_table.get(k)) for k in keys)
                if short_table else ""])
        if not kept:
            rows.append(base_row + ["no_supported_set", str(len(sets)),
                                    "", "", "", ""])

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            out.write("\t".join(row) + "\n")
    restored = sum(1 for row in rows if row[6] == "restored")
    print(f"{len({row[0] for row in rows})} protein-coding genes with stops "
          f"in frame; {restored} supported set(s)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
