#!/usr/bin/env python3
"""Gene boundaries (CUR-07, D39).

MITOS2 starts some protein-coding genes late (M25 cox1: 12 codons) and
lets others run into the next tRNA (nad2: 20 bp into trnW). The bait
proteins aligned by miniprot give each gene's frame and its N- and
C-terminus. For each gene of the input BED (its pieces merged by name;
the best-scoring bait overlapping it on its strand):

  start  the start codon of the genetic code, in frame, nearest to the
         N-terminus the bait projects (bait residue 1), among those with
         no in-frame stop between them and the bait alignment (upstream
         first on a tie); MITOS2's start is kept when it is a valid start
         codon, in frame, within 6 bp of the chosen one;
  end    the first in-frame stop codon; or, when it lies more than 3 bp
         inside the next tRNA on the same strand, the last T or TA before
         that tRNA; or, when no such tRNA ends the gene, the bait aligns
         over its full length and the stop lies more than 30 bp past the
         bait's C-terminus, the T or TA that starts the codon right after
         the C-terminus (partial stops).

A gene without an overlapping bait, without a start codon, or whose first
in-frame stop lies more than 30 bp before the end of the bait alignment
(a frameshift: F193 cox3) keeps its rows as they are. A moved gene
becomes one row named after the gene. Every other row passes through.

Outputs: --out-bed (sorted by start, end, name) and --report (one row per
gene; 1-based coordinates).

  gene_ends.py --fasta s.mitogenome.fa --bed s.trna_realign.bed \\
      --miniprot s.miniprot.gff --baits baits.faa.gz --code 5 \\
      --out-bed s.gene_ends.bed --report s.gene_ends.tsv

Standard library only.
"""

import argparse
import gzip
import re
import sys
from typing import NamedTuple, Optional

from frame_check import PCGS, STOPS
from refine_rotation import STARTS
from trna_rescue import Feature, read_bed

KEEP_MITOS2 = 6           # bp between MITOS2's start and the chosen one
SEARCH_CODONS = 60        # start candidates on each side of the projection
MAX_TRNA_OVERLAP = 3      # bp a stop may run into the next tRNA
MAX_PAST_C_TERMINUS = 30  # bp a stop may lie past a full-length bait
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
COLUMNS = ["gene", "strand", "mitos2_start", "mitos2_end", "new_start",
           "new_end", "start_codon", "alternative", "stop", "set_by", "bait",
           "status"]


class Bait(NamedTuple):
    score: float
    start: int      # 0-based, on the forward strand
    end: int        # exclusive
    strand: str
    pid: str
    first: int      # first aligned residue, 1-based
    full: bool      # aligned up to the bait's last residue


def gene_name(name: str) -> str:
    """'cox3-a' -> 'cox3', 'nad1_0' -> 'nad1', 'cox1 (TA- stop)' -> 'cox1'."""
    return re.split(r"[-_]", name.split(" ")[0], maxsplit=1)[0]


def read_fasta(path: str) -> str:
    with open(path) as handle:
        return "".join(line.strip() for line in handle
                       if not line.startswith(">")).upper()


def bait_lengths(path: str) -> dict[str, int]:
    opener = gzip.open if path.endswith(".gz") else open
    lengths: dict[str, int] = {}
    name = ""
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            else:
                lengths[name] += len(line.strip())
    return lengths


def read_miniprot(path: str, lengths: dict[str, int]) -> dict[str, list[Bait]]:
    """miniprot --gff mRNA rows, per gene (bait IDs ACCESSION|gene|ID)."""
    hits: dict[str, list[Bait]] = {}
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "mRNA":
                continue
            attrs = dict(kv.split("=", 1)
                         for kv in f[8].split(";") if "=" in kv)
            pid, first, last = attrs["Target"].split(" ")
            parts = pid.split("|")
            if len(parts) < 2:
                continue
            hits.setdefault(parts[1].lower(), []).append(Bait(
                float(f[5]), int(f[3]) - 1, int(f[4]), f[6], pid, int(first),
                int(last) == lengths.get(pid, -1)))
    return hits


def last_t_or_ta(seq: str, start: int, end: int) -> Optional[tuple[int, str]]:
    """Going back from `end` by 0-2 bases, the first end whose partial
    codon is T or TA (oriented coordinates)."""
    for extra in range(3):
        e = end - extra
        part = (e - start) % 3
        tail = seq[e - part:e] if part else ""
        if (part, tail) in ((1, "T"), (2, "TA")):
            return e, tail
    return None


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--miniprot", required=True)
    parser.add_argument("--baits", required=True)
    parser.add_argument("--code", type=int, required=True)
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args(argv)
    if args.code not in STARTS or args.code not in STOPS:
        print(f"gene_ends.py: unknown genetic code {args.code}",
              file=sys.stderr)
        return 1
    starts, stops = STARTS[args.code], STOPS[args.code]

    seq = read_fasta(args.fasta)
    n = len(seq)
    oriented = {"+": seq, "-": seq.translate(COMPLEMENT)[::-1]}
    rows = read_bed(args.bed)
    baits = read_miniprot(args.miniprot, bait_lengths(args.baits))

    # genes: pieces merged; tRNAs in oriented coordinates per strand
    pieces: dict[str, list[Feature]] = {}
    for row in rows:
        if gene_name(row.name) in PCGS:
            pieces.setdefault(gene_name(row.name), []).append(row)
    trnas = [(r.start if r.strand == "+" else n - r.end, r.strand)
             for r in rows if r.name.startswith("trn")]

    def orient(start: int, end: int, strand: str) -> tuple[int, int]:
        return (start, end) if strand == "+" else (n - end, n - start)

    moved: dict[str, Feature] = {}
    report: list[list[str]] = []
    for name in sorted(pieces, key=lambda g: min(r.start for r in pieces[g])):
        group = pieces[name]
        strand = group[0].strand
        g_start = min(r.start for r in group)
        g_end = max(r.end for r in group)
        line = [name, strand, str(g_start + 1), str(g_end)]
        candidates = [b for b in baits.get(name, [])
                      if b.strand == strand and b.start < g_end
                      and g_start < b.end]
        if not candidates:
            report.append(line + [""] * 7 + ["no_bait"])
            continue
        bait = max(candidates, key=lambda b: (b.score, b.pid))
        oseq = oriented[strand]
        o_start, o_end = orient(g_start, g_end, strand)
        a0, a1 = orient(bait.start, bait.end, strand)
        projection = a0 - 3 * (bait.first - 1)

        def stop_free(p: int) -> bool:
            return not any(oseq[q:q + 3] in stops for q in range(p, a0, 3))

        options = sorted(
            (abs(p - projection), p)
            for p in (projection + 3 * k
                      for k in range(-SEARCH_CODONS, SEARCH_CODONS + 1))
            if 0 <= p <= n - 3 and oseq[p:p + 3] in starts and stop_free(p))
        if not options:
            report.append(line + [""] * 6 + [bait.pid, "no_start"])
            continue
        start = options[0][1]
        alternative = ""
        if o_start != start and oseq[o_start:o_start + 3] in starts:
            if abs(o_start - start) <= KEEP_MITOS2 \
                    and (o_start - start) % 3 == 0:
                start = o_start
            else:
                alternative = oseq[o_start:o_start + 3]

        p = start
        while p + 3 <= n and oseq[p:p + 3] not in stops:
            p += 3
        end, stop, set_by = p + 3, "complete", "stop"
        if end > n or end < a1 - MAX_PAST_C_TERMINUS:
            report.append(line + [""] * 6 + [bait.pid, "frameshift"])
            continue
        following = [t for t, s in trnas if s == strand and t > start]
        trna = min(following) if following else None
        if trna is not None and end - trna > MAX_TRNA_OVERLAP:
            cut = last_t_or_ta(oseq, start, trna)
            if cut is not None:
                end, stop, set_by = cut[0], cut[1], "trna"
        elif bait.full and end - a1 > MAX_PAST_C_TERMINUS:
            codon = oseq[a1:a1 + 3]
            if codon.startswith("TA"):
                end, stop, set_by = a1 + 2, "TA", "c_terminus"
            elif codon.startswith("T"):
                end, stop, set_by = a1 + 1, "T", "c_terminus"

        new_start, new_end = orient(start, end, strand)
        status = ("unchanged" if (start, end) == (o_start, o_end)
                  else "moved")
        if status == "moved":
            moved[name] = group[0]._replace(start=new_start, end=new_end,
                                            name=name)
        report.append(line + [str(new_start + 1), str(new_end),
                              oseq[start:start + 3], alternative, stop,
                              set_by, bait.pid, status])

    out = [r for r in rows if gene_name(r.name) not in moved]
    out += list(moved.values())
    out.sort(key=lambda r: (r.start, r.end, r.name))
    with open(args.out_bed, "w") as handle:
        for r in out:
            handle.write("\t".join([r.seqid, str(r.start), str(r.end),
                                    r.name, r.score, r.strand]) + "\n")
    with open(args.report, "w") as handle:
        for line in [COLUMNS] + report:
            handle.write("\t".join(line) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
