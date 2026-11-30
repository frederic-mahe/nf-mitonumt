#!/usr/bin/env python3
"""tRNA rescue (CUR-02, Magnan proposal §11.3 module 2).

MITOS2 drops tRNAs that overlap a protein-coding gene. tRNAscan-SE
(organellar mode) still finds them. Each tRNAscan-SE hit whose MITOS2 name
(trnX(anticodon), with L1/L2 and S1/S2 as MITOS2 names them) is absent
from the MITOS2 BED is added. When a protein-coding gene's stop end (its
3' end: the high end on +, the low end on -) lies inside an added tRNA,
the gene is cut back to the tRNA boundary, then by 0, 1 or 2 more bases,
to the first end that is a complete stop codon (TAA, TAG), an incomplete
TA- stop or an incomplete T- stop; the gene is renamed "<gene> (T- stop)"
or "(TA- stop)". Overlaps of at most 10 bp are left alone (a stop codon
running a few bases into a tRNA is common: F192 cob and trnS2). With no
valid end, a short overlap, or an overlap at the gene's start, the gene is
left as it is and the overlap reported.

Outputs: --out-bed, the curated BED (MITOS2's rows, the added tRNAs, the
trimmed genes; sorted by start), and --report (action, feature, start,
end, strand, detail; 1-based coordinates). A report, not an edit of the
mitogenome.

  trna_rescue.py --fasta s.mitogenome.fa --bed mitos2/result.bed \\
      --trnascan s.trnascan.txt --out-bed s.curated.bed --report s.trna.tsv

Standard library only.
"""

import argparse
import re
import sys
from typing import NamedTuple, Optional

PCGS = {"atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
        "nad3", "nad4", "nad4l", "nad5", "nad6"}
STOPS = {"TAA", "TAG"}
MAX_KEPT_OVERLAP = 10
ONE_LETTER = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
              "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
              "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
              "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
NUMBERED = {("L", "tag"): "L1", ("L", "taa"): "L2", ("S", "tct"): "S1",
            ("S", "gct"): "S1", ("S", "tga"): "S2"}
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


class Feature(NamedTuple):
    seqid: str
    start: int      # 0-based
    end: int        # exclusive
    name: str
    score: str
    strand: str


def trna_name(amino: str, anticodon: str) -> str:
    letter = ONE_LETTER.get(amino, "X")
    codon = anticodon.lower()
    return f"trn{NUMBERED.get((letter, codon), letter)}({codon})"


def base_name(name: str) -> str:
    """'nad5_0' -> 'nad5', 'trnM_1(cat)' -> 'trnM(cat)'."""
    return re.sub(r"_\d+(-[ab])?(?=\(|$)", "", name)


def read_bed(path: str) -> list[Feature]:
    rows: list[Feature] = []
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6 and f[1].isdigit() and f[2].isdigit():
                rows.append(Feature(f[0], int(f[1]), int(f[2]), f[3], f[4],
                                    f[5]))
    return rows


def read_trnascan(path: str) -> list[tuple[str, int, int, str, str, str]]:
    """(seqid, 0-based start, end, strand, name, score) per hit."""
    hits = []
    with open(path) as handle:
        for line in handle:
            f = [x.strip() for x in line.rstrip("\n").split("\t")]
            if len(f) < 9 or not f[2].isdigit() or not f[3].isdigit():
                continue
            begin, end = int(f[2]), int(f[3])
            strand = "+" if begin <= end else "-"
            lo, hi = min(begin, end), max(begin, end)
            hits.append((f[0], lo - 1, hi, strand, trna_name(f[4], f[5]),
                         f[8]))
    return hits


def read_fasta(path: str) -> str:
    with open(path) as handle:
        return "".join(line.strip() for line in handle
                       if not line.startswith(">")).upper()


def gene_end(seq: str, start: int, end: int, strand: str) -> str:
    """The gene's last (length % 3) bases, or its last codon, on its own
    strand."""
    rest = (end - start) % 3 or 3
    if strand == "+":
        return seq[end - rest:end]
    return seq[start:start + rest].translate(COMPLEMENT)[::-1]


def stop_kind(seq: str, start: int, end: int, strand: str) -> Optional[str]:
    tail = gene_end(seq, start, end, strand)
    if len(tail) == 3:
        return "" if tail in STOPS else None
    if tail == "TA" and len(tail) == 2:
        return "TA"
    if tail == "T":
        return "T"
    return None


def trim(seq: str, gene: Feature,
         trna: tuple[int, int]) -> Optional[tuple[Feature, str]]:
    lo, hi = trna
    for extra in range(3):
        if gene.strand == "+":
            start, end = gene.start, lo - extra
        else:
            start, end = hi + extra, gene.end
        if end - start < 3:
            return None
        kind = stop_kind(seq, start, end, gene.strand)
        if kind is not None:
            name = gene.name + (f" ({kind}- stop)" if kind else "")
            return gene._replace(start=start, end=end, name=name), kind
    return None


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--trnascan", required=True)
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args(argv)

    seq = read_fasta(args.fasta)
    features = read_bed(args.bed)
    present = {base_name(f.name) for f in features}
    report: list[tuple[str, str, int, int, str, str]] = []
    added: list[Feature] = []
    for seqid, lo, hi, strand, name, score in read_trnascan(args.trnascan):
        if name in present:
            continue
        present.add(name)
        added.append(Feature(seqid, lo, hi, name, score, strand))
        report.append(("added", name, lo + 1, hi, strand,
                       f"tRNAscan-SE score {score}"))

    curated: list[Feature] = []
    for gene in features:
        if base_name(gene.name) not in PCGS:
            curated.append(gene)
            continue
        current = gene
        for trna in added:
            if not (trna.start < current.end and current.start < trna.end):
                continue
            stop_inside = (trna.start < current.end <= trna.end
                           if current.strand == "+"
                           else trna.start <= current.start < trna.end)
            overlap = (min(current.end, trna.end)
                       - max(current.start, trna.start))
            result = (trim(seq, current, (trna.start, trna.end))
                      if stop_inside and overlap > MAX_KEPT_OVERLAP
                      else None)
            if result is None:
                report.append(("overlap", current.name, current.start + 1,
                               current.end, current.strand,
                               f"overlaps {trna.name}; not trimmed"))
                continue
            current, kind = result
            report.append(("trimmed", gene.name, current.start + 1,
                           current.end, current.strand,
                           f"stop end moved out of {trna.name}; "
                           f"{kind + '- incomplete' if kind else 'complete'}"
                           " stop"))
        curated.append(current)

    rows = sorted(curated + added, key=lambda f: (f.start, f.end, f.name))
    with open(args.out_bed, "w") as out:
        for f in rows:
            out.write(f"{f.seqid}\t{f.start}\t{f.end}\t{f.name}\t{f.score}\t"
                      f"{f.strand}\n")
    with open(args.report, "w") as out:
        out.write("action\tfeature\tstart\tend\tstrand\tdetail\n")
        for row in report:
            out.write("\t".join(str(x) for x in row) + "\n")
    print(f"{len(added)} tRNA(s) added, "
          f"{sum(1 for r in report if r[0] == 'trimmed')} gene(s) trimmed",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
