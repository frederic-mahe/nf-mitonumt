#!/usr/bin/env python3
"""Short tRNAs (CUR-08, D39).

MITOS2 sometimes calls a tRNA much shorter than its 60-75 bp (F193: trnD
55 bp, trnE 31 bp). Each tRNA of the input BED shorter than 60 bp takes,
in order:

  1. the tRNAscan-SE call of the same name (MITOS2 naming, as CUR-02);
  2. else the best hit (lowest E-value) of its own covariance model
     (cmsearch --tblout, MITOS2's trnX.cm) on its strand, overlapping it,
     with E <= 1e-3, when that hit is longer than the call.

A call still under 60 bp is kept and flagged `short`. Every other row
passes through unchanged.

Outputs: --out-bed (the input rows with the replaced spans, sorted by
start, end, name) and --report (one row per short tRNA: feature, MITOS2
and new 1-based span, strand, source trnascan/cm/none, E-value, flag).

  trna_realign.py --bed s.curated.bed --trnascan s.trnascan.txt \\
      --cmsearch s.trna_cm.tbl --out-bed s.trna_realign.bed \\
      --report s.trna_realign.tsv

Standard library only.
"""

import argparse
import sys
from typing import NamedTuple, Optional

from trna_rescue import Feature, base_name, read_bed, read_trnascan

MIN_LENGTH = 60
MAX_EVALUE = 1e-3
REPORT_HEADER = ["feature", "mitos2_start", "mitos2_end", "strand",
                 "new_start", "new_end", "source", "evalue", "flag"]


class Hit(NamedTuple):
    model: str
    start: int      # 0-based
    end: int        # exclusive
    strand: str
    evalue: str


def model_name(name: str) -> str:
    """'trnL1(tag)' -> 'trnL1', the name of its covariance model."""
    return base_name(name).split("(")[0]


def read_cmsearch(path: str) -> list[Hit]:
    hits: list[Hit] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            a, b = int(f[7]), int(f[8])
            hits.append(Hit(f[2], min(a, b) - 1, max(a, b), f[9], f[15]))
    return hits


def realign(row: Feature, called: dict[str, tuple[int, int, str]],
            hits: list[Hit]) -> tuple[Feature, list[str]]:
    name = base_name(row.name)
    new, source, evalue = row, "none", ""
    if name in called and called[name][2] == row.strand:
        start, end, _ = called[name]
        new, source = row._replace(start=start, end=end), "trnascan"
    else:
        best: Optional[Hit] = None
        for hit in hits:
            if (hit.model == model_name(row.name)
                    and hit.strand == row.strand
                    and hit.start < row.end and row.start < hit.end
                    and float(hit.evalue) <= MAX_EVALUE
                    and hit.end - hit.start > row.end - row.start
                    and (best is None
                         or float(hit.evalue) < float(best.evalue))):
                best = hit
        if best is not None:
            new = row._replace(start=best.start, end=best.end)
            source, evalue = "cm", best.evalue
    flag = "short" if new.end - new.start < MIN_LENGTH else ""
    report = [row.name, str(row.start + 1), str(row.end), row.strand,
              str(new.start + 1), str(new.end), source, evalue, flag]
    return new, report


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--bed", required=True)
    parser.add_argument("--trnascan", required=True)
    parser.add_argument("--cmsearch", required=True)
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args(argv)

    rows = read_bed(args.bed)
    called = {name: (start, end, strand)
              for _, start, end, strand, name, _ in
              read_trnascan(args.trnascan)}
    hits = read_cmsearch(args.cmsearch)

    out: list[Feature] = []
    report: list[list[str]] = []
    for row in rows:
        if row.name.startswith("trn") and row.end - row.start < MIN_LENGTH:
            new, line = realign(row, called, hits)
            out.append(new)
            report.append(line)
        else:
            out.append(row)
    out.sort(key=lambda r: (r.start, r.end, r.name))
    with open(args.out_bed, "w") as handle:
        for r in out:
            handle.write("\t".join([r.seqid, str(r.start), str(r.end),
                                    r.name, r.score, r.strand]) + "\n")
    with open(args.report, "w") as handle:
        for line in [REPORT_HEADER] + report:
            handle.write("\t".join(line) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
