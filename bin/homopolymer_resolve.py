#!/usr/bin/env python3
"""Homopolymer resolution (CUR-06, D34): do the reads support one of the
lengths the frame check proposes?

For each change of each set the frame check (CUR-05) reports, and for each
read table (CUR-01: long polishing reads; short reads of a long+short
sample), the run lengths from the consensus length - 3 to + 3 are scored
against a read-error profile calibrated on the run itself:

  calibration  the homopolymers inside protein-coding genes the frame check
               finds intact (their consensus is trusted), pooled by run
               length: P(a read calls a run of true length L as L + d), d
               in classes <=-3, -2, -1, 0, +1, >=+2, pseudocount 0.5. A
               length with at least 3 sites uses its own profile; any other
               length the trend: per class, a read-weighted linear fit of
               logit P on L over every intact-gene length (single long
               sites included: Nanopore under-calls more and more with run
               length), renormalised; such rows say `extrapolated` and
               calibration `trend`.
  valid        a length that differs from the proposed one by a multiple of
               3 (the consensus excepted): it keeps the frame.
  margin       per read, log10 likelihood of the best valid length minus
               that of the best other length (per read: with hundreds of
               reads a plain likelihood ratio is always "decisive", the
               reads are not independent draws of one profile).

status: resolved (margin >= --margin), reads_disagree (a frame-breaking
length beats every valid one by at least --margin), ambiguous, few_reads
(< --min-reads spanning reads), no_calibration (no length has 3 sites).
wide: the share of reads more than one base from the reads' best length is
at least 2x the calibration's and at least 0.1 (possible length
heteroplasmy); n/a when that length has no profile of its own.
site_status combines the tables: resolved when one table resolves and no
table resolves another length or disagrees; conflict when they do; else
the long-read status (the first table's).

  homopolymer_resolve.py --frame s.frame.tsv --long-table s.homopolymers.tsv \\
      [--short-table s.homopolymers_sr.tsv] --out s.homopolymer_resolve.tsv

A report, not an edit. Positions are 1-based. Standard library only.
"""

import argparse
import collections
import math
import re
import sys
from typing import Optional

PCGS = frozenset(["atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1",
                  "nad2", "nad3", "nad4", "nad4l", "nad5", "nad6"])
CLASSES = (-3, -2, -1, 0, 1, 2)
PSEUDO = 0.5
MIN_SITES = 3
SPAN = 3
WIDE_FOLD = 2.0
WIDE_MIN = 0.1
CHANGE = re.compile(r"(\d+):([ACGT])(\d+)>(\d+)")
COLUMNS = ["gene", "changes", "position", "base", "consensus", "reads",
           "depth", "valid", "best_valid", "best_reads", "margin",
           "calibration", "extrapolated", "spread", "spread_expected", "wide",
           "status", "site_status", "resolved_length"]

Histogram = dict[int, int]
Table = dict[tuple[int, int], Histogram]


def read_rows(path: str) -> list[dict[str, str]]:
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in handle if line.strip()]


def histogram(text: str) -> Histogram:
    result: Histogram = {}
    for item in text.split(","):
        if ":" in item:
            length, reads = item.split(":")
            result[int(length)] = int(reads)
    return result


def gene_names(text: str) -> set[str]:
    return {re.split(r"[-_]", g, maxsplit=1)[0] for g in text.split(",") if g}


class Profiles:
    """Read-call profiles by run length, from the intact genes' runs."""

    def __init__(self, rows: list[dict[str, str]], broken: set[str]) -> None:
        self.counts: dict[int, collections.Counter] = {}
        sites: collections.Counter = collections.Counter()
        for row in rows:
            names = gene_names(row.get("gene", ""))
            if not names or not names <= PCGS or names & broken:
                continue
            length = int(row["length"])
            counter = self.counts.setdefault(length, collections.Counter())
            for called, n in histogram(row["counts"]).items():
                counter[self.clamp(called - length)] += n
            sites[length] += 1
        self.lengths = sorted(L for L in sites if sites[L] >= MIN_SITES)
        self.trend = self.fit()

    @staticmethod
    def clamp(d: int) -> int:
        return max(CLASSES[0], min(CLASSES[-1], d))

    def own(self, length: int) -> dict[int, float]:
        counter = self.counts[length]
        total = sum(counter.values()) + PSEUDO * len(CLASSES)
        return {c: (counter[c] + PSEUDO) / total for c in CLASSES}

    def fit(self) -> dict[int, tuple[float, float]]:
        """Per class, (slope, intercept) of logit P on run length, weighted
        by reads, over every calibrated length (single sites included)."""
        points = [(L, self.own(L), sum(c.values()))
                  for L, c in sorted(self.counts.items()) if c]
        model: dict[int, tuple[float, float]] = {}
        for c in CLASSES:
            total = sum(w for _, _, w in points)
            if not total:
                model[c] = (0.0, 0.0)
                continue
            ys = [(L, math.log(p[c] / (1 - p[c])), w) for L, p, w in points]
            mx = sum(w * x for x, _, w in ys) / total
            my = sum(w * y for _, y, w in ys) / total
            sxx = sum(w * (x - mx) ** 2 for x, _, w in ys)
            sxy = sum(w * (x - mx) * (y - my) for x, y, w in ys)
            slope = sxy / sxx if sxx else 0.0
            model[c] = (slope, my - slope * mx)
        return model

    def source(self, length: int) -> str:
        """The profile `length` uses: its own (the length) or 'trend'."""
        return str(length) if length in self.lengths else "trend"

    def probability(self, length: int) -> dict[int, float]:
        if length in self.lengths:
            return self.own(length)
        raw = {c: 1 / (1 + math.exp(-(a * length + b)))
               for c, (a, b) in self.trend.items()}
        total = sum(raw.values())
        return {c: v / total for c, v in raw.items()}

    def log10_likelihood(self, observed: Histogram, length: int) -> float:
        p = self.probability(length)
        return sum(n * math.log10(p[self.clamp(k - length)])
                   for k, n in observed.items())


def spread(observed: Histogram, length: int) -> float:
    total = sum(observed.values())
    return sum(n for k, n in observed.items() if abs(k - length) > 1) / total


def score(observed: Histogram, consensus: int, proposed: int,
          profiles: Profiles, margin_min: float, min_reads: int
          ) -> dict[str, str]:
    depth = sum(observed.values())
    candidates = list(range(max(1, consensus - SPAN), consensus + SPAN + 1))
    delta = proposed - consensus
    valid = [L for L in candidates
             if L != consensus and (L - consensus - delta) % 3 == 0]
    row = dict.fromkeys(COLUMNS, "")
    row.update(depth=str(depth), valid=",".join(map(str, valid)))
    if depth < min_reads:
        row.update(status="few_reads")
        return row
    if not profiles.lengths:
        row.update(status="no_calibration")
        return row
    ll = {L: profiles.log10_likelihood(observed, L) for L in candidates}
    best_valid = max(valid, key=lambda L: (ll[L], -L))
    best_reads = max(candidates, key=lambda L: (ll[L], -L))
    other = max(v for L, v in ll.items() if L != best_valid)
    margin = (ll[best_valid] - other) / depth
    source = profiles.source(best_valid)
    p = profiles.probability(best_reads)
    expected = sum(v for d, v in p.items() if abs(d) > 1)
    observed_spread = spread(observed, best_reads)
    if best_reads not in profiles.lengths:
        wide = "n/a"
    elif (observed_spread >= WIDE_FOLD * expected
            and observed_spread >= WIDE_MIN):
        wide = "yes"
    else:
        wide = "no"
    if margin >= margin_min:
        status = "resolved"
    elif best_reads not in valid and margin <= -margin_min:
        status = "reads_disagree"
    else:
        status = "ambiguous"
    row.update(best_valid=str(best_valid), best_reads=str(best_reads),
               margin=f"{margin:.3f}", calibration=source,
               extrapolated="no" if source == str(best_valid) else "yes",
               spread=f"{observed_spread:.3f}",
               spread_expected=f"{expected:.3f}",
               wide=wide, status=status)
    return row


def combine(rows: list[dict[str, str]]) -> tuple[str, str]:
    """(site_status, resolved_length) over the tables' rows of one site."""
    resolved = {r["best_valid"] for r in rows if r["status"] == "resolved"}
    disagree = any(r["status"] == "reads_disagree" for r in rows)
    if len(resolved) > 1 or (resolved and disagree):
        return "conflict", ""
    if resolved:
        return "resolved", resolved.pop()
    return rows[0]["status"], ""


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--frame", required=True)
    parser.add_argument("--long-table")
    parser.add_argument("--short-table")
    parser.add_argument("--margin", type=float, default=0.05)
    parser.add_argument("--min-reads", type=int, default=10)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    frame = read_rows(args.frame)
    broken = {row["gene"] for row in frame}
    tables: list[tuple[str, Table, Profiles]] = []
    for label, path in (("long", args.long_table),
                        ("short", args.short_table)):
        if path:
            rows = read_rows(path)
            table = {(int(r["position"]), int(r["length"])):
                     histogram(r["counts"]) for r in rows}
            tables.append((label, table, Profiles(rows, broken)))

    out_rows: list[dict[str, str]] = []
    for set_row in frame:
        for change in filter(None, set_row.get("changes", "").split(";")):
            m = CHANGE.fullmatch(change)
            if not m:
                continue
            position, base = int(m[1]), m[2]
            consensus, proposed = int(m[3]), int(m[4])
            site_rows = []
            for label, table, profiles in tables:
                observed = table.get((position, consensus), {})
                row = score(observed, consensus, proposed, profiles,
                            args.margin, args.min_reads)
                row.update(gene=set_row["gene"], changes=set_row["changes"],
                           position=str(position), base=base,
                           consensus=str(consensus), reads=label)
                site_rows.append(row)
            if not site_rows:
                continue
            site_status, length = combine(site_rows)
            for row in site_rows:
                row.update(site_status=site_status, resolved_length=length)
            out_rows.extend(site_rows)

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in out_rows:
            out.write("\t".join(row[c] for c in COLUMNS) + "\n")
    resolved = sum(1 for r in out_rows if r["site_status"] == "resolved")
    print(f"{len(out_rows)} site rows; {resolved} resolved", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
