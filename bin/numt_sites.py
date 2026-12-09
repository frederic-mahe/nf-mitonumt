#!/usr/bin/env python3
"""NUMT insertion sites on a congener genome (NUM-06, NUM-07, D37).

The flanks (NUM-05) are mapped to --nuclear_reference (PAF). Per flank,
among its alignments with MAPQ >= 20, outside the masked mito copy
(NUM-04), that reach within 50 bp of the junction end (the flank's end
for a left flank, its start for a right one), the one with the most
matches gives the genome junction: for a left flank its high end on the
genome (+) or low end (-); for a right flank the reverse. Flanks with a
BLAST hit of >= 80 bp to the final mitogenome (--mitolike, tabular) are
left out: they are still mito-like.

Junctions are clustered per (contig, relative strand: genome strand ==
mito strand) by single linkage: <= 100 bp apart on the genome and <= 100
bp on the circular mitogenome. A cluster needs >= 2 molecules. Clusters
on one contig whose median genome positions lie within 20 kb of the
site's last one make one site.

Molecules (NUM-07): two reads are one molecule when they share a `pi`
tag (pieces of a split read; or one is the other's parent), or when they
come from the same channel, the second starting <= 10 s after the first
ends (st + du) with lengths within 10% (a duplex pair). When every flank
has a channel and a start time, a site is kept only if its reads come
from >= 2 channels (molecule_control `channels`); else every read is a
molecule, no site is dropped by channel (`none`, channels empty).

Sites are numbered S001, ... by contig, then start. Positions 1-based.
in_reference: a reference NUMT (NUM-04) on the contig within 500 bp of
the site; reference_identity is the best pident of those.

  numt_sites.py --fasta mito.fa --flanks s.flanks.tsv \\
      --paf flanks_vs_ref.paf --mask s.reference_mito_copy.tsv \\
      --mitolike flanks_vs_mito.blast.tsv \\
      --reference-numts s.reference_numts.tsv \\
      --out-sites s.numt_sites.tsv --out-reads s.numt_site_reads.tsv

Standard library only.
"""

import argparse
import statistics
from datetime import datetime
from typing import NamedTuple, Optional

from mito_copy_mask import overlaps, read_mask
from numt_classes import mito_length, read_paf

MIN_MAPQ = 20
MAX_REACH = 50
MIN_MITOLIKE = 80
GENOME_TOLERANCE = 100
MITO_TOLERANCE = 100
SITE_WINDOW = 20000
REFERENCE_PAD = 500
DUPLEX_GAP = 10.0
DUPLEX_LENGTH = 0.1
SITE_COLUMNS = ["site", "contig", "start", "end", "junctions", "reads",
                "molecules", "channels", "mito_junctions",
                "median_identity", "max_mito_segment", "both_ends",
                "in_reference", "reference_identity", "molecule_control"]
READ_COLUMNS = ["site", "read", "side", "contig", "genome_position",
                "mito_position", "identity"]


class Flank(NamedTuple):
    flank: str
    read: str
    read_length: int
    side: str
    mito_strand: str
    mito_junction: int
    identity: float
    mito_aligned: int
    channel: str
    start: Optional[float]
    duration: Optional[float]
    parent: str


class Junction(NamedTuple):
    flank: Flank
    contig: str
    position: int
    relative: str


def seconds(value: str) -> Optional[float]:
    if not value:
        return None
    try:
        return datetime.fromisoformat(value).timestamp()
    except ValueError:
        return None


def read_flanks(path: str) -> dict[str, Flank]:
    flanks = {}
    with open(path) as handle:
        columns = next(handle).rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(columns, line.rstrip("\n").split("\t")))
            flanks[row["flank"]] = Flank(
                row["flank"], row["read"], int(row["read_length"]),
                row["side"], row["mito_strand"], int(row["mito_junction"]),
                float(row["read_identity"]), int(row["mito_aligned"]),
                row["channel"], seconds(row["start_time"]),
                float(row["duration"]) if row["duration"] else None,
                row["parent"])
    return flanks


def mitolike_flanks(path: str) -> set[str]:
    found = set()
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4 and int(fields[3]) >= MIN_MITOLIKE:
                found.add(fields[0])
    return found


def junctions(paf: str, flanks: dict[str, Flank], masked: list,
              mitolike: set[str]) -> list[Junction]:
    best: dict[str, tuple[int, Junction]] = {}
    for aln in read_paf(paf):
        flank = flanks.get(aln.read)
        if flank is None or aln.read in mitolike or aln.mapq < MIN_MAPQ:
            continue
        if overlaps(aln.target, aln.tstart, aln.tend, masked):
            continue
        if flank.side == "L":
            if aln.qlen - aln.qend > MAX_REACH:
                continue
            position = aln.tend if aln.strand == "+" else aln.tstart
        else:
            if aln.qstart > MAX_REACH:
                continue
            position = aln.tstart if aln.strand == "+" else aln.tend
        relative = "+" if aln.strand == flank.mito_strand else "-"
        if aln.read not in best or aln.matches > best[aln.read][0]:
            best[aln.read] = (aln.matches, Junction(flank, aln.target,
                                                    position, relative))
    return [best[name][1] for name in sorted(best)]


def mito_distance(a: int, b: int, length: int) -> int:
    d = abs(a - b) % length
    return min(d, length - d)


def cluster(junction_list: list[Junction], length: int
            ) -> list[list[Junction]]:
    groups: dict[tuple[str, str], list[Junction]] = {}
    for j in junction_list:
        groups.setdefault((j.contig, j.relative), []).append(j)
    clusters = []
    for key in sorted(groups):
        js = sorted(groups[key], key=lambda j: (j.position, j.flank.flank))
        used = [False] * len(js)
        for i in range(len(js)):
            if used[i]:
                continue
            members = [i]
            used[i] = True
            k = 0
            while k < len(members):
                a = js[members[k]]
                for t in range(len(js)):
                    if (not used[t]
                            and abs(js[t].position - a.position)
                            <= GENOME_TOLERANCE
                            and mito_distance(js[t].flank.mito_junction,
                                              a.flank.mito_junction, length)
                            <= MITO_TOLERANCE):
                        used[t] = True
                        members.append(t)
                k += 1
            clusters.append([js[m] for m in sorted(members)])
    return clusters


def same_molecule(a: Flank, b: Flank) -> bool:
    if a.parent and (a.parent == b.parent or a.parent == b.read):
        return True
    if b.parent and b.parent == a.read:
        return True
    if not a.channel or a.channel != b.channel:
        return False
    if None in (a.start, a.duration, b.start, b.duration):
        return False
    first, second = (a, b) if a.start <= b.start else (b, a)
    gap = second.start - (first.start + first.duration)
    longest = max(a.read_length, b.read_length)
    return (0 <= gap <= DUPLEX_GAP
            and abs(a.read_length - b.read_length) <= DUPLEX_LENGTH * longest)


def molecules(reads: list[Flank], control: bool) -> int:
    """Groups of reads linked by same_molecule (connected components)."""
    unique = {f.read: f for f in reads}
    if not control:
        return len(unique)
    names = sorted(unique)
    parent = {n: n for n in names}

    def find(n: str) -> str:
        while parent[n] != n:
            parent[n] = parent[parent[n]]
            n = parent[n]
        return n

    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if same_molecule(unique[a], unique[b]):
                parent[find(a)] = find(b)
    return len({find(n) for n in names})


def reference_hits(path: str) -> list[tuple[str, int, int, float]]:
    hits = []
    with open(path) as handle:
        next(handle, None)
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 10:
                low, high = sorted((int(fields[8]), int(fields[9])))
                hits.append((fields[1], low, high, float(fields[2])))
    return hits


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--flanks", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--mask", required=True)
    parser.add_argument("--mitolike", required=True)
    parser.add_argument("--reference-numts", required=True)
    parser.add_argument("--out-sites", required=True)
    parser.add_argument("--out-reads", required=True)
    args = parser.parse_args()

    length = mito_length(args.fasta)
    flanks = read_flanks(args.flanks)
    control = bool(flanks) and all(f.channel and f.start is not None
                                   for f in flanks.values())
    found = junctions(args.paf, flanks, read_mask(args.mask),
                      mitolike_flanks(args.mitolike))
    kept = [c for c in cluster(found, length)
            if molecules([j.flank for j in c], control) >= 2]
    kept.sort(key=lambda c: (c[0].contig,
                             statistics.median(j.position for j in c)))

    sites: list[dict] = []
    for c in kept:
        position = statistics.median(j.position for j in c)
        if (sites and sites[-1]["contig"] == c[0].contig
                and position - sites[-1]["last"] <= SITE_WINDOW):
            site = sites[-1]
            site["clusters"].append(c)
            site["last"] = max(site["last"], position)
        else:
            sites.append({"contig": c[0].contig, "first": position,
                          "last": position, "clusters": [c]})

    hits = reference_hits(args.reference_numts)
    rows = []
    for site in sites:
        members = [j for c in site["clusters"] for j in c]
        reads = [j.flank for j in members]
        channels = {f.channel for f in reads}
        if control and len(channels) < 2:
            continue
        start = int(site["first"]) + 1
        end = int(site["last"]) + 1
        near = [h[3] for h in hits if h[0] == site["contig"]
                and h[1] - REFERENCE_PAD <= end
                and start <= h[2] + REFERENCE_PAD]
        mito = sorted({int(statistics.median(j.flank.mito_junction
                                             for j in c))
                       for c in site["clusters"]})
        rows.append(({
            "contig": site["contig"], "start": start, "end": end,
            "junctions": len(site["clusters"]),
            "reads": len({f.read for f in reads}),
            "molecules": molecules(reads, control),
            "channels": len(channels) if control else "",
            "mito_junctions": ",".join(str(m) for m in mito),
            "median_identity":
                f"{statistics.median(f.identity for f in reads):.3f}",
            "max_mito_segment": max(f.mito_aligned for f in reads),
            "both_ends": "yes" if len(site["clusters"]) >= 2 else "no",
            "in_reference": "yes" if near else "no",
            "reference_identity": f"{max(near):.1f}" if near else "",
            "molecule_control": "channels" if control else "none",
        }, members))
    rows.sort(key=lambda r: (r[0]["contig"], r[0]["start"]))

    with open(args.out_sites, "w") as out_sites, \
            open(args.out_reads, "w") as out_reads:
        out_sites.write("\t".join(SITE_COLUMNS) + "\n")
        out_reads.write("\t".join(READ_COLUMNS) + "\n")
        for n, (row, members) in enumerate(rows, 1):
            row["site"] = f"S{n:03d}"
            out_sites.write("\t".join(str(row[c]) for c in SITE_COLUMNS)
                            + "\n")
            for j in sorted(members, key=lambda j: (j.flank.read,
                                                    j.flank.side)):
                out_reads.write("\t".join(str(x) for x in [
                    row["site"], j.flank.read, j.flank.side, j.contig,
                    j.position + 1, j.flank.mito_junction,
                    f"{j.flank.identity:.3f}"]) + "\n")


if __name__ == "__main__":
    main()
