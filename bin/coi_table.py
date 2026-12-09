#!/usr/bin/env python3
"""Marker groups, copies per diploid genome and primer bias (COI-05, 06).

One row per group of amplicons: `mito` (the sample's own amplicon), each
reference with reads (COI-04), and each vsearch cluster of the other
reads (--clusters, a .uc file), named C01, C02, ... by size, then by the
centroid's name. Per group: reads and median identity (to the sample's
amplicon or the reference; to the centroid in a cluster, the centroid
itself counting 1).

Copies per diploid genome = 2 x (reads / f) / d: f = mito reads / mean
depth of the mt reads (NUM-02 classes) over the amplicon, folded onto the
circle (how many spanning reads one mtDNA depth unit gives); d = the
median of the nuclear depth table (NUM-08, --depth). The mito row gives
mito_depth, f, d and the mtDNA copies per diploid genome (2 x depth / d).
Without --depth, or without mito reads, the copies are empty.

Primer bias (COI-06), per primer: the median mismatches of the group's
reads at its site, and the share of its reads with a mismatch within 5
bases of the primer's 3' end (COI-03).

Rows: mito first, then by reads (most first), then by name.

  coi_table.py --fasta mito.fa --region s.coi_region.tsv \\
      --paf reads_vs_doubled.paf --classes s.read_classes.tsv \\
      --assignments s.coi_assign.tsv --clusters s.coi_clusters.uc \\
      --extract s.coi_reads.tsv [--depth s.nuclear_depth.tsv] \\
      --out s.coi_groups.tsv

Standard library only.
"""

import argparse
import statistics
from typing import Optional

from coi_extract import read_region
from numt_classes import mito_length, read_classes, read_paf
from numt_landscape import add_depth, to_depth

THREE_PRIME = 5
COLUMNS = ["group", "kind", "reads", "median_identity",
           "copies_per_diploid", "forward_median_mismatches",
           "forward_3prime_share", "reverse_median_mismatches",
           "reverse_3prime_share", "mito_depth", "f", "d",
           "mtdna_copies_per_diploid"]


def mt_depth_over(paf: str, classes: dict[str, str], length: int,
                  start: int, end: int) -> float:
    diff = [0] * (length + 1)
    for aln in read_paf(paf):
        if classes.get(aln.read) == "mt":
            add_depth(diff, aln.tstart, aln.tend, length)
    depth = to_depth(diff, length)
    span = [depth[i % length] for i in range(start, end)]
    return sum(span) / len(span) if span else 0.0


def read_clusters(path: str) -> list[tuple[str, list[tuple[str, float]]]]:
    """(centroid, [(read, identity)]) of each cluster of a .uc file."""
    members: dict[str, list[tuple[str, float]]] = {}
    centroid: dict[str, str] = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            if fields[0] == "S":
                centroid[fields[1]] = fields[8]
                members.setdefault(fields[1], []).append((fields[8], 1.0))
            elif fields[0] == "H":
                members.setdefault(fields[1], []).append(
                    (fields[8], float(fields[3]) / 100))
    return [(centroid[k], v) for k, v in members.items()]


def read_extract(path: str) -> dict[str, dict[str, str]]:
    with open(path) as handle:
        columns = next(handle).rstrip("\n").split("\t")
        return {row["read"]: row for row in
                (dict(zip(columns, line.rstrip("\n").split("\t")))
                 for line in handle)}


def amplicon_name(path: str) -> str:
    """The sample's amplicon name (`<sample>_mito`) in the region table."""
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "amplicon":
                return fields[1]
    return "mito"


def read_depth(path: Optional[str]) -> Optional[float]:
    if not path:
        return None
    with open(path) as handle:
        columns = next(handle).rstrip("\n").split("\t")
        row = dict(zip(columns, next(handle, "").rstrip("\n").split("\t")))
    value = row.get("median", "")
    return float(value) if value else None


def bias(reads: list[str], extract: dict[str, dict[str, str]],
         primer: str) -> tuple[str, str]:
    rows = [extract[r] for r in reads if r in extract]
    if not rows:
        return "", ""
    median = statistics.median(int(r[f"{primer}_mismatches"]) for r in rows)
    near = sum(1 for r in rows if r[f"{primer}_3prime_distance"] != ""
               and int(r[f"{primer}_3prime_distance"]) < THREE_PRIME)
    return f"{median:g}", f"{near / len(rows):.3f}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--region", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--classes", required=True)
    parser.add_argument("--assignments", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--extract", required=True)
    parser.add_argument("--depth")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    length = mito_length(args.fasta)
    region = read_region(args.region)
    start, end = region["amplicon"]
    if end <= start:
        end += length
    mito_depth = mt_depth_over(args.paf, read_classes(args.classes), length,
                               start, end)
    d = read_depth(args.depth)

    groups: dict[str, dict] = {}
    with open(args.assignments) as handle:
        next(handle, None)
        for line in handle:
            read, group, kind, identity = line.rstrip("\n").split("\t")
            g = groups.setdefault(group, {"kind": kind, "reads": []})
            g["reads"].append((read, float(identity)))
    mito_name = next((n for n, g in groups.items() if g["kind"] == "mito"),
                     None)
    if mito_name is None:
        mito_name = amplicon_name(args.region)
        groups[mito_name] = {"kind": "mito", "reads": []}
    clusters = sorted(read_clusters(args.clusters),
                      key=lambda c: (-len(c[1]), c[0]))
    for n, (_, reads) in enumerate(clusters, 1):
        groups[f"C{n:02d}"] = {"kind": "cluster", "reads": reads}

    extract = read_extract(args.extract)
    n_mito = len(groups[mito_name]["reads"])
    f = n_mito / mito_depth if mito_depth else None
    rows = []
    for name, g in groups.items():
        reads = [r for r, _ in g["reads"]]
        identities = [i for _, i in g["reads"]]
        copies = ""
        if g["kind"] != "mito" and f and d:
            copies = f"{2 * (len(reads) / f) / d:.1f}"
        fwd = bias(reads, extract, "forward")
        rev = bias(reads, extract, "reverse")
        row = [name, g["kind"], len(reads),
               f"{statistics.median(identities):.3f}" if identities else "",
               copies, *fwd, *rev, "", "", "", ""]
        if g["kind"] == "mito":
            row[-4:] = [f"{mito_depth:.1f}",
                        f"{f:.3f}" if f is not None else "",
                        f"{d:.2f}" if d is not None else "",
                        f"{2 * mito_depth / d:.1f}" if d else ""]
        rows.append(row)
    rows.sort(key=lambda r: (r[1] != "mito", -r[2], r[0]))
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            out.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
    main()
