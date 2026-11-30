#!/usr/bin/env python3
"""One-row summary of a sample's result (RPT-01).

Built from files the pipeline already publishes; an input that was not
produced (no annotation, no polishing, curation off) leaves its columns
empty, meaning "not measured", not zero.

Columns: sample; length, rotated, refined, source (the mitogenome header);
circular (the selected contig in the contig report); pcgs (distinct
protein-coding genes in the MITOS2 BED), pcgs_split (genes MITOS2 splits
into parts, named _0/_1 or -a/-b: frameshifts), trnas, rrnas (distinct
names); polish_reads, numt_like_reads (class low_identity), partial_reads
(partial and low_identity_partial), mean_depth (aligned bases of the
polishing reads / length); homopolymer_flags (flagged rows of the
homopolymer table); trnas_rescued (tRNAs the rescue added).

RPT-02, from --select-paf (the polishing reads mapped to the doubled draft,
POL-04) and --read-stats (nanoq of the filtered reads): min_depth (lowest
depth of the polishing reads, folded onto the circle), junction_reads
(polishing reads crossing the draft's end-to-start point by at least
min(100, draft length / 4) bp on each side: support for the circle) and
mito_read_share (polishing reads / filtered reads).

  sample_summary.py --sample s --mitogenome s.mitogenome.fa \\
      --contigs s.contigs.tsv [--polish-table s.polish_reads.tsv] \\
      [--bed result.bed] [--homopolymers s.homopolymers.tsv] \\
      [--trna-rescue s.trna_rescue.tsv] --out s.summary.tsv

Standard library only.
"""

import argparse
import re
import sys
from typing import Optional

PCGS = {"atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
        "nad3", "nad4", "nad4l", "nad5", "nad6"}
COLUMNS = ["sample", "length", "circular", "source", "rotated", "refined",
           "pcgs", "pcgs_split", "trnas", "rrnas", "polish_reads",
           "numt_like_reads", "partial_reads", "mean_depth", "min_depth",
           "junction_reads", "mito_read_share", "homopolymer_flags",
           "trnas_rescued"]


def header_fields(header: str) -> dict[str, str]:
    return dict(re.findall(r"(\w+)=(\S+)", header))


def table(path: str) -> list[dict[str, str]]:
    with open(path) as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle
                 if line.strip()]
    if not lines:
        return []
    return [dict(zip(lines[0], row)) for row in lines[1:]]


def base_name(name: str) -> str:
    return re.sub(r"(_\d+)?(-[ab])?(?=\(|$)", "", name)


def gene_counts(path: str) -> dict[str, str]:
    names: list[str] = []
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                names.append(fields[3])
    pcgs = {base_name(n) for n in names if base_name(n) in PCGS}
    # MITOS2 marks the parts of one gene _0/_1 and/or -a/-b (frameshifts)
    split = sorted({base_name(n) for n in names
                    if base_name(n) in PCGS
                    and re.search(r"(_\d+|-[ab])$", n)})
    trnas = {base_name(n) for n in names if n.startswith("trn")}
    rrnas = {base_name(n) for n in names if n.startswith("rrn")}
    return {"pcgs": str(len(pcgs)), "pcgs_split": ",".join(split),
            "trnas": str(len(trnas)), "rrnas": str(len(rrnas))}


def junction_and_depth(paf: str, reads: set[str]) -> dict[str, str]:
    """min_depth and junction_reads from the polishing reads' hits on the
    doubled draft (target length 2 x L)."""
    spans: list[tuple[int, int]] = []
    half = 0
    with open(paf) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12 or f[0] not in reads:
                continue
            half = int(f[6]) // 2
            spans.append((int(f[7]), int(f[8])))
    if not half:
        return {}
    flank = min(100, half // 4)
    junction = sum(1 for s, e in spans if s <= half - flank
                   and e >= half + flank)
    diff = [0] * (half + 1)
    for s, e in spans:
        # the part on the first copy, then the part on the second copy
        # shifted back by one draft length
        for lo, hi in ((s, min(e, half)), (max(s, half) - half, e - half)):
            if hi > lo:
                diff[lo] += 1
                diff[hi] -= 1
    depth = 0
    lowest = None
    for i in range(half):
        depth += diff[i]
        lowest = depth if lowest is None else min(lowest, depth)
    return {"min_depth": str(lowest), "junction_reads": str(junction)}


def read_count(path: str) -> int:
    with open(path) as handle:
        for line in handle:
            m = re.match(r"Number of reads:\s+(\d+)", line)
            if m:
                return int(m.group(1))
    return 0


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sample", required=True)
    parser.add_argument("--mitogenome", required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--polish-table")
    parser.add_argument("--bed")
    parser.add_argument("--homopolymers")
    parser.add_argument("--trna-rescue")
    parser.add_argument("--select-paf")
    parser.add_argument("--read-stats")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    row = {column: "" for column in COLUMNS}
    row["sample"] = args.sample
    with open(args.mitogenome) as handle:
        header = handle.readline().strip()
        sequence = "".join(line.strip() for line in handle)
    fields = header_fields(header)
    row["length"] = str(len(sequence))
    for key in ("rotated", "refined", "source"):
        row[key] = fields.get(key, "")
    selected = [r for r in table(args.contigs) if r.get("selected") == "yes"]
    if selected:
        row["circular"] = selected[0].get("circular", "")
    if args.bed:
        row.update(gene_counts(args.bed))
    if args.polish_table:
        reads = table(args.polish_table)
        classes = [r.get("class", "") for r in reads]
        row["polish_reads"] = str(classes.count("polish"))
        row["numt_like_reads"] = str(classes.count("low_identity"))
        row["partial_reads"] = str(classes.count("partial")
                                   + classes.count("low_identity_partial"))
        aligned = sum(int(r["aligned_bp"]) for r in reads
                      if r.get("class") == "polish")
        row["mean_depth"] = (f"{aligned / len(sequence):.1f}"
                             if sequence else "")
    polish_ids = ({r["read"] for r in table(args.polish_table)
                   if r.get("class") == "polish"}
                  if args.polish_table else set())
    if args.select_paf and polish_ids:
        row.update(junction_and_depth(args.select_paf, polish_ids))
    if args.read_stats and args.polish_table:
        total = read_count(args.read_stats)
        if total:
            row["mito_read_share"] = f"{len(polish_ids) / total:.4f}"
    if args.homopolymers:
        row["homopolymer_flags"] = str(sum(1 for r in table(args.homopolymers)
                                           if r.get("flag")))
    if args.trna_rescue:
        row["trnas_rescued"] = str(sum(1 for r in table(args.trna_rescue)
                                       if r.get("action") == "added"))
    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        out.write("\t".join(row[c] for c in COLUMNS) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
