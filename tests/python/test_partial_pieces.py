"""Tests for bin/partial_pieces.py (ASM-12): when no contig passes the
selection, the contigs carrying PCGs, their end depths, the read links
between their ends, and a 'partial' summary row."""

import subprocess
import sys
from pathlib import Path

import sample_summary

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "partial_pieces.py"
REPORT = ["contig", "length", "circular", "pcgs", "genes", "depth_start",
          "depth_end"]
LINKS = ["contig_a", "end_a", "contig_b", "end_b", "reads"]


def hit(contig: str, gene: str) -> str:
    return f"{contig}\tACC|{gene}|P1\t90\n"


def paf(read: str, contig: str, tlen: int, tstart: int, tend: int) -> str:
    return (f"{read}\t100\t0\t100\t+\t{contig}\t{tlen}\t{tstart}\t{tend}\t"
            f"100\t100\t60\n")


def run(tmp_path: Path, fasta: str, hits: str, alignments: str
        ) -> tuple[list[str], list[dict[str, str]], list[dict[str, str]],
                   dict[str, str]]:
    (tmp_path / "d.fa").write_text(fasta)
    (tmp_path / "h.tsv").write_text(hits)
    (tmp_path / "r.paf").write_text(alignments)
    out = {k: tmp_path / f"o.{k}" for k in ("fa", "tsv", "links", "sum")}
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--sample", "s1",
         "--fasta", str(tmp_path / "d.fa"), "--hits", str(tmp_path / "h.tsv"),
         "--paf", str(tmp_path / "r.paf"), "--out-fasta", str(out["fa"]),
         "--report", str(out["tsv"]), "--links", str(out["links"]),
         "--summary", str(out["sum"])], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    names = [line[1:].split()[0] for line in out["fa"].read_text().splitlines()
             if line.startswith(">")]
    report = out["tsv"].read_text().splitlines()
    assert report[0].split("\t") == REPORT
    links = out["links"].read_text().splitlines()
    assert links[0].split("\t") == LINKS
    summary = out["sum"].read_text().splitlines()
    assert summary[0].split("\t") == sample_summary.COLUMNS
    assert len(summary) == 2
    return (names,
            [dict(zip(REPORT, line.split("\t"))) for line in report[1:]],
            [dict(zip(LINKS, line.split("\t"))) for line in links[1:]],
            dict(zip(sample_summary.COLUMNS, summary[1].split("\t"))))


FASTA = (">a circular=true\n" + "A" * 6000 + "\n"
         ">b\n" + "C" * 9000 + "\n"
         ">n\n" + "G" * 500 + "\n")
HITS = (hit("a", "cox1") + hit("a", "cox2") + hit("b", "nad5")
        + hit("b", "nad4") + hit("b", "cox1") + hit("b", "nad4l"))


def test_asm12a_pieces_carry_pcgs_most_first(tmp_path: Path) -> None:
    """ASM-12a contigs with at least one PCG, most PCGs first; the others
    (n: no hit) are left out."""
    names, report, _, _ = run(tmp_path, FASTA, HITS, "")
    assert names == ["b", "a"]
    assert [(r["contig"], r["length"], r["circular"], r["pcgs"], r["genes"])
            for r in report] == [
        ("b", "9000", "no", "4", "cox1,nad4,nad4l,nad5"),
        ("a", "6000", "yes", "2", "cox1,cox2")]


def test_asm12b_end_depths(tmp_path: Path) -> None:
    """ASM-12b mean depth over the first and last 100 bp of each piece."""
    alignments = (paf("r1", "a", 6000, 0, 100) * 4      # 4x on a's start
                  + paf("r2", "a", 6000, 5950, 6000) * 2)  # 2x on half its end
    _, report, _, _ = run(tmp_path, FASTA, HITS, alignments)
    a = next(r for r in report if r["contig"] == "a")
    assert (a["depth_start"], a["depth_end"]) == ("4.0", "1.0")
    b = next(r for r in report if r["contig"] == "b")
    assert (b["depth_start"], b["depth_end"]) == ("0.0", "0.0")


def test_asm12c_mate_links_between_ends(tmp_path: Path) -> None:
    """ASM-12c a pair whose mates lie within 1,000 bp of two piece ends is
    one link (mates NAME/1, NAME/2); a mate far from both ends is not."""
    alignments = (paf("p1/1", "a", 6000, 5800, 5900)
                  + paf("p1/2", "b", 9000, 100, 200)
                  + paf("p2/1", "a", 6000, 5500, 5600)
                  + paf("p2/2", "b", 9000, 300, 400)
                  + paf("p3/1", "b", 9000, 8900, 9000)
                  + paf("p3/2", "a", 6000, 0, 100)
                  + paf("far/1", "a", 6000, 3000, 3100)
                  + paf("far/2", "b", 9000, 100, 200))
    _, _, links, _ = run(tmp_path, FASTA, HITS, alignments)
    assert [(r["contig_a"], r["end_a"], r["contig_b"], r["end_b"], r["reads"])
            for r in links] == [
        ("a", "end", "b", "start", "2"),
        ("a", "start", "b", "end", "1")]


def test_asm12d_long_read_split_across_pieces(tmp_path: Path) -> None:
    """ASM-12d a long read with alignments near the ends of two pieces is
    a link too."""
    alignments = (paf("long", "b", 9000, 8500, 9000)
                  + paf("long", "a", 6000, 0, 700))
    _, _, links, _ = run(tmp_path, FASTA, HITS, alignments)
    assert [(r["contig_a"], r["end_a"], r["contig_b"], r["end_b"], r["reads"])
            for r in links] == [("a", "start", "b", "end", "1")]


def test_asm12e_summary_row(tmp_path: Path) -> None:
    """ASM-12e the summary row: sample, source partial, the distinct PCGs
    over the pieces; the other fields empty."""
    _, _, _, row = run(tmp_path, FASTA, HITS, "")
    assert row["sample"] == "s1"
    assert row["source"] == "partial"
    assert row["pcgs"] == "5"     # cox1, cox2, nad4, nad4l, nad5
    assert all(row[c] == "" for c in sample_summary.COLUMNS
               if c not in ("sample", "source", "pcgs"))


def test_asm12f_no_piece(tmp_path: Path) -> None:
    """ASM-12f no contig with a PCG: empty FASTA, header-only tables, a
    summary row with 0 PCGs."""
    names, report, links, row = run(tmp_path, FASTA, "", "")
    assert (names, report, links) == ([], [], [])
    assert row["pcgs"] == "0"


def test_asm12g_links_within_one_assembler(tmp_path: Path) -> None:
    """ASM-12g in a pool each assembler gives its own copy of the pieces:
    reads land on either copy, so links are counted only between pieces of
    the same assembler (the pool's ASSEMBLER: prefix)."""
    fasta = (">go:s1\n" + "A" * 6000 + "\n>go:s2\n" + "C" * 9000 + "\n"
             ">mh:k1\n" + "A" * 6000 + "\n")
    hits = hit("go:s1", "cox1") + hit("go:s2", "nad5") + hit("mh:k1", "cox1")
    alignments = (paf("p1/1", "go:s1", 6000, 5800, 5900)
                  + paf("p1/2", "go:s2", 9000, 100, 200)
                  + paf("p2/1", "mh:k1", 6000, 5800, 5900)    # other copy
                  + paf("p2/2", "go:s1", 6000, 5850, 5950))
    _, _, links, _ = run(tmp_path, fasta, hits, alignments)
    assert [(r["contig_a"], r["end_a"], r["contig_b"], r["end_b"], r["reads"])
            for r in links] == [("go:s1", "end", "go:s2", "start", "1")]
