"""Tests for bin/numt_flanks.py (NUM-05, D37): the nuclear flanks (>= 300
bp) of the reads that carry a mito-like segment, with the mito junction
position and the read's header tags (ch, st, du, pi)."""

import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "numt_flanks.py"
L = 2000
COLUMNS = ["flank", "read", "read_length", "side", "flank_length",
           "mito_strand",
           "mito_junction", "read_identity", "mito_aligned", "channel",
           "start_time", "duration", "parent"]


def paf(read: str, qlen: int, qstart: int, qend: int, tstart: int,
        matches: int, strand: str = "+") -> str:
    block = qend - qstart
    return (f"{read}\t{qlen}\t{qstart}\t{qend}\t{strand}\tmito\t{2 * L}\t"
            f"{tstart}\t{tstart + block}\t{matches}\t{block}\t60\t"
            "tp:A:P\n")


def seq(n: int, base: str) -> str:
    return base * n


def run(tmp_path: Path, lines: list[str], reads: list[tuple[str, str]]
        ) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    (tmp_path / "m.fa").write_text(">mito\n" + "ACGT" * (L // 4) + "\n")
    (tmp_path / "r.paf").write_text("".join(lines))
    with gzip.open(tmp_path / "r.fq.gz", "wt") as handle:
        for header, sequence in reads:
            handle.write(f"@{header}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--paf", str(tmp_path / "r.paf"), "--min-identity", "0.95",
         "--reads", str(tmp_path / "r.fq.gz"),
         "--out-tsv", str(tmp_path / "f.tsv"),
         "--out-fasta", str(tmp_path / "f.fa")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "f.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    rows = [dict(zip(COLUMNS, line.split("\t"))) for line in out[1:]]
    fasta = (tmp_path / "f.fa").read_text().splitlines()
    seqs = dict(zip([h[1:] for h in fasta[0::2]], fasta[1::2]))
    return {r["flank"]: r for r in rows}, seqs


READ = seq(500, "A") + seq(1000, "C") + seq(500, "G")


def test_num05a_both_flanks(tmp_path: Path) -> None:
    """NUM-05a a NUMT-like segment in the middle of a read: a left and a
    right flank, with the mito positions at the junctions (1-based)."""
    rows, seqs = run(tmp_path, [paf("r1", 2000, 500, 1500, 100, 850)],
                     [("r1", READ)])
    assert list(rows) == ["r1|L", "r1|R"]
    left, right = rows["r1|L"], rows["r1|R"]
    assert (left["side"], left["flank_length"], left["mito_junction"]) == (
        "L", "500", "101")
    assert (right["flank_length"], right["mito_junction"]) == ("500", "1100")
    assert left["mito_strand"] == "+"
    assert left["read_identity"] == "0.8500"
    assert left["mito_aligned"] == "1000"
    assert left["read_length"] == "2000"
    assert seqs["r1|L"] == seq(500, "A")
    assert seqs["r1|R"] == seq(500, "G")


def test_num05b_short_flank_left_out(tmp_path: Path) -> None:
    """NUM-05b a flank under 300 bp is not reported."""
    rows, _ = run(tmp_path, [paf("r1", 1800, 299, 1299, 100, 850)],
                  [("r1", seq(1800, "A"))])
    assert list(rows) == ["r1|R"]


def test_num05c_which_reads(tmp_path: Path) -> None:
    """NUM-05c under 300 aligned bases: no flank; an mt-identity segment
    under 500 bp: no flank; an mt-identity segment of 500 bp or more
    (a chimera, or a recent NUMT): flanks."""
    rows, _ = run(tmp_path, [
        paf("short", 2000, 500, 790, 100, 250),
        paf("mt_short", 2000, 500, 950, 100, 450),
        paf("mt_long", 2000, 500, 1100, 100, 600),
    ], [("short", READ), ("mt_short", READ), ("mt_long", READ)])
    assert sorted({r["read"] for r in rows.values()}) == ["mt_long"]


def test_num05d_minus_strand_and_outermost_alignments(tmp_path: Path) -> None:
    """NUM-05d with several alignments, the outermost ones set the flanks;
    identity over all; on the minus strand the junction on the read's left
    is the alignment's high end on the mitogenome."""
    rows, _ = run(tmp_path, [
        paf("r1", 3000, 400, 1000, 1500, 510, "-"),
        paf("r1", 3000, 1000, 2600, 1800, 1360, "+"),
    ], [("r1", seq(3000, "T"))])
    left, right = rows["r1|L"], rows["r1|R"]
    assert left["mito_strand"] == "-"
    assert left["mito_junction"] == "100"       # (1500 + 600 - 1) % L + 1
    assert right["mito_strand"] == "+"
    assert right["mito_junction"] == "1400"     # (1800 + 1600 - 1) % L + 1
    assert left["read_identity"] == "0.8500"
    assert left["mito_aligned"] == "2200"


def test_num05e_header_tags(tmp_path: Path) -> None:
    """NUM-05e Dorado tags ch, st, du, pi are carried; absent: empty."""
    rows, _ = run(tmp_path, [paf("r1", 2000, 500, 1500, 100, 850),
                             paf("r2", 2000, 500, 1500, 100, 850)],
                  [("r1\tqs:f:20\tch:i:96\tst:Z:2026-12-08T10:57:37.25+01:00"
                    "\tdu:f:1.17\tpi:Z:p1", READ), ("r2", READ)])
    r1, r2 = rows["r1|L"], rows["r2|L"]
    assert (r1["channel"], r1["start_time"], r1["duration"], r1["parent"]) \
        == ("96", "2026-12-08T10:57:37.25+01:00", "1.17", "p1")
    assert (r2["channel"], r2["start_time"], r2["duration"], r2["parent"]) \
        == ("", "", "", "")


def test_num05f_sorted(tmp_path: Path) -> None:
    """NUM-05f rows sorted by flank id, whatever the read order."""
    rows, _ = run(tmp_path, [paf("b", 2000, 500, 1500, 100, 850),
                             paf("a", 2000, 500, 1500, 100, 850)],
                  [("b", READ), ("a", READ)])
    assert list(rows) == ["a|L", "a|R", "b|L", "b|R"]
