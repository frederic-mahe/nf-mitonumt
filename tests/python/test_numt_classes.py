"""Tests for bin/numt_classes.py (NUM-02, D37): each read classed by its
alignment with the longest block on the doubled final mitogenome: `mt`
(identity >= the platform's polish_min_identity, block >= 500),
`numt_like` (identity below it, block >= 300) or `other`."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "numt_classes.py"
L = 2000
COLUMNS = ["read", "read_length", "query_span", "identity", "block_length",
           "target_start", "target_end", "class"]


def paf(read: str, tstart: int, tend: int, matches: int, qlen: int = 3000,
        qstart: int = 0, strand: str = "+") -> str:
    block = tend - tstart
    qend = qstart + block
    return (f"{read}\t{qlen}\t{qstart}\t{qend}\t{strand}\tmito\t{2 * L}\t"
            f"{tstart}\t{tend}\t{matches}\t{block}\t60\ttp:A:P\t"
            f"cs:Z::{block}\n")


def run(tmp_path: Path, lines: list[str],
        identity: str = "0.95") -> list[dict[str, str]]:
    (tmp_path / "m.fa").write_text(">mito\n" + "ACGT" * (L // 4) + "\n")
    (tmp_path / "r.paf").write_text("".join(lines))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--paf", str(tmp_path / "r.paf"), "--min-identity", identity,
         "--out", str(tmp_path / "c.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "c.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    return [dict(zip(COLUMNS, line.split("\t"))) for line in out[1:]]


def test_num02a_classes(tmp_path: Path) -> None:
    """NUM-02a mt, numt_like and other by identity and block length."""
    rows = run(tmp_path, [
        paf("a_mt", 100, 700, 590),        # 0.983, 600 bp
        paf("b_numt", 100, 500, 340),      # 0.85, 400 bp
        paf("c_short_mt", 100, 450, 350),  # 1.0 but 350 bp < 500
        paf("d_short_numt", 100, 300, 170),  # 0.85, 200 bp < 300
    ])
    assert [(r["read"], r["class"]) for r in rows] == [
        ("a_mt", "mt"), ("b_numt", "numt_like"), ("c_short_mt", "other"),
        ("d_short_numt", "other")]
    assert rows[0]["identity"] == "0.9833"
    assert rows[0]["block_length"] == "600"


def test_num02b_identity_cut_is_the_platform_value(tmp_path: Path) -> None:
    """NUM-02b the cut is --min-identity (the platform's
    polish_min_identity): 0.90 at 0.85 is numt_like, at 0.88 mt."""
    lines = [paf("r", 100, 700, 540)]  # 0.90
    assert run(tmp_path, lines, "0.95")[0]["class"] == "numt_like"
    assert run(tmp_path, lines, "0.88")[0]["class"] == "mt"


def test_num02c_longest_block_wins(tmp_path: Path) -> None:
    """NUM-02c a read with several alignments is classed by the one with
    the longest block (a chimera: short mt piece, long NUMT piece)."""
    rows = run(tmp_path, [
        paf("r", 100, 400, 300, qstart=0),
        paf("r", 1000, 1800, 680, qstart=400),
    ])
    assert len(rows) == 1
    assert rows[0]["class"] == "numt_like"
    assert rows[0]["block_length"] == "800"


def test_num02d_target_folded_onto_the_circle(tmp_path: Path) -> None:
    """NUM-02d positions on the doubled sequence are folded, 1-based."""
    rows = run(tmp_path, [paf("r", 2100, 2700, 600)])
    assert (rows[0]["target_start"], rows[0]["target_end"]) == ("101", "700")
    rows = run(tmp_path, [paf("r", 1800, 2300, 500)])
    assert (rows[0]["target_start"], rows[0]["target_end"]) == ("1801", "300")


def test_num02e_sorted_by_read(tmp_path: Path) -> None:
    """NUM-02e rows sorted by read name, whatever the PAF order."""
    rows = run(tmp_path, [paf("z", 0, 600, 600), paf("a", 0, 600, 600)])
    assert [r["read"] for r in rows] == ["a", "z"]


def test_num02f_query_span(tmp_path: Path) -> None:
    """NUM-02f query_span is the best alignment's span on the read."""
    rows = run(tmp_path, [paf("r", 0, 600, 600, qlen=5000, qstart=1000)])
    assert rows[0]["read_length"] == "5000"
    assert rows[0]["query_span"] == "600"


def test_num02g_empty_paf(tmp_path: Path) -> None:
    """NUM-02g no alignment: a header-only table."""
    assert run(tmp_path, []) == []
