"""Tests for bin/filter_bait_density.py (RCR-06): keep a read recruited by
the protein bait only when its DIAMOND hits cover at least a fraction of
its length. A mito read carries genes along most of its length; a nuclear
read with a NUMT carries one short mito segment."""

import gzip
import subprocess
import sys
from pathlib import Path

import filter_bait_density as fbd

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "filter_bait_density.py"


def hit(read: str, qstart: int, qend: int, gene: str = "cox1") -> str:
    return (f"{read}\tNC_1|{gene}|YP_1\t80.0\t100\t{qstart}\t{qend}\t1\t100\t"
            f"1e-50\t200.0\n")


def fastq(reads: dict[str, int]) -> str:
    return "".join(f"@{name} extra words\n{'A' * n}\n+\n{'!' * n}\n"
                   for name, n in reads.items())


def run(tmp_path: Path, reads: dict[str, int], hits: str, density: str,
        gz: bool = True) -> tuple[subprocess.CompletedProcess, list[str],
                                  list[list[str]]]:
    path = tmp_path / ("r.fastq.gz" if gz else "r.fastq")
    if gz:
        path.write_bytes(gzip.compress(fastq(reads).encode()))
    else:
        path.write_text(fastq(reads))
    (tmp_path / "h.tsv").write_text(hits)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--reads", str(path), "--hits",
         str(tmp_path / "h.tsv"), "--min-density", density, "--table",
         str(tmp_path / "t.tsv"), "--out", str(tmp_path / "kept.tsv")],
        capture_output=True, text=True)
    kept = []
    table = []
    if result.returncode == 0:
        kept = (tmp_path / "kept.tsv").read_text().splitlines()
        table = [r.split("\t")
                 for r in (tmp_path / "t.tsv").read_text().splitlines()]
    return result, kept, table


def test_rcr06a_dense_reads_keep_their_hits_sparse_reads_are_dropped(
        tmp_path: Path) -> None:
    hits = (hit("mito", 1, 600) + hit("mito", 700, 900, "cox2")
            + hit("numt", 5001, 5300))
    result, kept, _ = run(tmp_path, {"mito": 1000, "numt": 20000}, hits,
                          "0.4")
    assert result.returncode == 0, result.stderr
    assert kept == [hit("mito", 1, 600).rstrip("\n"),
                    hit("mito", 700, 900, "cox2").rstrip("\n")]


def test_rcr06b_density_is_the_union_of_hit_spans_on_either_strand(
        tmp_path: Path) -> None:
    """Overlapping hits count once; minus-strand hits (qstart > qend)
    count their span."""
    hits = hit("r", 1, 500) + hit("r", 300, 700) + hit("r", 1000, 801)
    _, _, table = run(tmp_path, {"r": 1000}, hits, "0.4")
    assert table[0] == ["read", "length", "covered_bp", "density", "kept"]
    assert table[1] == ["r", "1000", "900", "0.9000", "yes"]


def test_rcr06c_the_cut_off_is_inclusive(tmp_path: Path) -> None:
    _, kept, _ = run(tmp_path, {"r": 1000}, hit("r", 1, 400), "0.4")
    assert len(kept) == 1
    _, kept, _ = run(tmp_path, {"r": 1000}, hit("r", 1, 399), "0.4")
    assert kept == []


def test_rcr06d_table_lists_every_hit_read_sorted(tmp_path: Path) -> None:
    hits = hit("b", 1, 100) + hit("a", 1, 900)
    _, _, table = run(tmp_path, {"a": 1000, "b": 1000, "c": 500}, hits,
                      "0.5")
    assert [row[0] for row in table[1:]] == ["a", "b"]
    assert [row[-1] for row in table[1:]] == ["yes", "no"]


def test_rcr06e_kept_lines_are_sorted_whatever_the_input_order(
        tmp_path: Path) -> None:
    lines = [hit("z", 1, 900), hit("a", 1, 900), hit("m", 1, 900)]
    _, kept1, _ = run(tmp_path, {"a": 1000, "m": 1000, "z": 1000},
                      "".join(lines), "0.5")
    _, kept2, _ = run(tmp_path, {"a": 1000, "m": 1000, "z": 1000},
                      "".join(reversed(lines)), "0.5")
    assert kept1 == kept2 == sorted(kept1)


def test_rcr06f_plain_fastq_is_read_too(tmp_path: Path) -> None:
    _, kept, _ = run(tmp_path, {"r": 100}, hit("r", 1, 90), "0.5", gz=False)
    assert len(kept) == 1


def test_rcr06g_a_hit_read_missing_from_the_reads_is_an_error(
        tmp_path: Path) -> None:
    result, _, _ = run(tmp_path, {"r": 100}, hit("ghost", 1, 90), "0.5")
    assert result.returncode == 1
    assert "ghost" in result.stderr


def test_rcr06h_union_helper() -> None:
    assert fbd.covered([(0, 10), (5, 20), (30, 40)]) == 30
    assert fbd.covered([]) == 0
