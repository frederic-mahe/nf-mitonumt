"""Tests for bin/filter_bait_hits.py (RCR-08): a nucleotide-bait hit
recruits its read only when the read aligns to the bait over enough of its
length at enough identity, so reads carrying a short NUMT segment stay out
(F193 with F192 as bait: candidates 16,576 -> 10,863, mito reads kept)."""

import subprocess
import sys
from pathlib import Path

import filter_bait_hits as fbh

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "filter_bait_hits.py"


def paf(read: str, qlen: int, qs: int, qe: int, matches: int,
        block: int) -> str:
    return (f"{read}\t{qlen}\t{qs}\t{qe}\t+\tbait\t16000\t100\t"
            f"{100 + qe - qs}\t{matches}\t{block}\t60\n")


def run(tmp_path: Path, lines: str, *extra: str) -> list[str]:
    (tmp_path / "in.paf").write_text(lines)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--paf", str(tmp_path / "in.paf"),
         "--out", str(tmp_path / "out.paf"), *extra],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return (tmp_path / "out.paf").read_text().splitlines()


def test_rcr08a_a_mostly_aligned_close_read_is_kept(tmp_path: Path) -> None:
    out = run(tmp_path, paf("mito", 1000, 0, 950, 850, 960))
    assert [line.split("\t")[0] for line in out] == ["mito"]


def test_rcr08b_a_short_segment_is_dropped(tmp_path: Path) -> None:
    """A nuclear read with a 300-bp NUMT: 30% of it aligns."""
    assert run(tmp_path, paf("numt", 1000, 100, 400, 280, 300)) == []


def test_rcr08c_a_divergent_hit_is_dropped(tmp_path: Path) -> None:
    assert run(tmp_path, paf("old", 1000, 0, 1000, 700, 1000)) == []


def test_rcr08d_the_cut_offs_are_inclusive_and_settable(
        tmp_path: Path) -> None:
    line = paf("r", 1000, 0, 800, 800, 1000)        # 0.8 aligned, 0.8 id
    assert len(run(tmp_path, line)) == 1
    assert run(tmp_path, line, "--min-aligned-fraction", "0.81") == []
    assert run(tmp_path, line, "--min-identity", "0.81") == []


def test_rcr08e_any_passing_line_keeps_the_read_and_order_is_fixed(
        tmp_path: Path) -> None:
    lines = (paf("b", 1000, 0, 900, 880, 900)
             + paf("a", 1000, 0, 200, 190, 200)
             + paf("a", 1000, 0, 950, 900, 960))
    out = run(tmp_path, lines)
    assert [line.split("\t")[0] for line in out] == ["a", "b"]
    assert out == sorted(out)


def test_rcr08f_passes_helper() -> None:
    assert fbh.passes(paf("r", 100, 0, 90, 85, 90).split("\t"), 0.8, 0.8)
    assert not fbh.passes(paf("r", 100, 0, 50, 50, 50).split("\t"), 0.8, 0.8)
