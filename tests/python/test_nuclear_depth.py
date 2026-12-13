"""Tests for bin/nuclear_depth.py (NUM-08, D37): the haploid nuclear depth
d, the median depth of 100 kb windows of the contigs >= 1 Mb (all windows
of all contigs when none is), from the primary and supplementary
alignments with MAPQ >= 20 of the reads with no mito alignment, outside
the masked mito copy."""

import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "nuclear_depth.py"
W = 100_000
COLUMNS = ["windows", "window_size", "contigs", "median", "q1", "q3"]


def paf(read: str, contig: str, tlen: int, tstart: int, tend: int,
        mapq: int = 60, kind: str = "P") -> str:
    block = tend - tstart
    return (f"{read}\t{block}\t0\t{block}\t+\t{contig}\t{tlen}\t{tstart}\t"
            f"{tend}\t{block}\t{block}\t{mapq}\ttp:A:{kind}\n")


def run(tmp_path: Path, contigs: dict[str, int], lines: list[str],
        classes: list[str] = (), mask: list[str] = ()) -> dict[str, str]:
    with gzip.open(tmp_path / "ref.fa.gz", "wt") as handle:
        for name, size in contigs.items():
            handle.write(f">{name} description\n")
            for i in range(0, size, 100_000):
                handle.write("A" * min(100_000, size - i) + "\n")
    (tmp_path / "r.paf").write_text("".join(lines))
    (tmp_path / "c.tsv").write_text(
        "read\tread_length\tquery_span\tidentity\tblock_length\t"
        "target_start\ttarget_end\tclass\n" + "".join(
            f"{r}\t0\t0\t0\t0\t0\t0\tmt\n" for r in classes))
    (tmp_path / "mask.tsv").write_text(
        "contig\tstart\tend\tidentity\n" + "".join(mask))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--reference",
         str(tmp_path / "ref.fa.gz"), "--paf", str(tmp_path / "r.paf"),
         "--classes", str(tmp_path / "c.tsv"),
         "--mask", str(tmp_path / "mask.tsv"),
         "--out", str(tmp_path / "d.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "d.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    assert len(out) == 2
    return dict(zip(COLUMNS, out[1].split("\t")))


def staircase(contig: str = "chrA", tlen: int = 1_000_000) -> list[str]:
    """Window i covered by i + 1 reads of 100 kb."""
    return [paf(f"w{i}_{k}", contig, tlen, i * W, (i + 1) * W)
            for i in range(10) for k in range(i + 1)]


def test_num08a_median_and_quartiles(tmp_path: Path) -> None:
    """NUM-08a depths 1..10 over ten windows: median 5.5; contigs under
    1 Mb are left out when one reaches it."""
    row = run(tmp_path, {"chrA": 1_000_000, "chrB": 500_000},
              staircase() + [paf("b", "chrB", 500_000, 0, 500_000)] * 50)
    assert row == {"windows": "10", "window_size": "100000",
                   "contigs": ">=1Mb", "median": "5.50", "q1": "2.75",
                   "q3": "8.25"}


def test_num08b_alignments_left_out(tmp_path: Path) -> None:
    """NUM-08b MAPQ < 20, secondary alignments and reads with a mito
    alignment (in the read-classes table) add no depth."""
    extra = [paf("lowq", "chrA", 1_000_000, 0, W, mapq=5)] * 20
    extra += [paf("sec", "chrA", 1_000_000, 0, W, kind="S")] * 20
    extra += [paf("mito_read", "chrA", 1_000_000, 0, W)] * 20
    extra += [paf("supp", "chrA", 1_000_000, 0, W, kind="P")]
    row = run(tmp_path, {"chrA": 1_000_000}, staircase() + extra,
              classes=["mito_read"])
    # window 0 goes from 1 to 2 (the supplementary alignment counts):
    # median and q1 unchanged; the 60 others would have moved them
    assert row["median"] == "5.50"
    assert row["q1"] == "2.75"


def test_num08c_masked_window_left_out(tmp_path: Path) -> None:
    """NUM-08c a window overlapping the masked mito copy is left out."""
    row = run(tmp_path, {"chrA": 1_000_000}, staircase(),
              mask=["chrA\t10001\t30000\t0.990\n"])
    assert (row["windows"], row["median"]) == ("9", "6.00")


def test_num08d_small_contigs_only(tmp_path: Path) -> None:
    """NUM-08d no contig of 1 Mb: all full windows of all contigs."""
    row = run(tmp_path, {"chrB": 550_000},
              [paf("b", "chrB", 550_000, 0, 500_000)] * 3)
    assert (row["windows"], row["contigs"], row["median"]) == (
        "5", "all", "3.00")


def test_num08e_alignment_across_windows(tmp_path: Path) -> None:
    """NUM-08e an alignment over a window boundary counts on both."""
    lines = [paf("x", "chrA", 1_000_000, 50_000, 150_000)] * 4
    row = run(tmp_path, {"chrA": 1_000_000}, lines)
    # windows 0 and 1 at 2x, eight at 0
    assert (row["median"], row["q3"]) == ("0.00", "0.50")
