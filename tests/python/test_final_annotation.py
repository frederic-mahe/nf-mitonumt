"""Tests for bin/final_annotation.py (CUR-09, D39): the final annotation
<sample>.mitogenome.bed is the last corrected BED of the sample (MITOS2's
when no correction ran) without MITOS2's origin calls (OH_*), plus a
`control_region` row over the longest stretch no gene, rRNA or tRNA
covers, as BED6 sorted by start, then end, then name."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "final_annotation.py"


def run(tmp_path: Path, bed: str, length: int = 20000,
        control: bool = False) -> list[list[str]]:
    """The output rows; the control_region rows only when `control`."""
    (tmp_path / "m.fa").write_text(">m\n" + "A" * length + "\n")
    (tmp_path / "in.bed").write_text(bed)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--bed", str(tmp_path / "in.bed"),
         "--out-bed", str(tmp_path / "out.bed")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = [r.split("\t") for r in
            (tmp_path / "out.bed").read_text().splitlines()]
    return rows if control else [r for r in rows
                                 if r[3] != "control_region"]


def test_cur09a_origin_calls_are_dropped(tmp_path: Path) -> None:
    bed = ("m\t0\t1529\tcox1\t9\t+\n"
           "m\t13569\t13710\tOH_0\t1.4e7\t+\n"
           "m\t13710\t13826\tOH_1\t1.1e7\t-\n"
           "m\t14163\t14230\ttrnM(cat)\t1e-9\t+\n")
    assert [r[3] for r in run(tmp_path, bed)] == ["cox1", "trnM(cat)"]


def test_cur09b_rows_are_kept_as_they_are(tmp_path: Path) -> None:
    """Names carry the corrections' marks (CUR-02, CUR-03)."""
    bed = ("m\t0\t1493\tcox1 (TA- stop)\t9\t+\n"
           "m\t12740\t13560\trrnS (5' end approximate)\t0\t-\n")
    assert run(tmp_path, bed) == [r.split("\t") for r in bed.splitlines()]


def test_cur09c_sorted_by_start_end_name(tmp_path: Path) -> None:
    bed = ("m\t4893\t4962\ttrnF(gaa)\t0\t-\n"
           "m\t2621\t3287\tatp6\t0\t+\n"
           "m\t2466\t2628\tatp8\t0\t+\n"
           "m\t2466\t2500\tatp8b\t0\t+\n")
    assert [r[3] for r in run(tmp_path, bed)] == [
        "atp8b", "atp8", "atp6", "trnF(gaa)"]


def test_cur09d_bed6_only(tmp_path: Path) -> None:
    rows = run(tmp_path, "m\t0\t10\tcox1\t9\t+\textra\n\n")
    assert rows == [["m", "0", "10", "cox1", "9", "+"]]


def test_cur09e_control_region_is_the_longest_uncovered_stretch(
        tmp_path: Path) -> None:
    """M25: rrnS ends at 13,560, trnM starts at 14,163; MITOS2's OH calls
    in between do not count."""
    bed = ("m\t0\t1529\tcox1\t9\t+\n"
           "m\t1529\t2000\tcox2\t9\t+\n"
           "m\t2000\t12740\tnad5\t9\t-\n"
           "m\t12740\t13560\trrnS\t0\t-\n"
           "m\t13569\t13710\tOH_0\t1.4e7\t+\n"
           "m\t14163\t14230\ttrnM(cat)\t1e-9\t+\n"
           "m\t14230\t15815\tnad2\t9\t+\n")
    rows = run(tmp_path, bed, length=15815, control=True)
    assert ["m", "13560", "14163", "control_region", "0", "."] in rows
    assert [r[3] for r in rows].count("control_region") == 1
    assert "OH_0" not in [r[3] for r in rows]


def test_cur09f_a_wrapping_control_region_is_two_rows(
        tmp_path: Path) -> None:
    bed = ("m\t100\t1000\tcox1\t9\t+\n"
           "m\t1000\t9900\tnad5\t9\t-\n")
    rows = run(tmp_path, bed, length=10000, control=True)
    assert [r for r in rows if r[3] == "control_region"] == [
        ["m", "0", "100", "control_region", "0", "."],
        ["m", "9900", "10000", "control_region", "0", "."]]


def test_cur09g_no_control_region_when_everything_is_covered(
        tmp_path: Path) -> None:
    rows = run(tmp_path, "m\t0\t100\tcox1\t9\t+\n", length=100,
               control=True)
    assert [r[3] for r in rows] == ["cox1"]
