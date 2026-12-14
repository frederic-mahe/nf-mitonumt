"""Tests for bin/final_annotation.py (CUR-09, D39): the final annotation
<sample>.mitogenome.bed is the last corrected BED of the sample (MITOS2's
when no correction ran) without MITOS2's origin calls (OH_*), as BED6
sorted by start, then end, then name."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "final_annotation.py"


def run(tmp_path: Path, bed: str) -> list[list[str]]:
    (tmp_path / "in.bed").write_text(bed)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--bed", str(tmp_path / "in.bed"),
         "--out-bed", str(tmp_path / "out.bed")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return [r.split("\t") for r in
            (tmp_path / "out.bed").read_text().splitlines()]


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
