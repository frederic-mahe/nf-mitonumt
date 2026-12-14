"""Tests for bin/trna_realign.py (CUR-08, D39): a tRNA shorter than 60 bp
takes the tRNAscan-SE call of the same name, else the best hit of its own
covariance model (cmsearch) overlapping it on its strand with E <= 1e-3,
when longer; a call still under 60 bp is kept and flagged `short`. The
F193 trnE (31 bp in MITOS2, 70 bp from its model) and trnD (55 bp either
way) cases."""

import subprocess
import sys
from pathlib import Path

import trna_realign as tr

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "trna_realign.py"

TRNASCAN_HEADER = (
    "Sequence\t\ttRNA \tBounds\ttRNA\tAnti\tIntron Bounds\tInf\t\n"
    "Name    \ttRNA #\tBegin\tEnd  \tType\tCodon\tBegin\tEnd\tScore\tNote\n"
    "--------\t------\t-----\t------\t----\t-----\t-----\t----\t------"
    "\t------\n")


def trnascan(rows: list[tuple[int, int, str, str]]) -> str:
    return TRNASCAN_HEADER + "".join(
        f"m\t{i + 1}\t{b}\t{e}\t{aa}\t{ac}\t0\t0\t20.0\t\n"
        for i, (b, e, aa, ac) in enumerate(rows))


def cm_row(model: str, lo: int, hi: int, strand: str, evalue: str) -> str:
    """One cmsearch --tblout row; lo/hi 1-based, inclusive."""
    a, b = (lo, hi) if strand == "+" else (hi, lo)
    return (f"m - {model} - cm 1 70 {a} {b} {strand} no 1 0.30 0.0 30.0 "
            f"{evalue} ! -\n")


def run(tmp_path: Path, bed: str, trnas: list, cm: str) -> tuple[list, list]:
    (tmp_path / "in.bed").write_text(bed)
    (tmp_path / "t.txt").write_text(trnascan(trnas))
    (tmp_path / "cm.tbl").write_text(cm)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--bed", str(tmp_path / "in.bed"),
         "--trnascan", str(tmp_path / "t.txt"),
         "--cmsearch", str(tmp_path / "cm.tbl"),
         "--out-bed", str(tmp_path / "out.bed"),
         "--report", str(tmp_path / "r.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    bed_rows = [r.split("\t") for r in
                (tmp_path / "out.bed").read_text().splitlines()]
    report = [r.split("\t") for r in
              (tmp_path / "r.tsv").read_text().splitlines()]
    return bed_rows, report


def test_cur08a_model_names_follow_mitos2() -> None:
    assert tr.model_name("trnD(gtc)") == "trnD"
    assert tr.model_name("trnL1(tag)") == "trnL1"
    assert tr.model_name("trnS2(tga)") == "trnS2"


def test_cur08b_long_trnas_and_other_features_are_untouched(
        tmp_path: Path) -> None:
    bed = ("m\t0\t1500\tcox1\t0\t+\n"
           "m\t1500\t1568\ttrnL2(taa)\t0\t+\n"
           "m\t13569\t13710\tOH_0\t0\t+\n")
    rows, report = run(tmp_path, bed, [(1502, 1560, "Leu", "TAA")],
                       cm_row("trnL2", 1490, 1570, "+", "1e-9"))
    assert rows == [r.split("\t") for r in bed.splitlines()]
    assert report == [["feature", "mitos2_start", "mitos2_end", "strand",
                       "new_start", "new_end", "source", "evalue",
                       "flag"]]


def test_cur08c_short_trna_takes_the_trnascan_call(tmp_path: Path) -> None:
    bed = "m\t2414\t2469\ttrnD(gtc)\t7e-05\t+\n"
    rows, report = run(tmp_path, bed, [(2416, 2484, "Asp", "GTC")],
                       cm_row("trnD", 2400, 2490, "+", "1e-9"))
    assert rows == [["m", "2415", "2484", "trnD(gtc)", "7e-05", "+"]]
    assert report[1] == ["trnD(gtc)", "2415", "2469", "+", "2416", "2484",
                         "trnascan", "", ""]


def test_cur08d_else_its_own_model_on_its_strand(tmp_path: Path) -> None:
    """F193 trnE: 4834-4864 in MITOS2, 4825-4894 from trnE.cm."""
    bed = ("m\t4832\t4864\ttrnE(ttc)\t0.0016\t+\n"
           "m\t8418\t8486\ttrnP(tgg)\t3e-11\t-\n")
    cm = (cm_row("trnD", 4820, 4895, "+", "1e-9")      # another model
          + cm_row("trnE", 4825, 4894, "-", "1e-9")    # other strand
          + cm_row("trnE", 4825, 4894, "+", "1.5e-05")
          + cm_row("trnE", 8419, 8486, "-", "6.2e-04"))  # no overlap
    rows, report = run(tmp_path, bed, [], cm)
    assert rows[0] == ["m", "4824", "4894", "trnE(ttc)", "0.0016", "+"]
    assert report[1] == ["trnE(ttc)", "4833", "4864", "+", "4825", "4894",
                         "cm", "1.5e-05", ""]


def test_cur08e_minus_strand_hits_read_from_high_to_low(
        tmp_path: Path) -> None:
    bed = "m\t1000\t1040\ttrnY(gta)\t0\t-\n"
    rows, report = run(tmp_path, bed, [],
                       cm_row("trnY", 995, 1064, "-", "1e-6"))
    assert rows[0][1:3] == ["994", "1064"]
    assert report[1][4:7] == ["995", "1064", "cm"]


def test_cur08f_weak_hits_are_not_used(tmp_path: Path) -> None:
    bed = "m\t4832\t4864\ttrnE(ttc)\t0.0016\t+\n"
    rows, report = run(tmp_path, bed, [],
                       cm_row("trnE", 4825, 4894, "+", "0.0012"))
    assert rows[0] == ["m", "4832", "4864", "trnE(ttc)", "0.0016", "+"]
    assert report[1] == ["trnE(ttc)", "4833", "4864", "+", "4833", "4864",
                         "none", "", "short"]


def test_cur08g_a_call_still_short_is_flagged(tmp_path: Path) -> None:
    """F193 trnD: its model gives the same 55 bp span as MITOS2."""
    bed = "m\t2414\t2469\ttrnD(gtc)\t7e-05\t+\n"
    rows, report = run(tmp_path, bed, [],
                       cm_row("trnD", 2415, 2469, "+", "1.1e-04"))
    assert rows[0] == ["m", "2414", "2469", "trnD(gtc)", "7e-05", "+"]
    assert report[1] == ["trnD(gtc)", "2415", "2469", "+", "2415", "2469",
                         "none", "", "short"]
    rows, report = run(tmp_path, bed, [],
                       cm_row("trnD", 2412, 2469, "+", "1e-05"))
    assert rows[0][1:3] == ["2411", "2469"]
    assert report[1][4:9] == ["2412", "2469", "cm", "1e-05", "short"]


def test_cur08h_best_hit_is_the_lowest_evalue(tmp_path: Path) -> None:
    bed = "m\t4832\t4864\ttrnE(ttc)\t0\t+\n"
    cm = (cm_row("trnE", 4820, 4890, "+", "1e-04")
          + cm_row("trnE", 4825, 4894, "+", "1e-06"))
    rows, _ = run(tmp_path, bed, [], cm)
    assert rows[0][1:3] == ["4824", "4894"]


def test_cur08i_output_is_sorted_by_start(tmp_path: Path) -> None:
    bed = ("m\t4900\t4970\ttrnF(gaa)\t0\t-\n"
           "m\t4832\t4864\ttrnE(ttc)\t0\t+\n")
    rows, _ = run(tmp_path, bed, [],
                  cm_row("trnE", 4825, 4894, "+", "1e-06"))
    assert [r[3] for r in rows] == ["trnE(ttc)", "trnF(gaa)"]
