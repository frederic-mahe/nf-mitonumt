"""Tests for bin/rrna_ends.py (CUR-03): MITOS2's rRNA pieces merged into
one feature per rRNA; an end next to a tRNA is set at the tRNA boundary,
any other end is flagged approximate (F192: rrnL trnL1 -> trnV, rrnS
trnV -> control region, Magnan proposal §8c)."""

import subprocess
import sys
from pathlib import Path

import rrna_ends as re_

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "rrna_ends.py"

# The F192 MITOS2 layout around the rRNAs (minus strand).
F192 = ("s\t10151\t11108\tnad1\t0\t-\n"
        "s\t11174\t11243\ttrnL1(tag)\t0\t-\n"
        "s\t11269\t12017\trrnL-b\t0\t-\n"
        "s\t12302\t12416\trrnL-a\t0\t-\n"
        "s\t12634\t12701\ttrnV(tac)\t0\t-\n"
        "s\t12711\t13120\trrnS_0\t0\t-\n"
        "s\t13137\t13182\trrnS_2\t0\t-\n"
        "s\t13311\t13360\trrnS_1\t0\t-\n"
        "s\t13506\t13660\tOH_0\t0\t+\n"
        "s\t14064\t14133\ttrnM(cat)\t0\t+\n")


def run(tmp_path: Path, bed: str) -> tuple[list[list[str]], list[list[str]]]:
    (tmp_path / "in.bed").write_text(bed)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--bed", str(tmp_path / "in.bed"),
         "--out-bed", str(tmp_path / "out.bed"), "--report",
         str(tmp_path / "r.tsv")], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = [r.split("\t") for r in
            (tmp_path / "out.bed").read_text().splitlines()]
    report = [r.split("\t") for r in
              (tmp_path / "r.tsv").read_text().splitlines()]
    return rows, report


def test_cur03a_pieces_are_merged_and_ends_set_at_trna_boundaries(
        tmp_path: Path) -> None:
    rows, _ = run(tmp_path, F192)
    by_name = {r[3]: r for r in rows}
    assert by_name["rrnL"][1:3] == ["11243", "12634"]
    assert by_name["rrnL"][5] == "-"
    assert not any(r[3].startswith("rrnL-") for r in rows)


def test_cur03b_an_end_with_no_trna_next_to_it_is_approximate(
        tmp_path: Path) -> None:
    """rrnS (-): its 3' end (low) meets trnV; its 5' end (high) faces the
    control region, 704 bp from trnM: kept from MITOS2 and flagged."""
    rows, _ = run(tmp_path, F192)
    by_name = {r[3]: r for r in rows}
    assert by_name["rrnS (5' end approx.)"][1:3] == ["12701", "13360"]


def test_cur03c_other_features_are_kept_and_the_bed_is_sorted(
        tmp_path: Path) -> None:
    rows, _ = run(tmp_path, F192)
    names = [r[3] for r in rows]
    for kept in ["nad1", "trnL1(tag)", "trnV(tac)", "OH_0", "trnM(cat)"]:
        assert kept in names
    assert [int(r[1]) for r in rows] == sorted(int(r[1]) for r in rows)


def test_cur03d_the_report_lists_old_and_new_spans(tmp_path: Path) -> None:
    _, report = run(tmp_path, F192)
    assert report[0] == ["rrna", "pieces", "mitos2_start", "mitos2_end",
                         "start", "end", "strand", "start_end",
                         "end_end"]
    rrnl = next(r for r in report if r[0] == "rrnL")
    assert rrnl[1:] == ["2", "11270", "12416", "11244", "12634", "-",
                        "trnL1(tag)", "trnV(tac)"]
    rrns = next(r for r in report if r[0] == "rrnS")
    assert rrns[7:] == ["trnV(tac)", "approximate"]


def test_cur03e_plus_strand_flags_the_right_end(tmp_path: Path) -> None:
    """On +, a free low end is the 5' end."""
    bed = ("s\t100\t300\trrnS\t0\t+\n"
           "s\t310\t380\ttrnV(tac)\t0\t+\n")
    rows, _ = run(tmp_path, bed)
    assert "rrnS (5' end approx.)" in [r[3] for r in rows]
    assert next(r for r in rows if r[3].startswith("rrnS"))[1:3] == [
        "100", "310"]


def test_cur03f_base_names() -> None:
    assert re_.rrna_base("rrnL-a") == "rrnL"
    assert re_.rrna_base("rrnS_2") == "rrnS"
    assert re_.rrna_base("rrnS") == "rrnS"
    assert re_.rrna_base("trnV(tac)") is None


def tbl(rows: list[tuple[str, int, int, int, int, str, str]]) -> str:
    """nhmmer --tblout: target, acc, query, acc, hmmfrom, hmmto, alifrom,
    alito, envfrom, envto, sqlen, strand, E-value, score, bias, desc."""
    head = "# target name  accession  query name ...\n"
    return head + "".join(
        f"s - {q} - 1 100 {a1} {a2} {e1} {e2} 15000 {st} {ev} 300.0 0.1 -\n"
        for q, a1, a2, e1, e2, st, ev in rows)


def run_hmm(tmp_path: Path, bed: str, nhmmer: str) -> tuple[list, list]:
    (tmp_path / "in.bed").write_text(bed)
    (tmp_path / "nh.tbl").write_text(nhmmer)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--bed", str(tmp_path / "in.bed"),
         "--nhmmer", str(tmp_path / "nh.tbl"),
         "--out-bed", str(tmp_path / "out.bed"), "--report",
         str(tmp_path / "r.tsv")], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = [r.split("\t") for r in
            (tmp_path / "out.bed").read_text().splitlines()]
    report = [r.split("\t") for r in
              (tmp_path / "r.tsv").read_text().splitlines()]
    return rows, report


def test_cur03g_a_free_end_is_set_from_the_hmm_envelope(
        tmp_path: Path) -> None:
    """F192 §8c: rrnS 5' end (facing the control region) from the profile
    envelope, 13,519 (1-based) where MITOS2 stopped at 13,360."""
    nh = tbl([("rrnS", 13516, 12711, 13519, 12706, "-", "6.6e-107"),
              ("rrnS", 9000, 9050, 8990, 9060, "+", "0.5"),
              ("rrnL", 12560, 11305, 12580, 11285, "-", "2.6e-220")])
    rows, report = run_hmm(tmp_path, F192, nh)
    by_name = {r[3]: r for r in rows}
    assert by_name["rrnS (5' end approx., HMM)"][1:3] == ["12701", "13519"]
    # ends next to a tRNA still follow the tRNA (§8c calibration)
    assert by_name["rrnL"][1:3] == ["11243", "12634"]
    rrns = next(r for r in report if r[0] == "rrnS")
    assert rrns[7:] == ["trnV(tac)", "HMM envelope"]


def test_cur03h_without_a_matching_hit_the_end_stays_approximate(
        tmp_path: Path) -> None:
    nh = tbl([("rrnL", 12560, 11305, 12580, 11285, "-", "2.6e-220")])
    rows, _ = run_hmm(tmp_path, F192, nh)
    assert "rrnS (5' end approx.)" in [r[3] for r in rows]
