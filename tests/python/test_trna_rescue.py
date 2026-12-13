"""Tests for bin/trna_rescue.py (CUR-02): tRNAs that tRNAscan-SE finds and
MITOS2 lacks are added to a curated BED; a protein-coding gene whose stop
end lies inside such a tRNA is trimmed back to an incomplete T / TA stop
(or a full stop codon), the F192 cox1/trnL2 and nad1/trnS2 cases."""

import subprocess
import sys
from pathlib import Path

import trna_rescue as tr

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "trna_rescue.py"

TRNASCAN_HEADER = (
    "Sequence\t\ttRNA \tBounds\ttRNA\tAnti\tIntron Bounds\tInf\t\n"
    "Name    \ttRNA #\tBegin\tEnd  \tType\tCodon\tBegin\tEnd\tScore\tNote\n"
    "--------\t------\t-----\t------\t----\t-----\t-----\t----\t------"
    "\t------\n")


def trnascan(rows: list[tuple[int, int, str, str]]) -> str:
    return TRNASCAN_HEADER + "".join(
        f"m\t{i + 1}\t{b}\t{e}\t{aa}\t{ac}\t0\t0\t20.0\t\n"
        for i, (b, e, aa, ac) in enumerate(rows))


def run(tmp_path: Path, seq: str, bed: str, rows: list) -> tuple[list, list]:
    (tmp_path / "m.fa").write_text(f">m\n{seq}\n")
    (tmp_path / "r.bed").write_text(bed)
    (tmp_path / "t.txt").write_text(trnascan(rows))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--bed", str(tmp_path / "r.bed"), "--trnascan",
         str(tmp_path / "t.txt"), "--out-bed", str(tmp_path / "c.bed"),
         "--report", str(tmp_path / "r.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    bed_rows = [r.split("\t") for r in
                (tmp_path / "c.bed").read_text().splitlines()]
    report = [r.split("\t") for r in
              (tmp_path / "r.tsv").read_text().splitlines()]
    return bed_rows, report


def test_cur02a_trna_names_follow_mitos2() -> None:
    assert tr.trna_name("Leu", "TAA") == "trnL2(taa)"
    assert tr.trna_name("Leu", "TAG") == "trnL1(tag)"
    assert tr.trna_name("Ser", "TGA") == "trnS2(tga)"
    assert tr.trna_name("Ser", "GCT") == "trnS1(gct)"
    assert tr.trna_name("Met", "CAT") == "trnM(cat)"


def test_cur02b_present_trnas_are_not_added(tmp_path: Path) -> None:
    seq = "A" * 300
    bed = "m\t100\t170\ttrnK(ttt)\t0\t+\n"
    rows, report = run(tmp_path, seq, bed, [(101, 170, "Lys", "TTT")])
    assert [r[3] for r in rows] == ["trnK(ttt)"]
    assert report[1:] == []


def test_cur02c_a_missing_trna_is_added_and_a_plus_pcg_trimmed_to_ta(
        tmp_path: Path) -> None:
    """cox1 (+) runs into trnL2: trimmed to end just before the tRNA, where
    the last two bases are TA (an incomplete TA- stop)."""
    # cox1 0..70 (BED); tRNA 1-based 51..110 -> BED 50..110: the gene is
    # trimmed to 0..50 (50 bp, remainder 2), whose last two bases are TA.
    seq = list("C" * 200)
    seq[48:50] = "TA"          # 0-based 48, 49: the end of a 50-bp gene
    seq = "".join(seq)
    bed = "m\t0\t70\tcox1\t0\t+\nm\t120\t180\tcox2\t0\t+\n"
    rows, report = run(tmp_path, seq, bed, [(51, 110, "Leu", "TAA")])
    by_name = {r[3]: r for r in rows}
    assert by_name["trnL2(taa)"][1:3] == ["50", "110"]
    assert by_name["trnL2(taa)"][5] == "+"
    assert by_name["cox1 (TA- stop)"][1:3] == ["0", "50"]
    assert report[0] == ["action", "feature", "start", "end", "strand",
                         "detail"]
    assert ["added", "trnL2(taa)", "51", "110", "+",
            "tRNAscan-SE score 20.0"] in report
    assert any(r[0] == "trimmed" and r[1] == "cox1" for r in report)


def test_cur02d_a_minus_pcg_whose_stop_end_is_inside_is_trimmed_to_t(
        tmp_path: Path) -> None:
    """nad1 (-) has its stop at its low end; trnS2 (+) covers it: the gene
    starts again after the tRNA, then by up to 2 more bases, until its
    (reverse-complement) end is a stop codon, TA or T."""
    seq = list("G" * 300)
    # tRNA 1-based 101..160 -> BED 100..160; gene BED 120..291 (-), 171 bp.
    # From 160 (131 bp, remainder 2): the gene's last two bases are
    # the reverse complement of 160..161 = "GA" -> "TC", not TA. From 161
    # (130 bp, remainder 1): the reverse complement of 161 = "A" -> "T".
    seq[160:162] = "GA"
    seq = "".join(seq)
    bed = "m\t120\t291\tnad1\t0\t-\n"
    rows, report = run(tmp_path, seq, bed, [(101, 160, "Ser", "TGA")])
    by_name = {r[3]: r for r in rows}
    assert "trnS2(tga)" in by_name
    assert by_name["nad1 (T- stop)"][1:3] == ["161", "291"]


def test_cur02e_no_valid_end_leaves_the_gene_and_reports_the_overlap(
        tmp_path: Path) -> None:
    seq = "G" * 200
    bed = "m\t0\t80\tcox1\t0\t+\n"
    rows, report = run(tmp_path, seq, bed, [(51, 110, "Leu", "TAA")])
    assert "cox1" in [r[3] for r in rows]
    assert any(r[0] == "overlap" and r[1] == "cox1" for r in report)


def test_cur02f_a_gene_start_inside_the_trna_is_not_trimmed(
        tmp_path: Path) -> None:
    """Only the stop end moves; a gene that starts inside the tRNA (its
    5' end) is reported, not trimmed."""
    seq = "C" * 300
    bed = "m\t100\t250\tcox2\t0\t+\n"
    rows, report = run(tmp_path, seq, bed, [(51, 110, "Leu", "TAA")])
    assert "cox2" in [r[3] for r in rows]
    assert any(r[0] == "overlap" and r[1] == "cox2" for r in report)


def test_cur02g_the_bed_is_sorted_by_start(tmp_path: Path) -> None:
    seq = "C" * 300
    bed = "m\t200\t260\tcox2\t0\t+\n"
    rows, _ = run(tmp_path, seq, bed, [(51, 110, "Leu", "TAA")])
    assert [int(r[1]) for r in rows] == sorted(int(r[1]) for r in rows)


def test_cur02h_a_short_overlap_is_kept(tmp_path: Path) -> None:
    """A stop codon running a few bases into a tRNA is common (F192 cob
    and trnS2: 1 bp): overlaps of up to 10 bp are reported, not trimmed."""
    seq = list("C" * 200)
    seq[48:50] = "TA"
    seq = "".join(seq)
    bed = "m\t0\t55\tcob\t0\t+\n"           # 5 bp into the tRNA at 50
    rows, report = run(tmp_path, seq, bed, [(51, 110, "Ser", "TGA")])
    assert "cob" in [r[3] for r in rows]
    assert any(r[0] == "overlap" and r[1] == "cob" for r in report)
