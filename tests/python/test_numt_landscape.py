"""Tests for bin/numt_landscape.py (NUM-03, D37): mt and NUMT depth folded
onto the circle, per gene of the final annotation, plus `noncoding` (the
longest stretch no gene covers) and a first row `all`."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "numt_landscape.py"
L = 2000
COLUMNS = ["region", "start", "end", "mt_depth", "numt_depth", "ratio",
           "median_numt_identity"]


def paf(read: str, tstart: int, tend: int, matches: int,
        qstart: int = 0) -> str:
    block = tend - tstart
    return (f"{read}\t5000\t{qstart}\t{qstart + block}\t+\tmito\t{2 * L}\t"
            f"{tstart}\t{tend}\t{matches}\t{block}\t60\ttp:A:P\n")


def run(tmp_path: Path, lines: list[str], classes: dict[str, str],
        bed: list[tuple[int, int, str]] | None = None
        ) -> dict[str, dict[str, str]]:
    (tmp_path / "m.fa").write_text(">mito\n" + "ACGT" * (L // 4) + "\n")
    (tmp_path / "r.paf").write_text("".join(lines))
    header = ("read\tread_length\tquery_span\tidentity\tblock_length\t"
              "target_start\ttarget_end\tclass\n")
    (tmp_path / "c.tsv").write_text(header + "".join(
        f"{r}\t0\t0\t0\t0\t0\t0\t{c}\n" for r, c in classes.items()))
    args = [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
            "--paf", str(tmp_path / "r.paf"), "--classes",
            str(tmp_path / "c.tsv"), "--min-identity", "0.95",
            "--out", str(tmp_path / "l.tsv")]
    if bed is not None:
        (tmp_path / "a.bed").write_text("".join(
            f"mito\t{s}\t{e}\t{n}\t0\t+\n" for s, e, n in bed))
        args += ["--bed", str(tmp_path / "a.bed")]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "l.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    rows = [dict(zip(COLUMNS, line.split("\t"))) for line in out[1:]]
    assert rows[0]["region"] == "all"
    return {r["region"]: r for r in rows}


GENES = [(0, 1000, "cox1"), (1000, 1070, "trnL2(taa)"), (1070, 1500, "cox2")]


def test_num03a_depths_and_ratio(tmp_path: Path) -> None:
    """NUM-03a mt reads count all their alignments; NUMT-like reads their
    alignments below the identity cut; ratio = NUMT / mt."""
    rows = run(tmp_path, [
        paf("mt1", 0, 1000, 1000),
        paf("mt2", 0, 1000, 990),
        paf("n1", 0, 1000, 850),
    ], {"mt1": "mt", "mt2": "mt", "n1": "numt_like"}, GENES)
    cox1 = rows["cox1"]
    assert (cox1["start"], cox1["end"]) == ("1", "1000")
    assert float(cox1["mt_depth"]) == 2.0
    assert float(cox1["numt_depth"]) == 1.0
    assert float(cox1["ratio"]) == 0.5
    assert float(cox1["median_numt_identity"]) == 0.85
    assert float(rows["cox2"]["mt_depth"]) == 0.0
    assert rows["cox2"]["ratio"] == ""
    assert rows["cox2"]["median_numt_identity"] == ""


def test_num03b_numt_alignments_filtered(tmp_path: Path) -> None:
    """NUM-03b a NUMT-like read's alignments at or above the cut, or with
    a block under 100, add no NUMT depth; `other` reads add nothing."""
    rows = run(tmp_path, [
        paf("n1", 0, 500, 500),           # mito-identical piece
        paf("n1", 500, 590, 70, 500),      # block 90
        paf("n1", 600, 1000, 340, 600),    # 0.85, counted
        paf("o1", 0, 1000, 1000),
    ], {"n1": "numt_like", "o1": "other"}, GENES)
    assert float(rows["cox1"]["numt_depth"]) == 0.4
    assert float(rows["cox1"]["mt_depth"]) == 0.0


def test_num03c_pieces_merged_trna_origins_left_out(tmp_path: Path) -> None:
    """NUM-03c pieces of a gene merged by name; tRNAs and origins get no
    row; curated names lose their notes."""
    rows = run(tmp_path, [], {}, [
        (0, 400, "cox3-a"), (430, 800, "cox3-b"), (800, 870, "trnG(tcc)"),
        (870, 1200, "rrnS (5' end approx.)"), (1300, 1400, "OH"),
        (1400, 2000, "nad1_0")])
    assert list(rows) == ["all", "cox3", "rrnS", "noncoding", "nad1"]
    assert (rows["cox3"]["start"], rows["cox3"]["end"]) == ("1", "800")
    # the origin does not split the non-coding stretch 1200..1400
    assert (rows["noncoding"]["start"], rows["noncoding"]["end"]) == (
        "1201", "1400")


def test_num03d_noncoding_across_the_origin(tmp_path: Path) -> None:
    """NUM-03d the longest uncovered stretch may wrap around position 1."""
    rows = run(tmp_path, [], {}, [(100, 1500, "cox1"), (1500, 1700, "cox2")])
    assert (rows["noncoding"]["start"], rows["noncoding"]["end"]) == (
        "1701", "100")


def test_num03e_folded_depth(tmp_path: Path) -> None:
    """NUM-03e an alignment across the doubled sequence's middle counts on
    both ends of the circle."""
    rows = run(tmp_path, [paf("mt1", 1500, 2500, 1000)], {"mt1": "mt"},
               [(0, 500, "cox1"), (500, 1500, "nad2"), (1500, 2000, "cob")])
    assert float(rows["cox1"]["mt_depth"]) == 1.0
    assert float(rows["nad2"]["mt_depth"]) == 0.0
    assert float(rows["cob"]["mt_depth"]) == 1.0
    assert float(rows["all"]["mt_depth"]) == 0.5


def test_num03f_without_annotation(tmp_path: Path) -> None:
    """NUM-03f without a BED (--skip_annotation): only the row `all`."""
    rows = run(tmp_path, [paf("mt1", 0, 1000, 1000)], {"mt1": "mt"})
    assert list(rows) == ["all"]
    assert (rows["all"]["start"], rows["all"]["end"]) == ("1", str(L))


def test_num03g_the_final_bed_control_region_is_the_noncoding_row(
        tmp_path: Path) -> None:
    """NUM-03g the final annotation (CUR-09) carries `control_region`: it
    gets no row of its own and does not hide the non-coding stretch."""
    rows = run(tmp_path, [], {}, [
        (0, 800, "cox3"), (800, 870, "trnG(tcc)"), (870, 1200, "rrnS"),
        (1200, 1400, "control_region"), (1400, 2000, "nad1")])
    assert list(rows) == ["all", "cox3", "rrnS", "noncoding", "nad1"]
    assert (rows["noncoding"]["start"], rows["noncoding"]["end"]) == (
        "1201", "1400")
