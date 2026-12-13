"""Tests for bin/sample_summary.py (RPT-01): one row per sample, from the
files the pipeline already publishes."""

import subprocess
import sys
from pathlib import Path

import sample_summary as ss

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "sample_summary.py"

COLUMNS = ["sample", "length", "circular", "source", "rotated", "refined",
           "pcgs", "pcgs_split", "trnas", "rrnas", "polish_reads",
           "numt_like_reads", "partial_reads", "mean_depth", "min_depth",
           "junction_reads", "mito_read_share", "homopolymer_flags",
           "trnas_rescued"]


def write(tmp_path: Path, files: dict[str, str]) -> dict[str, Path]:
    paths = {}
    for name, text in files.items():
        paths[name] = tmp_path / name
        paths[name].write_text(text)
    return paths


def run(tmp_path: Path, **files: str) -> dict[str, str]:
    paths = write(tmp_path, files)
    args = [sys.executable, str(SCRIPT), "--sample", "s",
            "--mitogenome", str(paths["mito"]), "--contigs",
            str(paths["contigs"]), "--out", str(tmp_path / "out.tsv")]
    for key, option in [("polish", "--polish-table"), ("bed", "--bed"),
                        ("hp", "--homopolymers"), ("rescue", "--trna-rescue"),
                        ("paf", "--select-paf"), ("nanoq", "--read-stats")]:
        if key in paths:
            args += [option, str(paths[key])]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "out.tsv").read_text().splitlines()
    assert lines[0].split("\t") == COLUMNS
    assert len(lines) == 2
    return dict(zip(COLUMNS, lines[1].split("\t")))


MITO = (">s rotated=cox1 strand=- start=10 refined=mitos2 shift=-6 "
        "length=20 source=flye:contig_1\n" + "A" * 20 + "\n")
CONTIGS = ("contig\tlength\tcircular\tpcgs\tselected\n"
           "flye:contig_1\t20\tyes\t13\tyes\ncanu:t1\t15\tno\t9\tno\n")


def test_rpt01a_minimal_inputs_give_the_header_fields(tmp_path: Path) -> None:
    row = run(tmp_path, mito=MITO, contigs=CONTIGS)
    assert row["sample"] == "s"
    assert row["length"] == "20"
    assert row["circular"] == "yes"
    assert row["source"] == "flye:contig_1"
    assert row["rotated"] == "cox1"
    assert row["refined"] == "mitos2"
    # absent inputs leave their columns empty ("not measured", not 0)
    assert row["pcgs"] == "" and row["polish_reads"] == ""


def test_rpt01b_genes_from_the_mitos2_bed(tmp_path: Path) -> None:
    bed = ("s\t0\t5\tcox1\t0\t+\ns\t5\t7\tnad5_0\t0\t-\n"
           "s\t8\t9\tnad5_1\t0\t-\ns\t9\t10\ttrnL1(tag)\t0\t+\n"
           "s\t10\t11\ttrnM_0(cat)\t0\t+\ns\t11\t12\ttrnM_1(cat)\t0\t+\n"
           "s\t12\t15\trrnL-a\t0\t-\ns\t15\t18\trrnL-b\t0\t-\n"
           "s\t18\t19\trrnS_0\t0\t-\ns\t19\t20\tOH_0\t0\t+\n")
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, bed=bed)
    assert row["pcgs"] == "2"
    assert row["pcgs_split"] == "nad5"
    assert row["trnas"] == "2"
    assert row["rrnas"] == "2"


def test_rpt01c_read_classes_and_depth(tmp_path: Path) -> None:
    polish = ("read\tlength\taligned_bp\taligned_fraction\tmatches\t"
              "identity\tclass\n"
              "a\t10\t10\t1.0\t10\t1.0\tpolish\n"
              "b\t30\t30\t1.0\t30\t1.0\tpolish\n"
              "c\t10\t9\t0.9\t8\t0.88\tlow_identity\n"
              "d\t10\t2\t0.2\t2\t1.0\tpartial\n"
              "e\t10\t2\t0.2\t1\t0.5\tlow_identity_partial\n")
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, polish=polish)
    assert row["polish_reads"] == "2"
    assert row["numt_like_reads"] == "1"
    assert row["partial_reads"] == "2"
    assert row["mean_depth"] == "2.0"     # 40 aligned bp / 20 bp


def test_rpt01d_curation_counts(tmp_path: Path) -> None:
    hp = ("position\tbase\tlength\tgene\treads\tcounts\tshorter\tlonger\t"
          "flag\n1\tA\t6\t\t5\t6:5\t0.000\t0.000\t\n"
          "9\tT\t7\tnad5\t5\t8:5\t0.000\t1.000\treads_longer\n")
    rescue = ("action\tfeature\tstart\tend\tstrand\tdetail\n"
              "added\ttrnL2(taa)\t1\t60\t+\tx\n"
              "trimmed\tcox1\t1\t50\t+\tx\n")
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, hp=hp, rescue=rescue)
    assert row["homopolymer_flags"] == "1"
    assert row["trnas_rescued"] == "1"


def test_rpt01e_header_field_parser() -> None:
    assert ss.header_fields(">s rotated=no length=5 source=x") == {
        "rotated": "no", "length": "5", "source": "x"}


def test_rpt01f_a_gene_in_a_and_b_parts_counts_as_split(
        tmp_path: Path) -> None:
    """MITOS2 also names the parts of one gene -a / -b (F193 cox3)."""
    bed = ("s\t0\t5\tcox3-a\t0\t+\ns\t6\t9\tcox3-b\t0\t+\n"
           "s\t9\t12\tnad5_0-a\t0\t-\ns\t12\t14\tnad5_0-b\t0\t-\n"
           "s\t14\t16\tcob\t0\t+\n"
           "s\t16\t18\trrnL-a\t0\t-\ns\t18\t20\trrnL-b\t0\t-\n")
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, bed=bed)
    assert row["pcgs"] == "3"
    assert row["pcgs_split"] == "cox3,nad5"
    assert row["rrnas"] == "1"


POLISH = ("read\tlength\taligned_bp\taligned_fraction\tmatches\t"
          "identity\tclass\n"
          "a\t10\t10\t1.0\t10\t1.0\tpolish\n"
          "b\t10\t10\t1.0\t10\t1.0\tpolish\n"
          "j\t10\t10\t1.0\t10\t1.0\tpolish\n"
          "n\t10\t9\t0.9\t8\t0.88\tlow_identity\n")


def paf_line(read: str, ts: int, te: int, tlen: int = 40) -> str:
    return (f"{read}\t10\t0\t10\t+\tdraft_x2\t{tlen}\t{ts}\t{te}\t"
            f"10\t10\t60\n")


def test_rpt02a_junction_reads_span_the_draft_end_and_start(
        tmp_path: Path) -> None:
    """The doubled draft is 2 x 20 bp: a read over 15-25 crosses the
    end-to-start point (20) by >= 5 bp on each side (the minimum is
    min(100, length / 4) bp); NUMT-like reads do not count."""
    paf = (paf_line("a", 0, 10) + paf_line("b", 8, 18)
           + paf_line("j", 15, 25) + paf_line("n", 15, 25))
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, polish=POLISH, paf=paf)
    assert row["junction_reads"] == "1"


def test_rpt02b_minimum_depth_is_folded_onto_the_circle(
        tmp_path: Path) -> None:
    """Reads over 0-10, 8-18, 15-25 (= 15-20 and 0-5): every position of
    the 20-bp draft is covered at least once."""
    paf = (paf_line("a", 0, 10) + paf_line("b", 8, 18)
           + paf_line("j", 15, 25))
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, polish=POLISH, paf=paf)
    assert row["min_depth"] == "1"


def test_rpt02c_mito_share_of_the_filtered_reads(tmp_path: Path) -> None:
    nanoq = ("Nanoq Read Summary\n====================\n\n"
             "Number of reads:      300\nNumber of bases:      3000\n")
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, polish=POLISH,
              nanoq=nanoq)
    assert row["mito_read_share"] == "0.0100"     # 3 polish reads / 300


def test_rpt02d_absent_inputs_leave_the_new_columns_empty(
        tmp_path: Path) -> None:
    row = run(tmp_path, mito=MITO, contigs=CONTIGS, polish=POLISH)
    assert row["junction_reads"] == row["min_depth"] == ""
    assert row["mito_read_share"] == ""
