"""Tests for bin/homopolymer_table.py (CUR-01): per homopolymer of the
final mitogenome, the run lengths the spanning reads support, and a flag
where the reads disagree with the consensus beyond the run-wide error
profile (Magnan proposal §8c, §11.3 module 1)."""

import subprocess
import sys
from pathlib import Path

import homopolymer_table as hp

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "homopolymer_table.py"

# 0-based: G A C T G A C T | A*8 (8..15) | C G T A C G T C G A | T*6 (26..31)
# | G C A T G C A T
REF = "GACTGACT" + "A" * 8 + "CGTACGTCGA" + "T" * 6 + "GCATGCAT"


def paf(name: str, cs: str, tstart: int = 0, tend: int = len(REF)) -> str:
    return (f"{name}\t100\t0\t100\t+\tmito\t{len(REF)}\t{tstart}\t{tend}\t"
            f"90\t100\t60\tcs:Z:{cs}\n")


def write(tmp_path: Path, lines: str, bed: str = "") -> list[str]:
    (tmp_path / "m.fa").write_text(f">mito\n{REF}\n")
    (tmp_path / "r.paf").write_text(lines)
    args = [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
            "--paf", str(tmp_path / "r.paf"), "--min-run", "6",
            "--out", str(tmp_path / "t.tsv")]
    if bed:
        (tmp_path / "a.bed").write_text(bed)
        args += ["--bed", str(tmp_path / "a.bed")]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return (tmp_path / "t.tsv").read_text().splitlines()


def row(lines: list[str], position: int) -> dict[str, str]:
    header = lines[0].split("\t")
    for line in lines[1:]:
        fields = dict(zip(header, line.split("\t")))
        if fields["position"] == str(position):
            return fields
    raise AssertionError(f"no row at {position}")


def test_cur01a_runs_are_found_with_1_based_positions() -> None:
    assert hp.runs(REF, 6) == [(8, 16, "A"), (26, 32, "T")]


def test_cur01b_read_run_lengths_from_cs() -> None:
    same = ":" + str(len(REF))
    minus = ":8-a:" + str(len(REF) - 9)        # one A deleted in the run
    plus = ":16+a:" + str(len(REF) - 16)       # one A inserted at its end
    sub_in = ":10*ac:" + str(len(REF) - 11)    # an A read as C inside
    assert hp.read_length(same, 0, (8, 16, "A")) == 8
    assert hp.read_length(minus, 0, (8, 16, "A")) == 7
    assert hp.read_length(plus, 0, (8, 16, "A")) == 9
    assert hp.read_length(sub_in, 0, (8, 16, "A")) == 7
    # a C next to the run read as A lengthens it
    assert hp.read_length(":16*ca:" + str(len(REF) - 17), 0, (8, 16, "A")) == 9


def test_cur01c_only_reads_spanning_the_run_and_its_flanks_count(
        tmp_path: Path) -> None:
    lines = write(tmp_path, paf("r1", ":" + str(len(REF)))
                  + paf("short", ":10", 0, 10))
    assert row(lines, 9)["reads"] == "1"


def test_cur01d_the_table_counts_each_length(tmp_path: Path) -> None:
    full = ":" + str(len(REF))
    minus = ":8-a:" + str(len(REF) - 9)
    lines = write(tmp_path, paf("a", full) + paf("b", full) + paf("c", minus))
    r = row(lines, 9)
    assert lines[0].split("\t") == ["position", "base", "length", "gene",
                                    "reads", "counts", "shorter", "longer",
                                    "flag"]
    assert (r["base"], r["length"], r["reads"]) == ("A", "8", "3")
    assert r["counts"] == "7:1,8:2"
    assert r["shorter"] == "0.333"


def test_cur01e_a_site_whose_reads_say_longer_is_flagged(
        tmp_path: Path) -> None:
    """The F192 nad5 case: a consensus A11 where 35% of reads say A12."""
    full = ":" + str(len(REF))
    plus_a = ":16+a:" + str(len(REF) - 16)
    reads = [paf(f"r{i}", plus_a if i < 4 else full) for i in range(10)]
    lines = write(tmp_path, "".join(reads))
    assert row(lines, 9)["flag"] == "reads_longer"
    assert row(lines, 27)["flag"] == ""


def test_cur01f_a_site_whose_reads_say_shorter_is_flagged(
        tmp_path: Path) -> None:
    full = ":" + str(len(REF))
    minus_t = ":26-t:" + str(len(REF) - 27)
    reads = [paf(f"r{i}", minus_t if i < 7 else full) for i in range(10)]
    lines = write(tmp_path, "".join(reads))
    assert row(lines, 27)["flag"] == "reads_shorter"
    assert row(lines, 9)["flag"] == ""


def test_cur01g_the_gene_comes_from_the_bed(tmp_path: Path) -> None:
    bed = "mito\t20\t40\tnad5\t0\t+\n"
    lines = write(tmp_path, paf("a", ":" + str(len(REF))), bed)
    assert row(lines, 27)["gene"] == "nad5"
    assert row(lines, 9)["gene"] == ""


def test_cur01h_rows_are_in_position_order(tmp_path: Path) -> None:
    lines = write(tmp_path, paf("a", ":" + str(len(REF))))
    assert [r.split("\t")[0] for r in lines[1:]] == ["9", "27"]
