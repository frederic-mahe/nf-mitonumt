"""Tests for bin/coi_table.py (COI-05, COI-06, D38): one row per group
(mito, reference, vsearch cluster) with its reads, median identity,
copies per diploid genome = 2 x (reads / f) / d (f = mito reads / mean mt
depth over the amplicon, d = the nuclear depth), and per primer the
median mismatches and the share of reads with a mismatch within 5 bases
of its 3' end."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "coi_table.py"
L = 2000
COLUMNS = ["group", "kind", "reads", "median_identity",
           "copies_per_diploid", "forward_median_mismatches",
           "forward_3prime_share", "reverse_median_mismatches",
           "reverse_3prime_share", "mito_depth", "f", "d",
           "mtdna_copies_per_diploid"]
REGION = ("feature\tname\tstart\tend\tstrand\tmismatches\tstatus\n"
          "forward\tF\t301\t323\t+\t0\tfound\n"
          "reverse\tR\t651\t676\t-\t0\tfound\n"
          "amplicon\ts1_mito\t324\t650\t+\t\tfound\n")
EXTRACT_HEADER = ("read\tstrand\tamplicon_length\tforward_mismatches\t"
                  "forward_3prime_distance\treverse_mismatches\t"
                  "reverse_3prime_distance\n")


def run(tmp_path: Path, depth: bool = True) -> dict[str, dict[str, str]]:
    (tmp_path / "m.fa").write_text(">s1\n" + "ACGT" * (L // 4) + "\n")
    (tmp_path / "region.tsv").write_text(REGION)
    # two mt reads over 1..1000: mt depth 2 over the amplicon
    (tmp_path / "r.paf").write_text("".join(
        f"mt{i}\t1000\t0\t1000\t+\tmito\t{2 * L}\t0\t1000\t1000\t1000\t60\t"
        "tp:A:P\n" for i in (1, 2)))
    (tmp_path / "c.tsv").write_text(
        "read\tread_length\tquery_span\tidentity\tblock_length\t"
        "target_start\ttarget_end\tclass\n"
        "mt1\t0\t0\t0\t0\t0\t0\tmt\nmt2\t0\t0\t0\t0\t0\t0\tmt\n")
    (tmp_path / "a.tsv").write_text(
        "read\tgroup\tkind\tidentity\n"
        "m1\ts1_mito\tmito\t0.990\nm2\ts1_mito\tmito\t1.000\n"
        "o1\tOTU14\treference\t0.960\no2\tOTU14\treference\t0.970\n"
        "o3\tOTU14\treference\t0.950\n")
    (tmp_path / "u.uc").write_text(
        "S\t0\t313\t*\t*\t*\t*\t*\tx1\t*\n"
        "H\t0\t313\t97.0\t+\t0\t0\t313M\tx2\tx1\n"
        "S\t1\t313\t*\t*\t*\t*\t*\ty1\t*\n"
        "C\t0\t2\t*\t*\t*\t*\t*\tx1\t*\n"
        "C\t1\t1\t*\t*\t*\t*\t*\ty1\t*\n")
    (tmp_path / "e.tsv").write_text(EXTRACT_HEADER + "".join([
        "m1\t+\t327\t0\t\t0\t\n", "m2\t+\t327\t0\t\t0\t\n",
        "o1\t+\t327\t3\t1\t0\t\n", "o2\t+\t327\t3\t10\t1\t0\n",
        "o3\t-\t327\t1\t\t0\t\n",
        "x1\t+\t327\t0\t\t0\t\n", "x2\t+\t327\t0\t\t0\t\n",
        "y1\t+\t327\t0\t\t0\t\n"]))
    (tmp_path / "d.tsv").write_text(
        "windows\twindow_size\tcontigs\tmedian\tq1\tq3\n"
        "100\t100000\t>=1Mb\t4.00\t3.50\t4.50\n")
    args = [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
            "--region", str(tmp_path / "region.tsv"),
            "--paf", str(tmp_path / "r.paf"),
            "--classes", str(tmp_path / "c.tsv"),
            "--assignments", str(tmp_path / "a.tsv"),
            "--clusters", str(tmp_path / "u.uc"),
            "--extract", str(tmp_path / "e.tsv"),
            "--out", str(tmp_path / "g.tsv")]
    if depth:
        args += ["--depth", str(tmp_path / "d.tsv")]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "g.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    rows = [dict(zip(COLUMNS, x.split("\t"))) for x in out[1:]]
    return {r["group"]: r for r in rows}


def test_coi05a_groups_and_order(tmp_path: Path) -> None:
    """COI-05a mito first, then by reads, then by name; clusters named
    C01, C02 by size."""
    rows = run(tmp_path)
    assert list(rows) == ["s1_mito", "OTU14", "C01", "C02"]
    assert [rows[g]["kind"] for g in rows] == ["mito", "reference",
                                               "cluster", "cluster"]
    assert [rows[g]["reads"] for g in rows] == ["2", "3", "2", "1"]
    assert rows["OTU14"]["median_identity"] == "0.960"
    assert rows["C01"]["median_identity"] == "0.985"


def test_coi05b_copies(tmp_path: Path) -> None:
    """COI-05b f = 2 mito reads / mt depth 2 = 1; d = 4: OTU14, 3 reads,
    2 x 3 / 4 = 1.5 copies; mtDNA 2 x 2 / 4 = 1 copy per diploid genome
    (on the mito row)."""
    rows = run(tmp_path)
    mito = rows["s1_mito"]
    assert (mito["mito_depth"], mito["f"], mito["d"],
            mito["mtdna_copies_per_diploid"]) == ("2.0", "1.000", "4.00",
                                                  "1.0")
    assert mito["copies_per_diploid"] == ""
    assert rows["OTU14"]["copies_per_diploid"] == "1.5"
    assert rows["C02"]["copies_per_diploid"] == "0.5"
    assert rows["OTU14"]["f"] == ""


def test_coi05c_without_nuclear_depth(tmp_path: Path) -> None:
    """COI-05c without d (no insertion sites): copies empty, f still
    given."""
    rows = run(tmp_path, depth=False)
    assert rows["OTU14"]["copies_per_diploid"] == ""
    assert rows["s1_mito"]["d"] == ""
    assert rows["s1_mito"]["f"] == "1.000"
    assert rows["s1_mito"]["mtdna_copies_per_diploid"] == ""


def test_coi06a_primer_bias(tmp_path: Path) -> None:
    """COI-06a OTU14: forward mismatches 3, 3, 1 (median 3), one of three
    reads with a mismatch within 5 bases of the 3' end; reverse 0, 1, 0."""
    row = run(tmp_path)["OTU14"]
    assert (row["forward_median_mismatches"],
            row["forward_3prime_share"]) == ("3", "0.333")
    assert (row["reverse_median_mismatches"],
            row["reverse_3prime_share"]) == ("0", "0.333")
    assert run(tmp_path)["s1_mito"]["forward_3prime_share"] == "0.000"
