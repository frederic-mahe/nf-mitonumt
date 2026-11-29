"""Tests for bin/select_polish_reads.py (POL-01, POL-02, POL-03).

Per read, the primary PAF hit with the most matches decides: identity =
matches / block length, aligned fraction = query span / read length; a
read polishes when both reach their cut-offs.
"""

import random
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

import select_polish_reads as spr

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "select_polish_reads.py"


def paf(read: str, length: int, qstart: int, qend: int, matches: int,
        block: int, strand: str = "+", tstart: int = 0,
        tp: str = "P") -> str:
    """One PAF line against a doubled 2,000 bp draft."""
    return (f"{read}\t{length}\t{qstart}\t{qend}\t{strand}\tdraft\t4000\t"
            f"{tstart}\t{tstart + block}\t{matches}\t{block}\t60\t"
            f"tp:A:{tp}\tcg:Z:{block}M\n")


def run(tmp_path: Path, lines: list[str], *extra: str,
        identity: str = "0.95") -> tuple[subprocess.CompletedProcess,
                                         list[list[str]], list[str]]:
    (tmp_path / "in.paf").write_text("".join(lines))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--paf", str(tmp_path / "in.paf"),
         "--min-identity", identity, "--table", str(tmp_path / "t.tsv"),
         "--ids", str(tmp_path / "ids.txt"), *extra],
        capture_output=True, text=True)
    table = []
    ids = []
    if result.returncode == 0:
        table = [row.split("\t")
                 for row in (tmp_path / "t.tsv").read_text().splitlines()]
        ids = (tmp_path / "ids.txt").read_text().splitlines()
    return result, table, ids


# ------------------------------------------------------------------ POL-01

def test_pol01a_identity_and_fraction_both_pass_polish(tmp_path: Path) -> None:
    result, table, ids = run(tmp_path, [paf("r1", 1000, 0, 1000, 990, 1000)])
    assert result.returncode == 0, result.stderr
    assert ids == ["r1"]
    assert table[1][-1] == "polish"


def test_pol01b_numt_like_identity_is_kept_out(tmp_path: Path) -> None:
    # fully aligned at 88%: the NUMT mode of the F192 histogram
    _, table, ids = run(tmp_path, [paf("numt", 1000, 0, 1000, 880, 1000)])
    assert ids == []
    assert table[1][-1] == "low_identity"


def test_pol01c_partial_alignment_is_kept_out(tmp_path: Path) -> None:
    # high identity over 50% of the read: a NUMT flank or a chimera
    _, table, ids = run(tmp_path, [paf("flank", 1000, 0, 500, 500, 500)])
    assert ids == []
    assert table[1][-1] == "partial"


def test_pol01d_both_failing(tmp_path: Path) -> None:
    _, table, _ = run(tmp_path, [paf("bad", 1000, 0, 300, 250, 300)])
    assert table[1][-1] == "low_identity_partial"


def test_pol01e_cutoffs_are_inclusive_and_exact(tmp_path: Path) -> None:
    # exactly 95/100 identity and exactly 80% aligned
    _, _, ids = run(tmp_path, [paf("edge", 1000, 100, 900, 760, 800)])
    assert ids == ["edge"]
    # one match fewer falls below 0.95
    _, _, ids = run(tmp_path, [paf("edge", 1000, 100, 900, 759, 800)])
    assert ids == []
    # one base less aligned falls below 0.8
    _, _, ids = run(tmp_path, [paf("edge", 1000, 101, 900, 760, 799)])
    assert ids == []


def test_pol01f_the_cutoffs_are_parameters(tmp_path: Path) -> None:
    line = paf("r", 1000, 0, 700, 630, 700)  # 90% identity, 70% aligned
    _, _, ids = run(tmp_path, [line])
    assert ids == []
    _, _, ids = run(tmp_path, [line], "--min-aligned-fraction", "0.7",
                    identity="0.9")
    assert ids == ["r"]


def test_pol01g_aligned_fraction_defaults_to_0_8(tmp_path: Path) -> None:
    _, _, ids = run(tmp_path, [paf("r", 1000, 0, 800, 800, 800)])
    assert ids == ["r"]
    _, _, ids = run(tmp_path, [paf("r", 1000, 0, 799, 799, 799)])
    assert ids == []


def test_pol01h_best_hit_is_the_one_with_most_matches(tmp_path: Path) -> None:
    # a NUMT-like hit and a mito hit for the same read: the mito one wins
    lines = [paf("r", 1000, 0, 1000, 880, 1000, tstart=10),
             paf("r", 1000, 0, 1000, 995, 1000, tstart=2100)]
    _, table, ids = run(tmp_path, lines)
    assert ids == ["r"]
    assert table[1][4] == "995"


def test_pol01i_secondary_hits_are_ignored(tmp_path: Path) -> None:
    lines = [paf("r", 1000, 0, 1000, 880, 1000),
             paf("r", 1000, 0, 1000, 999, 1000, tp="S")]
    _, table, ids = run(tmp_path, lines)
    assert ids == []
    assert table[1][4] == "880"


def test_pol01j_hits_without_a_tp_tag_count_as_primary(tmp_path: Path) -> None:
    line = "r\t1000\t0\t1000\t+\tdraft\t4000\t0\t1000\t990\t1000\t60\n"
    _, _, ids = run(tmp_path, [line])
    assert ids == ["r"]


def test_pol01k_classify_uses_exact_fractions() -> None:
    hit = spr.Hit("r", 20, 0, 19, "+", "d", 0, 18, 19)
    # 18/19 = 0.947..., 19/20 = 0.95
    assert spr.classify(hit, Fraction(18, 19), Fraction(19, 20)) == "polish"
    assert spr.classify(hit, Fraction(95, 100),
                        Fraction(19, 20)) == "low_identity"


# ------------------------------------------------------------------ POL-02

def test_pol02a_every_read_of_the_paf_has_one_row(tmp_path: Path) -> None:
    lines = [paf("b", 1000, 0, 1000, 990, 1000),
             paf("a", 1000, 0, 1000, 880, 1000),
             paf("a", 1000, 0, 500, 450, 500),
             paf("c", 600, 0, 200, 200, 200)]
    _, table, ids = run(tmp_path, lines)
    assert table[0] == ["read", "length", "aligned_bp", "aligned_fraction",
                        "matches", "identity", "class"]
    assert [row[0] for row in table[1:]] == ["a", "b", "c"]
    assert table[1] == ["a", "1000", "1000", "1.0000", "880", "0.8800",
                        "low_identity"]
    assert table[3] == ["c", "600", "200", "0.3333", "200", "1.0000",
                        "partial"]
    assert ids == ["b"]


def test_pol02b_ids_are_sorted(tmp_path: Path) -> None:
    lines = [paf(name, 500, 0, 500, 500, 500) for name in ("z", "m", "a")]
    _, _, ids = run(tmp_path, lines)
    assert ids == ["a", "m", "z"]


def test_pol02c_empty_paf_gives_header_only(tmp_path: Path) -> None:
    result, table, ids = run(tmp_path, [])
    assert result.returncode == 0
    assert len(table) == 1 and ids == []


def test_pol02d_gzipped_paf_is_read(tmp_path: Path) -> None:
    import gzip
    with gzip.open(tmp_path / "in.paf.gz", "wt") as handle:
        handle.write(paf("r", 1000, 0, 1000, 990, 1000))
    assert spr.main(["--paf", str(tmp_path / "in.paf.gz"), "--min-identity",
                     "0.95", "--table", str(tmp_path / "t"),
                     "--ids", str(tmp_path / "i")]) == 0
    assert (tmp_path / "i").read_text() == "r\n"


def test_pol02e_malformed_paf_is_an_error(tmp_path: Path) -> None:
    result, _, _ = run(tmp_path, ["r\t1000\t0\n"])
    assert result.returncode == 1
    assert "ERROR:" in result.stderr and "line 1" in result.stderr
    result, _, _ = run(tmp_path, [paf("r", 1000, 0, 1000, 990, 1000)
                                  .replace("\t990\t", "\tx\t")])
    assert result.returncode == 1


@pytest.mark.parametrize("value", ["0", "1.5", "abc", "-0.1"])
def test_pol02f_cutoffs_outside_0_1_are_rejected(tmp_path: Path,
                                                 value: str) -> None:
    result, _, _ = run(tmp_path, [paf("r", 10, 0, 10, 10, 10)],
                       identity=value)
    assert result.returncode == 2
    result, _, _ = run(tmp_path, [paf("r", 10, 0, 10, 10, 10)],
                       "--min-aligned-fraction", value)
    assert result.returncode == 2


# ------------------------------------------------------------------ POL-03

def test_pol03_line_order_does_not_change_the_outputs(tmp_path: Path) -> None:
    rng = random.Random(7)
    lines = []
    for i in range(200):
        length = 300 + int(rng.random() * 2000)
        span = int(length * (0.5 + rng.random() / 2))
        block = span + int(rng.random() * 20)
        matches = int(block * (0.8 + rng.random() / 5))
        lines.append(paf(f"read{i % 120:03d}", length, 0, span, matches,
                         block, strand="+-"[i % 2],
                         tstart=int(rng.random() * 2000)))
    # ties: same matches for one read on both copies of the doubled draft
    lines.append(paf("tie", 1000, 0, 1000, 990, 1000, tstart=5))
    lines.append(paf("tie", 1000, 0, 1000, 990, 1000, tstart=2005))
    outputs = set()
    for _ in range(5):
        rng.shuffle(lines)
        run(tmp_path, lines)
        outputs.add(((tmp_path / "t.tsv").read_bytes(),
                     (tmp_path / "ids.txt").read_bytes()))
    assert len(outputs) == 1


def test_pol03b_ties_on_matches_are_broken_by_content_not_order(
        tmp_path: Path) -> None:
    # Same matches, different spans: whichever line comes first, the hit
    # covering more of the read is chosen.
    long_hit = paf("r", 1000, 0, 900, 850, 900)
    short_hit = paf("r", 1000, 0, 860, 850, 860, tstart=2100)
    _, first, _ = run(tmp_path, [long_hit, short_hit])
    _, second, _ = run(tmp_path, [short_hit, long_hit])
    assert first == second
    assert first[1][2] == "900"


# ------------------------------------------------------------------ POL-07

def good(read: str) -> str:
    return paf(read, 101, 0, 101, 101, 101)


def numt_like(read: str) -> str:
    return paf(read, 101, 0, 101, 90, 101)


def test_pol07a_a_pair_polishes_when_both_mates_do(tmp_path: Path) -> None:
    """minimap2 names paired mates NAME/1 and NAME/2; --ids lists NAME,
    the FASTQ ID that seqkit grep matches in both files."""
    result, table, ids = run(tmp_path, [good("p1/1"), good("p1/2")],
                             "--paired", identity="0.98")
    assert result.returncode == 0, result.stderr
    assert ids == ["p1"]
    assert [row[0] for row in table[1:]] == ["p1/1", "p1/2"]


def test_pol07b_one_failing_mate_drops_the_pair(tmp_path: Path) -> None:
    _, table, ids = run(tmp_path, [good("p1/1"), numt_like("p1/2"),
                                   good("p2/1"), good("p2/2")],
                        "--paired", identity="0.98")
    assert ids == ["p2"]
    # the table still classifies each mate
    assert [row[-1] for row in table[1:]] == ["polish", "low_identity",
                                              "polish", "polish"]


def test_pol07c_an_unmapped_mate_drops_the_pair(tmp_path: Path) -> None:
    _, _, ids = run(tmp_path, [good("p1/1"), good("p2/2"), good("p3/1"),
                               good("p3/2")], "--paired", identity="0.98")
    assert ids == ["p3"]


def test_pol07d_paired_names_without_mate_suffix_are_an_error(
        tmp_path: Path) -> None:
    result, _, _ = run(tmp_path, [good("p1"), good("p2/1")], "--paired")
    assert result.returncode == 1
    assert "p1: no /1 or /2 mate suffix" in result.stderr


def test_pol07e_without_paired_mate_names_are_reads(tmp_path: Path) -> None:
    """Long reads (and any input without --paired) are selected one by
    one, even if a name ends in /1."""
    _, _, ids = run(tmp_path, [good("r/1"), numt_like("r/2")],
                    identity="0.98")
    assert ids == ["r/1"]


def test_pol07f_pair_ids_are_sorted(tmp_path: Path) -> None:
    lines = [good(f"p{i}/{m}") for i in (3, 1, 2) for m in (2, 1)]
    _, _, ids = run(tmp_path, lines, "--paired", identity="0.98")
    assert ids == ["p1", "p2", "p3"]
