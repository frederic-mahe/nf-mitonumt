"""Tests for bin/score_clipping.py (ASM-10, D33): per contig of a draft,
the most clipped 400 bp window of the reads mapped back to it (doubled),
as the fraction of alignment ends whose read is clipped by >= 20 bases."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "score_clipping.py"
L = 2000
COLUMNS = ["contig", "length", "circular", "ends", "window_start",
           "window_ends", "window_clipped", "clip_fraction"]


def paf(contig: str, tstart: int, tend: int, qstart: int = 0,
        qend: int = 150, qlen: int = 150, strand: str = "+",
        tlen: int = 2 * L, matches: int = -1) -> str:
    block = tend - tstart
    match = block if matches < 0 else matches
    return (f"r\t{qlen}\t{qstart}\t{qend}\t{strand}\t{contig}\t{tlen}\t"
            f"{tstart}\t{tend}\t{match}\t{block}\t60\n")


def run(tmp_path: Path, lines: list[str],
        headers: tuple[str, ...] = ("c1 circular=true",),
        extra: tuple[str, ...] = ()) -> dict[str, dict[str, str]]:
    fasta = "".join(f">{h}\n{'ACGT' * (L // 4)}\n" for h in headers)
    (tmp_path / "d.fa").write_text(fasta)
    (tmp_path / "r.paf").write_text("".join(lines))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "d.fa"),
         "--paf", str(tmp_path / "r.paf"), "--out", str(tmp_path / "c.tsv"),
         *extra],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines_out = (tmp_path / "c.tsv").read_text().splitlines()
    assert lines_out[0].split("\t") == COLUMNS
    rows = [dict(zip(COLUMNS, line.split("\t"))) for line in lines_out[1:]]
    return {r["contig"]: r for r in rows}


def cluster(at: int, clipped: int, clean: int, contig: str = "c1",
            tlen: int = 2 * L) -> list[str]:
    """Reads whose alignment ends (right end) at `at`: `clipped` of them
    clipped by 30 bases there, `clean` not; their left ends lie 100 bp
    before."""
    lines = [paf(contig, at - 100, at, 0, 120, tlen=tlen)] * clipped
    lines += [paf(contig, at - 100, at, 0, 150, tlen=tlen)] * clean
    return lines


def test_asm10a_no_clipping(tmp_path: Path) -> None:
    """ASM-10a reads that align end to end give a fraction of 0."""
    rows = run(tmp_path, cluster(1000, 0, 30))
    row = rows["c1"]
    assert row["length"] == str(L) and row["circular"] == "yes"
    assert row["ends"] == "60"
    assert float(row["clip_fraction"]) == 0.0


def test_asm10b_clipped_cluster(tmp_path: Path) -> None:
    """ASM-10b 15 of 30 reads clipped at 1,000: the worst window starts
    there (1-based 1,001, on the 100 bp step) and holds the 30 right ends,
    15 clipped (0.5); the windows that add the 30 clean left ends at 900
    score less."""
    row = run(tmp_path, cluster(1000, 15, 15))["c1"]
    assert (row["window_ends"], row["window_clipped"]) == ("30", "15")
    assert row["clip_fraction"] == "0.500"
    assert row["window_start"] == "1001"


def test_asm10c_clip_length(tmp_path: Path) -> None:
    """ASM-10c a read clipped by 19 bases is not clipped; by 20 it is."""
    lines = [paf("c1", 900, 1000, 0, 131)] * 10 + [paf("c1", 900, 1000)] * 10
    assert float(run(tmp_path, lines)["c1"]["clip_fraction"]) == 0.0
    lines = [paf("c1", 900, 1000, 0, 130)] * 10 + [paf("c1", 900, 1000)] * 10
    assert run(tmp_path, lines)["c1"]["clip_fraction"] == "0.500"


def test_asm10d_minus_strand(tmp_path: Path) -> None:
    """ASM-10d on the minus strand the read's start is at the target end:
    a read clipped at its start (qstart 30) is clipped at tend."""
    lines = [paf("c1", 900, 1000, 30, 150, strand="-")] * 10
    lines += [paf("c1", 3450, 3550)] * 10   # elsewhere (1,450), clean
    row = run(tmp_path, lines)["c1"]
    assert row["window_clipped"] == "10"
    start = int(row["window_start"])
    assert start <= 1000 <= start + 399


def test_asm10e_min_ends(tmp_path: Path) -> None:
    """ASM-10e a window needs 20 ends: 9 clipped reads alone (18 ends)
    score nothing."""
    row = run(tmp_path, cluster(1000, 9, 0))["c1"]
    assert float(row["clip_fraction"]) == 0.0
    assert row["window_start"] == ""


def test_asm10f_folded_onto_the_circle(tmp_path: Path) -> None:
    """ASM-10f ends on the second copy of a circular contig count at
    their position on the circle."""
    lines = cluster(1000, 10, 0) + cluster(L + 1000, 0, 10)
    row = run(tmp_path, lines)["c1"]
    # at 1,000: 10 clipped ends (first copy) + 10 clean (second copy)
    assert (row["window_ends"], row["window_clipped"]) == ("20", "10")


def test_asm10g_doubled_ends_left_out(tmp_path: Path) -> None:
    """ASM-10g ends within 400 bp of the doubled sequence's ends are left
    out (reads there are clipped by the end of the sequence)."""
    lines = [paf("c1", 0, 100, 50, 150)] * 30          # 0 and 100
    lines += [paf("c1", 3500, 3990, 0, 100)] * 30      # 3500 and 3990
    row = run(tmp_path, lines)["c1"]
    # the ends at 0, 100 and 3990 are dropped; 3500 is kept (clean)
    assert row["ends"] == "30"
    assert float(row["clip_fraction"]) == 0.0


def test_asm10h_linear_contig_ends(tmp_path: Path) -> None:
    """ASM-10h on a linear contig, ends within 400 bp of the contig's own
    ends are left out too; a circular contig keeps them."""
    lines = cluster(L + 200, 20, 0, contig="lin")
    lines += cluster(L + 200, 10, 10, contig="c1")
    rows = run(tmp_path, lines, headers=("c1 circular=true", "lin"))
    assert rows["lin"]["circular"] == "no"
    assert rows["lin"]["ends"] == "0"
    assert float(rows["lin"]["clip_fraction"]) == 0.0
    assert rows["c1"]["clip_fraction"] == "0.500"


def test_asm10i_window_across_the_origin(tmp_path: Path) -> None:
    """ASM-10i on a circular contig a window may cross the origin."""
    lines = cluster(L - 30, 5, 0) + cluster(L + 60, 5, 0)
    lines += cluster(L + 1000, 0, 40)
    row = run(tmp_path, lines)["c1"]
    assert (row["window_ends"], row["window_clipped"]) == ("20", "10")
    assert row["clip_fraction"] == "0.500"


def test_asm10j_contig_without_reads(tmp_path: Path) -> None:
    """ASM-10j every contig of the draft gets a row, read or not."""
    rows = run(tmp_path, cluster(1000, 0, 30), headers=("c1 circular=true",
                                                        "c2 len=2000"))
    assert set(rows) == {"c1", "c2"}
    assert rows["c2"]["ends"] == "0"
    assert float(rows["c2"]["clip_fraction"]) == 0.0


def test_asm10n_min_identity(tmp_path: Path) -> None:
    """ASM-10n with --min-identity, alignments below it (matches / block
    length) are left out: NUMT-carrying nuclear reads, clipped at the
    NUMT's edge, no longer count."""
    lines = [paf("c1", 900, 1000, 0, 120, matches=90)] * 20   # 0.90, clipped
    lines += [paf("c1", 900, 1000)] * 20                      # 1.00, clean
    assert run(tmp_path, lines)["c1"]["clip_fraction"] == "0.500"
    row = run(tmp_path, lines, extra=("--min-identity", "0.98"))["c1"]
    assert row["ends"] == "40"
    assert float(row["clip_fraction"]) == 0.0
