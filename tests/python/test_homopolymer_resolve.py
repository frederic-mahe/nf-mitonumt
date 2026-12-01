"""Tests for bin/homopolymer_resolve.py (CUR-06, D34): for each change the
frame check proposes, the run lengths scored against a read-error profile
calibrated on the run's own homopolymers in intact genes; a length is
resolved only when frame and reads clearly agree."""

import subprocess
import sys
from pathlib import Path

import homopolymer_resolve as hr

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "homopolymer_resolve.py"
COLUMNS = ["gene", "changes", "position", "base", "consensus", "reads",
           "depth", "valid", "best_valid", "best_reads", "margin",
           "calibration", "extrapolated", "spread", "spread_expected", "wide",
           "status", "site_status", "resolved_length"]
HP = ["position", "base", "length", "gene", "reads", "counts", "shorter",
      "longer", "flag"]
FRAME = ["gene", "strand", "start", "end", "pieces", "stops", "status",
         "sets", "changes", "weakest", "long_counts", "short_counts"]


def counts_text(counts: dict[int, int]) -> str:
    return ",".join(f"{k}:{v}" for k, v in sorted(counts.items()))


def calibration(lengths: range = range(6, 10), sites: int = 3,
                genes: tuple[str, ...] = ("nad1", "nad2", "nad4")
                ) -> list[tuple[int, str, int, str, dict[int, int]]]:
    """Intact-gene runs: 80% called right, 15% one short, 5% one long."""
    rows = []
    position = 100
    for length in lengths:
        for k in range(sites):
            rows.append((position, "A", length, genes[k % len(genes)],
                         {length - 1: 15, length: 80, length + 1: 5}))
            position += 50
    return rows


def hp_table(rows: list[tuple[int, str, int, str, dict[int, int]]]) -> str:
    lines = ["\t".join(HP)]
    for position, base, length, gene, counts in rows:
        lines.append(f"{position}\t{base}\t{length}\t{gene}\t"
                     f"{sum(counts.values())}\t{counts_text(counts)}\t"
                     f"0.000\t0.000\t")
    return "\n".join(lines) + "\n"


def frame_table(changes: str, gene: str = "cox3") -> str:
    return ("\t".join(FRAME) + "\n"
            + f"{gene}\t+\t3000\t4000\t2\t5\trestored\t1\t{changes}"
            "\t0.1\t\t\n")


def run(tmp_path: Path, frame: str, long_rows: list,
        short_rows: list | None = None) -> list[dict[str, str]]:
    (tmp_path / "f.tsv").write_text(frame)
    (tmp_path / "l.tsv").write_text(hp_table(long_rows))
    args = [sys.executable, str(SCRIPT), "--frame", str(tmp_path / "f.tsv"),
            "--long-table", str(tmp_path / "l.tsv"),
            "--out", str(tmp_path / "r.tsv")]
    if short_rows is not None:
        (tmp_path / "s.tsv").write_text(hp_table(short_rows))
        args += ["--short-table", str(tmp_path / "s.tsv")]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "r.tsv").read_text().splitlines()
    assert lines[0].split("\t") == COLUMNS
    return [dict(zip(COLUMNS, line.split("\t"))) for line in lines[1:]]


SITE = 3578


def site(counts: dict[int, int], length: int = 8, gene: str = "cox3-a"
         ) -> tuple[int, str, int, str, dict[int, int]]:
    return (SITE, "T", length, gene, counts)


def test_cur06a_resolved(tmp_path: Path) -> None:
    """CUR-06a consensus T8, the frame proposes T9, and the reads look like
    a true T9: resolved to 9 (valid lengths 6 and 9)."""
    rows = run(tmp_path, frame_table(f"{SITE}:T8>9"),
               calibration() + [site({8: 15, 9: 80, 10: 5})])
    assert len(rows) == 1
    row = rows[0]
    assert (row["gene"], row["changes"], row["position"], row["base"],
            row["consensus"], row["reads"], row["depth"]) == (
        "cox3", f"{SITE}:T8>9", str(SITE), "T", "8", "long", "100")
    assert row["valid"] == "6,9"
    assert (row["best_valid"], row["best_reads"]) == ("9", "9")
    assert float(row["margin"]) >= 0.05
    assert (row["calibration"], row["extrapolated"]) == ("9", "no")
    assert row["wide"] == "no"
    assert (row["status"], row["site_status"], row["resolved_length"]) == (
        "resolved", "resolved", "9")


def test_cur06b_reads_disagree(tmp_path: Path) -> None:
    """CUR-06b the reads look like a true T8 (the consensus), which the
    frame excludes: reads_disagree, unresolved (F193 cox3)."""
    row = run(tmp_path, frame_table(f"{SITE}:T8>9"),
              calibration() + [site({7: 15, 8: 80, 9: 5})])[0]
    assert row["best_reads"] == "8"
    assert float(row["margin"]) <= -0.05
    assert (row["status"], row["site_status"], row["resolved_length"]) == (
        "reads_disagree", "reads_disagree", "")


def test_cur06c_ambiguous(tmp_path: Path) -> None:
    """CUR-06c reads split between 8 and 9 so that neither length is
    clearly better: ambiguous."""
    row = run(tmp_path, frame_table(f"{SITE}:T8>9"),
              calibration() + [site({8: 50, 9: 30})])[0]
    assert abs(float(row["margin"])) < 0.05
    assert (row["status"], row["resolved_length"]) == ("ambiguous", "")


def test_cur06d_margin_is_per_read(tmp_path: Path) -> None:
    """CUR-06d the margin is per read: ten times the reads, same margin."""
    one = run(tmp_path, frame_table(f"{SITE}:T8>9"),
              calibration() + [site({8: 15, 9: 80, 10: 5})])[0]
    ten = run(tmp_path, frame_table(f"{SITE}:T8>9"),
              calibration() + [site({8: 150, 9: 800, 10: 50})])[0]
    assert one["margin"] == ten["margin"]
    assert ten["depth"] == "1000"


def test_cur06e_wide_histogram(tmp_path: Path) -> None:
    """CUR-06e a histogram far wider than the calibration's (reads more
    than one base from the best length) is flagged wide."""
    row = run(tmp_path, frame_table(f"{SITE}:T8>9"), calibration() + [
        site({6: 5, 7: 10, 8: 20, 9: 40, 10: 20, 11: 10, 12: 5})])[0]
    assert row["best_reads"] == "9"
    assert float(row["spread"]) == round(30 / 110, 3)
    assert float(row["spread_expected"]) < 0.05
    assert row["wide"] == "yes"


def test_cur06f_extrapolated(tmp_path: Path) -> None:
    """CUR-06f a T11 with calibration only up to 9: the trend is used, the
    row says extrapolated, and wide is not judged (n/a)."""
    row = run(tmp_path, frame_table(f"{SITE}:T11>12"), calibration() + [
        site({11: 15, 12: 80, 13: 5}, length=11)])[0]
    assert (row["calibration"], row["extrapolated"]) == ("trend", "yes")
    assert row["wide"] == "n/a"
    assert (row["status"], row["resolved_length"]) == ("resolved", "12")


def profile_rows(lengths: dict[int, tuple[int, dict[int, int]]]
                 ) -> list[dict[str, str]]:
    """Intact-gene rows: {length: (sites, {called: reads})}."""
    rows = []
    for length, (sites, counts) in lengths.items():
        for k in range(sites):
            rows.append({"position": str(100 * length + k), "base": "A",
                         "length": str(length), "gene": "nad1",
                         "counts": counts_text(counts)})
    return rows


def test_cur06n_trend_follows_long_single_sites() -> None:
    """CUR-06n the trend is fitted on every intact-gene length, weighted by
    reads: single long sites with heavy under-calls steepen it, so the
    extrapolated length 12 gets fewer exact calls than length 9."""
    steady = {L: (3, {L - 1: 10, L: 90}) for L in range(6, 10)}
    flat = hr.Profiles(profile_rows(steady), set())
    steep = hr.Profiles(profile_rows({
        **steady, 10: (1, {9: 40, 10: 60}), 11: (1, {9: 30, 10: 40, 11: 30})}),
        set())
    assert flat.lengths == steep.lengths == [6, 7, 8, 9]
    assert abs(flat.probability(12)[0] - flat.probability(9)[0]) < 0.05
    assert steep.probability(12)[0] < steep.probability(9)[0] - 0.2
    assert steep.source(12) == "trend" and steep.source(9) == "9"


def test_cur06o_calibrated_lengths_use_their_own_profile() -> None:
    """CUR-06o a length with >= 3 sites uses its own read calls, not the
    trend."""
    rows = profile_rows({L: (3, {L - 1: 10, L: 90}) for L in range(6, 9)}
                        | {9: (3, {8: 50, 9: 50})})
    p = hr.Profiles(rows, set()).probability(9)
    assert 0.45 < p[0] < 0.55 and 0.45 < p[-1] < 0.55


def test_cur06g_calibration_from_intact_pcgs_only(tmp_path: Path) -> None:
    """CUR-06g runs in the broken gene itself, in tRNAs and outside genes do
    not calibrate: with only those, no_calibration."""
    noise = [(200 + 50 * k, "A", 8, gene, {6: 50, 7: 50, 8: 1})
             for k, gene in enumerate(["cox3-b", "trnL2(taa)", "", "cox3-a",
                                       "rrnL", "nad4,cox3"])]
    row = run(tmp_path, frame_table(f"{SITE}:T8>9"),
              noise + [site({8: 15, 9: 80, 10: 5})])[0]
    assert (row["status"], row["calibration"]) == ("no_calibration", "")
    # and with a real calibration they change nothing
    clean = run(tmp_path, frame_table(f"{SITE}:T8>9"),
                calibration() + [site({8: 15, 9: 80, 10: 5})])[0]
    mixed = run(tmp_path, frame_table(f"{SITE}:T8>9"),
                calibration() + noise + [site({8: 15, 9: 80, 10: 5})])[0]
    assert clean["margin"] == mixed["margin"]


def test_cur06h_few_reads(tmp_path: Path) -> None:
    """CUR-06h fewer than 10 spanning reads: few_reads."""
    row = run(tmp_path, frame_table(f"{SITE}:T8>9"),
              calibration() + [site({8: 1, 9: 8})])[0]
    assert (row["status"], row["resolved_length"]) == ("few_reads", "")


def test_cur06i_short_reads_resolve(tmp_path: Path) -> None:
    """CUR-06i long reads ambiguous, short reads resolve: the site is
    resolved (one row per table)."""
    rows = run(tmp_path, frame_table(f"{SITE}:T8>9"),
               calibration() + [site({8: 50, 9: 30})],
               calibration() + [site({8: 3, 9: 95, 10: 2})])
    assert [r["reads"] for r in rows] == ["long", "short"]
    assert [r["status"] for r in rows] == ["ambiguous", "resolved"]
    assert {r["site_status"] for r in rows} == {"resolved"}
    assert {r["resolved_length"] for r in rows} == {"9"}


def test_cur06j_tables_conflict(tmp_path: Path) -> None:
    """CUR-06j the long reads resolve 9, the short reads 6: conflict."""
    rows = run(tmp_path, frame_table(f"{SITE}:T8>9"),
               calibration() + [site({8: 15, 9: 80, 10: 5})],
               calibration() + [site({5: 15, 6: 80, 7: 5})])
    assert [r["status"] for r in rows] == ["resolved", "resolved"]
    assert [r["best_valid"] for r in rows] == ["9", "6"]
    assert {r["site_status"] for r in rows} == {"conflict"}
    assert {r["resolved_length"] for r in rows} == {""}


def test_cur06k_disagreement_blocks_resolution(tmp_path: Path) -> None:
    """CUR-06k one table resolves, the other disagrees: not resolved."""
    rows = run(tmp_path, frame_table(f"{SITE}:T8>9"),
               calibration() + [site({8: 15, 9: 80, 10: 5})],
               calibration() + [site({7: 15, 8: 80, 9: 5})])
    assert [r["status"] for r in rows] == ["resolved", "reads_disagree"]
    assert {r["site_status"] for r in rows} == {"conflict"}


def test_cur06l_every_change_of_a_set(tmp_path: Path) -> None:
    """CUR-06l a two-change set gives one row per change, same set."""
    rows = run(tmp_path, frame_table(f"{SITE}:T8>9;3700:A8>9"),
               calibration() + [site({8: 15, 9: 80, 10: 5}),
                                (3700, "A", 8, "cox3-b",
                                 {8: 15, 9: 80, 10: 5})])
    assert [(r["position"], r["changes"]) for r in rows] == [
        (str(SITE), f"{SITE}:T8>9;3700:A8>9"),
        ("3700", f"{SITE}:T8>9;3700:A8>9")]


def test_cur06m_no_broken_gene(tmp_path: Path) -> None:
    """CUR-06m a frame table without rows gives a header-only report."""
    assert run(tmp_path, "\t".join(FRAME) + "\n", calibration()) == []
