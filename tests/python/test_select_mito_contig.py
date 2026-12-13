"""Tests for bin/select_mito_contig.py (ASM-02, ASM-03).

The consensus can hold more than the mitogenome: on the demo, Autocycler
also returns a nuclear contig carrying a NUMT. The script keeps the contig
whose length is in range and that carries enough distinct PCGs (DIAMOND
hits on the bait proteins), circular first.
"""

import subprocess
import sys
from pathlib import Path

import select_mito_contig as smc

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "select_mito_contig.py"

PCGS = ["atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
        "nad3", "nad4", "nad4l", "nad5", "nad6"]


def hits(contig: str, genes: list[str], bitscore: int = 100) -> str:
    return "".join(f"{contig}\tNC_1|{g}|YP_{i}\t80.0\t100\t1\t300\t1\t100\t"
                   f"1e-20\t{bitscore}\n" for i, g in enumerate(genes))


def run(tmp_path: Path, fasta: str, table: str,
        *extra: str) -> tuple[subprocess.CompletedProcess, str, list[str]]:
    (tmp_path / "draft.fa").write_text(fasta)
    (tmp_path / "hits.tsv").write_text(table)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "draft.fa"),
         "--hits", str(tmp_path / "hits.tsv"), "--report",
         str(tmp_path / "report.tsv"), *extra],
        capture_output=True, text=True)
    report = []
    if (tmp_path / "report.tsv").exists():
        report = (tmp_path / "report.tsv").read_text().splitlines()
    return result, result.stdout, report


def contig(name: str, length: int, header: str = "") -> str:
    return f">{name} {header}\n{'A' * length}\n"


# ------------------------------------------------------------------ ASM-02

def test_asm02a_the_demo_case_keeps_the_circular_mitogenome(
        tmp_path: Path) -> None:
    # Autocycler on the demo: a linear nuclear contig with one NUMT (3
    # genes), and the circular mitogenome.
    fasta = (contig("1", 17427, "length=17427 circular=false")
             + contig("2", 17349, "length=17349 circular=true"))
    table = hits("1", ["cox3", "atp6", "nad3"]) + hits("2", PCGS)
    result, out, report = run(tmp_path, fasta, table)
    assert result.returncode == 0, result.stderr
    assert out.startswith(">2 length=17349 circular=true\n")
    assert out.count(">") == 1
    assert report[0] == "contig\tlength\tcircular\tpcgs\tselected"
    assert report[1:] == ["1\t17427\tno\t3\tno", "2\t17349\tyes\t13\tyes"]


def test_asm02b_too_few_pcgs_is_not_a_mitogenome(tmp_path: Path) -> None:
    fasta = contig("a", 16000, "circular=true")
    result, _, report = run(tmp_path, fasta, hits("a", PCGS[:9]))
    assert result.returncode == 1
    assert "ERROR: no contig" in result.stderr
    assert report[1] == "a\t16000\tyes\t9\tno"


def test_asm02c_length_outside_the_range_is_rejected(tmp_path: Path) -> None:
    fasta = (contig("short", 9000, "circular=true")
             + contig("long", 40000, "circular=true"))
    table = hits("short", PCGS) + hits("long", PCGS)
    result, _, _ = run(tmp_path, fasta, table)
    assert result.returncode == 1
    result, out, _ = run(tmp_path, fasta, table, "--min-length", "8000")
    assert out.startswith(">short")


def test_asm02d_circular_beats_more_pcgs(tmp_path: Path) -> None:
    fasta = (contig("lin", 16000, "circular=false")
             + contig("circ", 15500, "circular=true"))
    table = hits("lin", PCGS) + hits("circ", PCGS[:11])
    _, out, _ = run(tmp_path, fasta, table)
    assert out.startswith(">circ")


def test_asm02e_a_linear_contig_is_kept_when_no_circular_one_passes(
        tmp_path: Path) -> None:
    fasta = contig("lin", 16000, "circular=false")
    result, out, _ = run(tmp_path, fasta, hits("lin", PCGS))
    assert result.returncode == 0
    assert out.startswith(">lin")
    assert "WARNING: lin is not circular" in result.stderr


def test_asm02f_ties_break_on_pcgs_then_length_then_name(
        tmp_path: Path) -> None:
    fasta = (contig("b", 16000, "circular=true")
             + contig("a", 16000, "circular=true")
             + contig("c", 15000, "circular=true"))
    table = hits("a", PCGS) + hits("b", PCGS) + hits("c", PCGS)
    _, out, _ = run(tmp_path, fasta, table)
    assert out.startswith(">a ")
    table = hits("a", PCGS[:12]) + hits("b", PCGS) + hits("c", PCGS)
    _, out, _ = run(tmp_path, fasta, table)
    assert out.startswith(">b ")


def test_asm02g_circularity_marks_from_several_assemblers() -> None:
    assert smc.is_circular("2 length=17349 circular=true")
    assert smc.is_circular("ctg1 circular=yes")
    assert smc.is_circular("scaffold_1 (circular)")
    assert smc.is_circular("u1 circular=Y")
    assert not smc.is_circular("1 length=17427 circular=false")
    assert not smc.is_circular("contig_1")


def test_asm02h_only_known_pcg_names_count_once_each(tmp_path: Path) -> None:
    fasta = contig("x", 16000, "circular=true")
    table = (hits("x", PCGS[:9]) + hits("x", PCGS[:9])
             + hits("x", ["rrnL", "orf1"]))
    result, _, report = run(tmp_path, fasta, table, "--min-pcgs", "10")
    assert result.returncode == 1
    assert report[1].split("\t")[3] == "9"


def test_asm02i_sequence_is_copied_unchanged(tmp_path: Path) -> None:
    seq = "ACGTTGCAAC" * 1600
    fasta = f">m circular=true\n{seq[:7000]}\n{seq[7000:]}\n"
    _, out, _ = run(tmp_path, fasta, hits("m", PCGS))
    assert "".join(out.splitlines()[1:]) == seq


# ------------------------------------------------------------------ ASM-03

def test_asm03_the_thresholds_default_to_the_proposal_values() -> None:
    args = smc.parse_args(["--fasta", "f", "--hits", "h", "--report", "r"])
    assert (args.min_length, args.max_length, args.min_pcgs) == \
        (14000, 25000, 10)
